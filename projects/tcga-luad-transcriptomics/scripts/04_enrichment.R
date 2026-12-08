suppressPackageStartupMessages({
  library(data.table)
  library(org.Hs.eg.db)
  library(GO.db)
})
setDTthreads(2)

output <- "results/enrichment"
dir.create(output, recursive = TRUE, showWarnings = FALSE)
de <- fread("results/de/paired_primary.tsv")
stopifnot(nrow(de) == 60660L, !anyDuplicated(de$gene_id))
de[, ensembl := sub("[.][0-9]+$", "", gene_id)]
# Exclude ambiguous stable IDs and use only genes eligible for the BH hit list.
stable_ids <- de[grepl("^ENSG[0-9]+$", ensembl), .N, by = ensembl][N == 1L, ensembl]
tested <- de[!is.na(padj) & ensembl %chin% stable_ids]

go_ids <- intersect(tested$ensembl, AnnotationDbi::keys(org.Hs.eg.db, keytype = "ENSEMBL"))
go_map <- as.data.table(AnnotationDbi::select(org.Hs.eg.db, keys = go_ids,
  keytype = "ENSEMBL", columns = c("GOALL", "ONTOLOGYALL")))
go_names <- as.data.table(AnnotationDbi::select(GO.db, keys = AnnotationDbi::keys(GO.db),
  keytype = "GOID", columns = "TERM"))
go_map <- merge(go_map[ONTOLOGYALL == "BP" & !is.na(GOALL), .(gene = ENSEMBL, term_id = GOALL)],
                go_names[, .(term_id = GOID, term = TERM)], by = "term_id")

reactome_zip <- "data/reference/ReactomePathways.gmt.zip"
reactome_release <- readLines("data/reference/reactome_release.txt", n = 1L)
reactome_sha256 <- digest::digest(file = reactome_zip, algo = "sha256")
expected_sha256 <- readLines("data/reference/reactome_sha256.txt", n = 1L)
stopifnot(grepl("^[0-9]+$", reactome_release), identical(reactome_sha256, expected_sha256))
read_reactome <- function(path) {
  connection <- unz(path, "ReactomePathways.gmt", open = "r")
  on.exit(close(connection))
  lines <- strsplit(readLines(connection, encoding = "UTF-8"), "\t", fixed = TRUE)
  human <- Filter(function(x) length(x) > 2L && startsWith(x[2L], "R-HSA-"), lines)
  stopifnot(length(human) > 1000L)
  rbindlist(lapply(human, function(x) data.table(term_id = x[2L], term = x[1L], gene_name = x[-(1:2)])))
}
# The official GMT uses symbols. Match them exactly to unambiguous GENCODE names.
unambiguous <- de[!is.na(gene_name) & nzchar(gene_name), .N, by = gene_name][N == 1L, gene_name]
reactome_map <- merge(read_reactome(reactome_zip),
                      tested[gene_name %chin% unambiguous, .(gene_name, gene = ensembl)], by = "gene_name")
reactome_map[, gene_name := NULL]

run_ora <- function(map, database) {
  map <- unique(map[gene %chin% tested$ensembl & !is.na(term)])
  background_size <- uniqueN(map$gene)
  hit_sets <- list(higher = intersect(map$gene, tested[direction_fdr05 == "Higher in tumor", ensembl]),
                   lower = intersect(map$gene, tested[direction_fdr05 == "Lower in tumor", ensembl]))
  terms <- map[, .(genes = list(sort(unique(gene)))), by = .(term_id, term)]
  terms[, set_size := lengths(genes)]
  terms <- terms[set_size >= 15L & set_size <= 500L]
  stopifnot(background_size > 1000L, nrow(terms) > 100L)
  summary <- rbindlist(lapply(names(hit_sets), function(direction) {
    hits <- hit_sets[[direction]]
    intersection <- lapply(terms$genes, intersect, y = hits)
    overlap <- lengths(intersection)
    data.table(database = database, direction = direction,
               terms[, .(term_id, term, set_size)], background_size = background_size,
               n_de = length(hits), overlap = overlap,
               fold_enrichment = if (length(hits)) overlap / (terms$set_size * length(hits) / background_size) else NA_real_,
               pvalue = phyper(overlap - 1L, terms$set_size, background_size - terms$set_size,
                               length(hits), lower.tail = FALSE),
               overlap_gene_ids = vapply(intersection, paste, collapse = ",", FUN.VALUE = character(1L)))
  }))
  # Correct across both directional tests within each annotation database.
  summary[, padj := p.adjust(pvalue, method = "BH")]
  setorder(summary, padj, pvalue, term_id, direction)
  summary
}
go <- run_ora(go_map, "GO Biological Process")
reactome <- run_ora(reactome_map, "Reactome")
fwrite(go, file.path(output, "go_bp.tsv"), sep = "\t")
fwrite(reactome, file.path(output, "reactome.tsv"), sep = "\t")
coverage <- rbind(go, reactome)[, .(terms = .N, significant = sum(padj < .05),
                                   background_size = unique(background_size), n_de = unique(n_de)),
                               by = .(database, direction)]
fwrite(coverage, file.path(output, "summary.tsv"), sep = "\t")
print(coverage)
fwrite(rbind(as.data.table(AnnotationDbi::metadata(org.Hs.eg.db))[, database := "org.Hs.eg.db"],
             as.data.table(AnnotationDbi::metadata(GO.db))[, database := "GO.db"]),
       file.path(output, "go_source_metadata.tsv"), sep = "\t")
writeLines(c(
  "Reactome reference: https://reactome.org/download/current/ReactomePathways.gmt.zip",
  paste("Release:", reactome_release),
  paste("ZIP SHA-256:", reactome_sha256),
  paste("Genes with BH-adjusted P values:", sum(!is.na(de$padj))),
  paste("After unambiguous Ensembl ID check:", nrow(tested)),
  paste("After unambiguous-symbol check for Reactome:", sum(tested$gene_name %chin% unambiguous)),
  "", capture.output(sessionInfo())
), file.path(output, "reference_versions.txt"))
