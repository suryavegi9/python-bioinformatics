library(data.table)
setDTthreads(2)

# Run from the project directory. Original GDC files are read-only inputs.
raw_directory <- "data/raw"
curated_directory <- "data/derived"
audit_directory <- "results/qc"
dir.create(curated_directory, recursive = TRUE, showWarnings = FALSE)
dir.create(audit_directory, recursive = TRUE, showWarnings = FALSE)

sheet <- fread("data/metadata/gdc_sample_sheet.tsv", colClasses = "character")
setnames(sheet, tolower(gsub(" ", "_", trimws(names(sheet)), fixed = TRUE)))
provenance <- fread("data/metadata/gdc_file_provenance.tsv", colClasses = "character")
stopifnot(nrow(sheet) == 601L, !anyNA(sheet$file_id), !anyDuplicated(sheet$file_id),
          !anyDuplicated(provenance$file_id), setequal(sheet$file_id, provenance$file_id))
meta <- merge(sheet, provenance, by = "file_id")
stopifnot(all(meta$project_id == "TCGA-LUAD"),
          all(meta$data_type == "Gene Expression Quantification"),
          all(substr(meta$sample_id, 1L, 12L) == meta$case_id),
          all(substr(meta$aliquot_id, 1L, 16L) == meta$sample_id),
          all(meta$aliquot_center == sub("^.*-", "", meta$aliquot_id)),
          all(meta$plate == sub("^.*-([^-]+)-[^-]+$", "\\1", meta$aliquot_id)),
          all(meta$preservation_method %chin% c("Unknown", "OCT", "FFPE")))
meta[, tss := substr(case_id, 6L, 7L)]
meta[, tissue_type := fcase(
  tissue_type == "Tumor" & tumor_descriptor == "Primary" &
    substr(sample_id, 14L, 15L) == "01", "Tumor",
  tissue_type == "Normal" & substr(sample_id, 14L, 15L) == "11", "Normal",
  tissue_type == "Tumor" & tumor_descriptor == "Recurrence" &
    substr(sample_id, 14L, 15L) == "02", "Recurrent"
)]
stopifnot(!anyNA(meta$tissue_type),
          sum(meta$tissue_type == "Tumor") == 540L, sum(meta$tissue_type == "Normal") == 59L,
          sum(meta$tissue_type == "Recurrent") == 2L,
          sum(meta$preservation_method == "FFPE" & meta$tissue_type != "Recurrent") == 12L)

raw_files <- file.path(raw_directory, meta$file_id, meta$file_name)
observed <- list.files(raw_directory, pattern = "[.]rna_seq[.]augmented_star_gene_counts[.]tsv$",
                       recursive = TRUE, full.names = TRUE)
stopifnot(setequal(raw_files, observed), all(file.size(raw_files) == as.numeric(meta$file_size)))
message("Checking the 601 STAR files against GDC MD5 checksums")
stopifnot(identical(unname(tools::md5sum(raw_files)), meta$md5sum))

count_modes <- c("unstranded", "stranded_first", "stranded_second")
summary_rows <- c("N_unmapped", "N_multimapping", "N_noFeature", "N_ambiguous")
annotation_columns <- c("gene_id", "gene_name", "gene_type")
read_star <- function(path) {
  model <- readLines(path, n = 1L, warn = FALSE)
  x <- fread(path, skip = 1L, select = c(annotation_columns, count_modes), quote = "")
  if (!identical(model, "# gene-model: GENCODE v36") ||
      !identical(x$gene_id[1:4], summary_rows) || anyNA(x$gene_id) ||
      anyDuplicated(x$gene_id) || !all(startsWith(x$gene_id[-(1:4)], "ENSG"))) {
    stop("Unexpected GENCODE model or STAR records in ", path)
  }
  for (mode in count_modes) {
    values <- x[[mode]]
    if (!is.integer(values) || anyNA(values) || any(values < 0L)) {
      stop("Expected nonnegative integer counts in ", path, " (", mode, ")")
    }
  }
  x
}

first <- read_star(raw_files[1L])
annotation <- first[-(1:4), ..annotation_columns]
stopifnot(nrow(annotation) == 60660L)
counts <- matrix(0L, nrow = nrow(annotation), ncol = nrow(meta),
                 dimnames = list(annotation$gene_id, meta$file_id))
metric_rows <- vector("list", length(raw_files))
for (i in seq_along(raw_files)) {
  x <- if (i == 1L) first else read_star(raw_files[i])
  if (!identical(x$gene_id[-(1:4)], annotation$gene_id)) {
    match_order <- match(c(summary_rows, annotation$gene_id), x$gene_id)
    if (nrow(x) != nrow(first) || anyNA(match_order)) stop("Gene set mismatch in ", raw_files[i])
    x <- x[match_order]
  }
  if (!identical(x[-(1:4), ..annotation_columns], annotation)) {
    stop("Gene annotation mismatch in ", raw_files[i])
  }
  counts[, i] <- x$unstranded[-(1:4)]
  metric_rows[[i]] <- rbindlist(lapply(count_modes, function(mode) {
    values <- x[[mode]]
    assigned <- sum(values[-(1:4)])
    total <- assigned + sum(values[1:4])
    if (total <= 0 || assigned <= 0) stop("Empty STAR library in ", raw_files[i])
    data.table(file_id = meta$file_id[i], mode = mode, assigned = assigned,
               unmapped = values[1], multimapping = values[2], no_feature = values[3],
               ambiguous = values[4], star_total = total, assignment_fraction = assigned / total,
               no_feature_fraction = values[3] / total, ambiguous_fraction = values[4] / total,
               unique_mapped_assignment_fraction = assigned / (assigned + sum(values[3:4])))
  }))
  if (i %% 100L == 0L) message("Read STAR counts for ", i, " files")
}

star <- rbindlist(metric_rows)
strand <- star[, {
  f <- .SD[mode == "stranded_first"]
  s <- .SD[mode == "stranded_second"]
  u <- .SD[mode == "unstranded"]
  list(stranded_first_fraction = f$assignment_fraction,
       stranded_second_fraction = s$assignment_fraction,
       strand_balance_first = f$assigned / (f$assigned + s$assigned),
       best_stranded_fraction = max(f$assignment_fraction, s$assignment_fraction),
       best_stranded_minus_unstranded = max(f$assignment_fraction, s$assignment_fraction) -
         u$assignment_fraction,
       strand_total_range = max(star_total) - min(star_total))
}, by = file_id]
unstranded <- star[mode == "unstranded", .(file_id, assigned, star_total, assignment_fraction,
                                         unique_mapped_assignment_fraction, no_feature_fraction,
                                         ambiguous_fraction)]
meta <- merge(merge(meta, unstranded, by = "file_id"), strand, by = "file_id")

eligible <- meta[tissue_type != "Recurrent" & preservation_method != "FFPE"]
duplicates <- eligible[, .N, by = sample_id][N > 1L]
stopifnot(nrow(eligible) == 587L, nrow(duplicates) == 11L, all(duplicates$N == 2L))
# Rank eligible aliquots within each sample by unstranded assignment. Count depth and
# file ID break exact ties. Tissue-level contrasts do not inform this selection.
setorder(eligible, sample_id, -assignment_fraction, -assigned, file_id)
eligible[, aliquot_rank := seq_len(.N), by = sample_id]
curated <- eligible[aliquot_rank == 1L]
duplicate_audit <- eligible[sample_id %chin% duplicates$sample_id, {
  keep <- .SD[1L]
  other <- .SD[2L]
  list(kept_file_id = keep$file_id, alternative_file_id = other$file_id,
       kept_aliquot = keep$aliquot_id, alternative_aliquot = other$aliquot_id,
       distinct_checksums = keep$md5sum != other$md5sum,
       pearson_log1p = cor(log1p(counts[, keep$file_id]), log1p(counts[, other$file_id])),
       kept_assignment = keep$assignment_fraction, alternative_assignment = other$assignment_fraction,
       kept_no_feature = keep$no_feature_fraction, alternative_no_feature = other$no_feature_fraction,
       kept_strand_balance = keep$strand_balance_first,
       alternative_strand_balance = other$strand_balance_first,
       kept_stranded_minus_unstranded = keep$best_stranded_minus_unstranded,
       alternative_stranded_minus_unstranded = other$best_stranded_minus_unstranded)
}, by = .(case_id, sample_id)]
stopifnot(all(duplicate_audit$distinct_checksums),
          all(duplicate_audit$kept_aliquot != duplicate_audit$alternative_aliquot),
          all(grepl("-A278-", duplicate_audit$alternative_aliquot, fixed = TRUE)),
          all(duplicate_audit$kept_assignment > duplicate_audit$alternative_assignment),
          round(min(duplicate_audit$pearson_log1p), 4) == 0.9286,
          round(max(duplicate_audit$pearson_log1p), 4) == 0.9717)

case_tissue <- curated[, .N, by = .(case_id, tissue_type)]
# Fail explicitly if any patient has multiple samples of one tissue type after curation.
stopifnot(all(case_tissue$N == 1L), nrow(curated) == 576L,
          sum(curated$tissue_type == "Tumor") == 517L, sum(curated$tissue_type == "Normal") == 59L,
          uniqueN(curated$case_id) == 518L)
paired_cases <- case_tissue[, .N, by = case_id][N == 2L, case_id]
curated[, matched := case_id %chin% paired_cases]
paired <- curated[matched == TRUE]
stopifnot(length(paired_cases) == 58L, nrow(paired) == 116L, !anyDuplicated(curated$sample_id))

meta[, exclusion_reason := fcase(
  tissue_type == "Recurrent", "recurrent tumor",
  preservation_method == "FFPE", "FFPE",
  !file_id %chin% curated$file_id, "lower-ranked RNA aliquot",
  default = ""
)]
excluded <- meta[nzchar(exclusion_reason), .(file_id, case_id, sample_id, aliquot_id,
                                             tissue_type, preservation_method, exclusion_reason)]
stopifnot(nrow(excluded) == 25L, sum(excluded$exclusion_reason == "lower-ranked RNA aliquot") == 11L)
ffpe_audit <- merge(meta[preservation_method == "FFPE" & tissue_type == "Tumor"],
                     curated[tissue_type == "Tumor"], by = "case_id",
                     suffixes = c("_ffpe", "_curated"))
ffpe_comparison <- ffpe_audit[, .(case_id, sample_id_ffpe, sample_id_curated,
  aliquot_id_ffpe, aliquot_id_curated, preservation_method_curated, matched,
  assignment_fraction_ffpe, assignment_fraction_curated,
  strand_balance_first_ffpe, strand_balance_first_curated,
  assigned_ffpe, assigned_curated,
  pearson_log1p = vapply(seq_len(.N), function(i) {
    cor(log1p(counts[, file_id_ffpe[i]]), log1p(counts[, file_id_curated[i]]))
  }, numeric(1L)))]

write_count_matrix <- function(metadata, path) {
  x <- as.data.table(counts[, metadata$file_id, drop = FALSE])
  setnames(x, metadata$sample_id)
  fwrite(cbind(annotation[, .(gene_id)], x), path, sep = "\t", compress = "gzip")
}

write_count_matrix(curated, file.path(curated_directory, "counts_curated.tsv.gz"))
write_count_matrix(paired, file.path(curated_directory, "counts_paired.tsv.gz"))
# Keep alternatives in a compact sidecar for the sensitivity refits.
alternatives <- meta[file_id %chin% excluded[exclusion_reason != "recurrent tumor", file_id]]
saveRDS(counts[, alternatives$file_id, drop = FALSE],
        file.path(curated_directory, "counts_alternatives.rds"))
fwrite(annotation, file.path(curated_directory, "gene_annotation.tsv"), sep = "\t")
fwrite(curated, file.path(curated_directory, "curated_metadata.tsv"), sep = "\t")
fwrite(paired, file.path(curated_directory, "paired_metadata.tsv"), sep = "\t")
fwrite(excluded, file.path(curated_directory, "exclusions.tsv"), sep = "\t")
fwrite(meta, file.path(audit_directory, "all_files.tsv"), sep = "\t")
fwrite(merge(star, meta[, .(file_id, aliquot_id, tissue_type, preservation_method, plate)],
             by = "file_id"), file.path(audit_directory, "star_assignment.tsv"), sep = "\t")
fwrite(duplicate_audit, file.path(audit_directory, "duplicate_aliquots.tsv"), sep = "\t")
fwrite(ffpe_comparison, file.path(audit_directory, "ffpe_tumor_comparison.tsv"), sep = "\t")
flow <- data.table(
  stage = c("Downloaded", "Primary and normal", "After FFPE exclusion", "Curated", "Paired"),
  files = c(nrow(meta), sum(meta$tissue_type != "Recurrent"), nrow(eligible), nrow(curated), nrow(paired)),
  primary_tumor = c(540L, 540L, sum(eligible$tissue_type == "Tumor"), 517L, 58L),
  normal = c(59L, 59L, sum(eligible$tissue_type == "Normal"), 59L, 58L),
  recurrent_tumor = c(2L, 0L, 0L, 0L, 0L),
  cases = c(uniqueN(meta$case_id), uniqueN(meta[tissue_type != "Recurrent", case_id]),
            uniqueN(eligible$case_id), uniqueN(curated$case_id), uniqueN(paired$case_id))
)
fwrite(flow, file.path(audit_directory, "cohort_flow.tsv"), sep = "\t")
print(flow)
print(duplicate_audit[, .(pearson_min = min(pearson_log1p), pearson_max = max(pearson_log1p),
  assignment_gap_min = min(kept_assignment - alternative_assignment),
  assignment_gap_max = max(kept_assignment - alternative_assignment))])
print(paired[, .N, by = .(tissue_type, preservation_method)])
