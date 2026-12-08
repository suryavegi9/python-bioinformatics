suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})
setDTthreads(2)

scenarios <- c("alternative_aliquot", "ffpe_swap", "without_oct")
default_stages <- c("primary", scenarios, "summarize")
valid_stages <- c(default_stages, "ma_plot")
args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L || (length(args) == 1L && !args %chin% valid_stages)) {
  stop("Provide one stage name (primary, alternative_aliquot, ffpe_swap, without_oct, summarize, ma_plot), or no argument.")
}
stages <- if (length(args)) args else default_stages
derived <- "data/derived"
results_dir <- "results/de"
qc_dir <- "results/qc"
figure_dir <- "results/figures"
theme_project <- theme_bw(base_size = 11) +
  theme(panel.grid.minor = element_blank(), panel.grid.major = element_line(color = "grey92"),
        legend.title = element_blank(), plot.title.position = "plot")
tissue_colors <- c(Normal = "#366C91", Tumor = "#AE473B")
result_colors <- c("Higher in tumor" = "#AE473B", "Lower in tumor" = "#366C91",
                   "FDR >= 0.05" = "#9B9D9F", "No adjusted P value" = "#D0D0D0")
save_figure <- function(plot, name, width, height, pdf = TRUE) {
  if (pdf) {
    ggsave(file.path(figure_dir, paste0(name, ".pdf")), plot,
           width = width, height = height, device = grDevices::cairo_pdf, bg = "white")
  }
  ggsave(file.path(figure_dir, paste0(name, ".png")), plot,
         width = width, height = height, dpi = 300, type = "cairo", bg = "white")
}

get_plot_data <- function(results) {
  results[status != "low counts" & is.finite(log2FoldChange) & is.finite(baseMean) & baseMean > 0]
}

save_ma_plot <- function(results) {
  ma_data <- get_plot_data(results)
  ma_data[is.na(padj), direction_fdr05 := "No adjusted P value"]
  result_shapes <- c("Higher in tumor" = 16, "Lower in tumor" = 16,
                     "FDR >= 0.05" = 16, "No adjusted P value" = 1)
  ma <- ggplot(ma_data, aes(baseMean, log2FoldChange)) +
    geom_hline(yintercept = 0, linewidth = .35, color = "grey40") +
    geom_point(aes(color = direction_fdr05, shape = direction_fdr05), size = .65, alpha = .7) +
    scale_x_log10() + scale_color_manual(values = result_colors) +
    scale_shape_manual(values = result_shapes) +
    labs(x = "Mean normalized count (log scale)", y = "log2 fold change (tumor / normal)") +
    theme_project
  save_figure(ma, "ma_plot", 7.2, 5.3)
}

label_heatmap_legend <- function(heatmap) {
  i <- match("legend", heatmap$layout$name)
  legend <- heatmap$grobs[[i]]
  bar_bottom <- legend$children[[1L]]$y[1L]
  label <- grid::textGrob("Row Z-score", x = grid::unit(0, "npc"),
                          y = bar_bottom - grid::unit(8, "bigpts"),
                          just = c("left", "top"), gp = grid::gpar(fontsize = 8))
  heatmap$grobs[[i]] <- grid::addGrob(legend, label)
  heatmap$layout$clip[i] <- "off"
  heatmap
}

if (identical(args, "ma_plot")) {
  dir.create(figure_dir, recursive = TRUE, showWarnings = FALSE)
  save_ma_plot(fread(file.path(results_dir, "paired_primary.tsv")))
  quit(save = "no")
}

suppressPackageStartupMessages(library(DESeq2))

workers <- as.integer(Sys.getenv("TCGA_DESEQ_WORKERS", "1"))
stopifnot(length(workers) == 1L, !is.na(workers), workers >= 1L)
parallel_param <- if (workers > 1L) BiocParallel::SnowParam(workers, type = "SOCK", progressbar = TRUE) else
  BiocParallel::SerialParam()

model_dir <- file.path(results_dir, "model_runs")
for (path in c(results_dir, model_dir, qc_dir, figure_dir)) {
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
}
load_metadata <- function(path) {
  fread(file.path(derived, path), colClasses = list(character = c("tss", "aliquot_center", "plate")))
}
annotation <- fread(file.path(derived, "gene_annotation.tsv"))
paired <- load_metadata("paired_metadata.tsv")
sort_pairs <- function(metadata) {
  setorder(copy(metadata), case_id, tissue_type)
}
paired <- sort_pairs(paired)

read_counts <- function(path, metadata) {
  x <- fread(file.path(derived, path))
  stopifnot(identical(x$gene_id, annotation$gene_id), !anyDuplicated(metadata$sample_id),
            setequal(names(x)[-1L], metadata$sample_id))
  m <- as.matrix(x[, metadata$sample_id, with = FALSE])
  rownames(m) <- x$gene_id
  stopifnot(is.integer(m), !anyNA(m), all(m >= 0), all(colSums(m) == metadata$assigned))
  m
}
paired_counts <- read_counts("counts_paired.tsv.gz", paired)

classify_hits <- function(x) {
  fcase(!is.na(x$padj) & x$padj < 0.05 & x$log2FoldChange > 0, "Higher in tumor",
        !is.na(x$padj) & x$padj < 0.05 & x$log2FoldChange < 0, "Lower in tumor",
        is.na(x$padj), "No adjusted P value", default = "FDR >= 0.05")
}

# Preserve the original dispersion estimates and refit only the genes whose
# coefficient optimizer did not converge on the first pass.
retry_coefficients <- function(dds) {
  first_pass <- mcols(dds)$betaConv
  stopifnot(length(first_pass) == nrow(dds), !anyNA(first_pass))
  retried <- rownames(dds)[!first_pass]
  if (length(retried)) {
    retry <- nbinomWaldTest(dds[retried, ], maxit = 1000L, quiet = TRUE)
    dds <- rbind(dds[first_pass, ], retry)[rownames(dds), ]
  }
  convergence <- mcols(dds)$betaConv
  stopifnot(length(convergence) == nrow(dds), !anyNA(convergence))
  list(dds = dds, retried = retried, failed = rownames(dds)[!convergence])
}

fit_paired <- function(counts, metadata, label, keep_dds = FALSE) {
  stopifnot(identical(colnames(counts), metadata$sample_id), is.integer(counts),
            !anyNA(counts), all(counts >= 0), all(colSums(counts) == metadata$assigned))
  coldata <- as.data.frame(metadata[, .(case_id, tissue_type)])
  rownames(coldata) <- metadata$sample_id
  coldata$case_id <- factor(coldata$case_id)
  coldata$tissue_type <- factor(coldata$tissue_type, levels = c("Normal", "Tumor"))
  design <- ~ case_id + tissue_type
  model <- model.matrix(design, coldata)
  stopifnot(all(table(coldata$case_id, coldata$tissue_type) == 1L),
            qr(model)$rank == ncol(model), nrow(model) > ncol(model))
  # Require at least 10 counts in at least 10% of libraries (minimum two).
  minimum_libraries <- max(2L, ceiling(0.10 * ncol(counts)))
  expressed <- rowSums(counts >= 10L) >= minimum_libraries
  stopifnot(sum(expressed) > 1000L)
  dds <- DESeqDataSetFromMatrix(counts[expressed, , drop = FALSE], coldata, design)
  dds <- DESeq(dds, test = "Wald", sfType = "ratio", minReplicatesForReplace = Inf,
               parallel = workers > 1L, BPPARAM = parallel_param)
  stopifnot("tissue_type_Tumor_vs_Normal" %in% resultsNames(dds))
  optimization <- retry_coefficients(dds)
  dds <- optimization$dds
  convergence <- data.table(gene_id = optimization$retried,
                            beta_converged = !optimization$retried %chin% optimization$failed)
  fwrite(convergence, file.path(model_dir, paste0(label, "_optimizer.tsv")), sep = "\t")
  test <- results(dds[!rownames(dds) %chin% optimization$failed, ],
                  name = "tissue_type_Tumor_vs_Normal", alpha = 0.05,
                  pAdjustMethod = "BH", independentFiltering = TRUE)
  adjusted <- !is.na(test$padj)
  stopifnot(all(is.finite(test$log2FoldChange[adjusted])),
            isTRUE(all.equal(unname(test$padj[adjusted]),
                             p.adjust(unname(test$pvalue[adjusted]), method = "BH"),
                             tolerance = 1e-12)))
  results_table <- data.table(gene_id = rownames(test), as.data.frame(test))
  results_table <- merge(annotation, results_table, by = "gene_id", all.x = TRUE, sort = FALSE)
  results_table[, status := fcase(
    !gene_id %chin% rownames(dds), "low counts",
    gene_id %chin% optimization$failed, "coefficient did not converge",
    is.na(pvalue), "no Wald P value",
    is.na(padj), "independent filter", default = "BH adjusted"
  )]
  results_table[, direction_fdr05 := classify_hits(.SD)]
  setorder(results_table, padj, pvalue, gene_id, na.last = TRUE)
  fwrite(results_table, file.path(results_dir, paste0(label, ".tsv")), sep = "\t", na = "NA")
  stats <- data.table(run = label, patients = nlevels(coldata$case_id), libraries = nrow(coldata),
    design_columns = ncol(model), residual_df = nrow(model) - ncol(model),
    minimum_libraries = minimum_libraries, modelled = sum(expressed),
    beta_retried = length(optimization$retried), beta_unconverged = length(optimization$failed),
    finite_wald_p = sum(!is.na(test$pvalue)), adjusted = sum(adjusted),
    filter_threshold = as.numeric(S4Vectors::metadata(test)$filterThreshold),
    fit_type = attr(dispersionFunction(dds), "fitType"),
    higher_fdr05 = sum(results_table$direction_fdr05 == "Higher in tumor"),
    lower_fdr05 = sum(results_table$direction_fdr05 == "Lower in tumor"))
  fwrite(stats, file.path(model_dir, paste0(label, ".tsv")), sep = "\t")
  print(stats)
  if (keep_dds) dds else invisible(NULL)
}

if ("primary" %chin% stages) {
  primary_dds <- fit_paired(paired_counts, paired, "paired_primary", keep_dds = TRUE)
  primary_results <- fread(file.path(results_dir, "paired_primary.tsv"))
  curated <- load_metadata("curated_metadata.tsv")
  full_counts <- read_counts("counts_curated.tsv.gz", curated)
  stopifnot(identical(paired_counts, full_counts[, paired$sample_id]))
  # QC uses median-ratio scaling for the curated cohort and VST for the paired cohort.
  full_size_factors <- estimateSizeFactorsForMatrix(full_counts)
  stopifnot(all(is.finite(full_size_factors)), all(full_size_factors > 0))
  normalized <- log2(sweep(full_counts, 2L, full_size_factors, "/") + 1)
  curated[, size_factor := full_size_factors]
  sample_quantiles <- apply(normalized, 2L, quantile, probs = c(.25, .50, .75, .90, .99), names = FALSE)
  curated[, c("expressed_genes", "q25", "q50", "q75", "q90", "q99") :=
    c(list(colSums(full_counts > 0)), as.list(as.data.table(t(sample_quantiles))))]
  fwrite(curated, file.path(qc_dir, "library_expression_qc.tsv"), sep = "\t")
  library_plot <- ggplot(curated, aes(tissue_type, assigned / 1e6, color = tissue_type)) +
    geom_boxplot(outlier.shape = NA, width = 0.4) +
    geom_point(position = position_jitter(width = .13, seed = 1), size = .9, alpha = .55) +
    scale_color_manual(values = tissue_colors) + scale_y_log10() +
    labs(x = NULL, y = "STAR gene-assigned counts (millions, log scale)") +
    theme_project + theme(legend.position = "none")
  save_figure(library_plot, "library_size", 5, 4, pdf = FALSE)

  distributions <- melt(curated, id.vars = c("sample_id", "tissue_type"),
                        measure.vars = c("q25", "q50", "q75", "q90", "q99"),
                        variable.name = "quantile", value.name = "value")
  expression_plot <- ggplot(distributions, aes(quantile, value, color = tissue_type)) +
    geom_boxplot(outlier.size = .45, linewidth = .35) +
    scale_x_discrete(labels = c("25%", "50%", "75%", "90%", "99%")) +
    scale_color_manual(values = tissue_colors) +
    labs(x = "Within-library quantile across genes", y = "log2(median-ratio-scaled count + 1)") +
    theme_project
  save_figure(expression_plot, "expression_distributions", 6, 4, pdf = FALSE)

  vst_paired <- assay(varianceStabilizingTransformation(primary_dds, blind = FALSE))
  pca <- function(x, metadata, label) {
    stopifnot(identical(colnames(x), metadata$sample_id))
    ranked <- order(-matrixStats::rowVars(x), rownames(x))
    fit <- prcomp(t(x[head(ranked, 500L), , drop = FALSE]), rank. = 5L)
    scores <- cbind(metadata, as.data.table(fit$x))
    variance <- 100 * fit$sdev[1:5]^2 / sum(fit$sdev^2)
    fwrite(scores, file.path(qc_dir, paste0("pca_", label, "_scores.tsv")), sep = "\t")
    fwrite(data.table(pc = paste0("PC", seq_along(variance)), percent = variance),
           file.path(qc_dir, paste0("pca_", label, "_variance.tsv")), sep = "\t")
    plot <- ggplot(scores, aes(PC1, PC2))
    if (label == "paired") {
      plot <- plot + geom_line(aes(group = case_id), color = "grey69", linewidth = .35)
    }
    plot <- plot + geom_point(aes(color = tissue_type), size = 1.65, alpha = .85) +
      scale_color_manual(values = tissue_colors) + coord_equal() +
      labs(x = sprintf("PC1 (%.1f%%)", variance[1]), y = sprintf("PC2 (%.1f%%)", variance[2])) +
      theme_project
    save_figure(plot, paste0("pca_", label), 6.4, 5.4)
    scores
  }
  full_pca <- pca(normalized, curated, "curated")
  paired_pca <- pca(vst_paired, paired, "paired")
  rm(normalized)

  # Assess technical variables after tissue in the curated cohort, and after case
  # and tissue in the matched cohort. QR handles confounded or redundant columns.
  batch_diagnostics <- function(scores, paired_cohort) {
    scores <- as.data.frame(scores)
    base_formula <- if (paired_cohort) ~ case_id + tissue_type else ~ tissue_type
    base <- model.matrix(base_formula, scores)
    scores$log_assigned <- log2(scores$assigned)
    pcs <- paste0("PC", 1:5)
    measures <- c("tss", "aliquot_center", "plate", "preservation_method", "log_assigned",
                  "assignment_fraction", "strand_balance_first")
    rbindlist(lapply(measures, function(variable) {
      values <- scores[[variable]]
      term <- if (uniqueN(values) == 1L) {
        matrix(1, nrow(base), 1L)
      } else if (is.character(values)) {
        model.matrix(~ 0 + factor(values))
      } else {
        as.matrix(values)
      }
      reduced <- qr(base)
      extended <- qr(cbind(base, term))
      no_tissue_formula <- if (paired_cohort) ~ case_id else ~ 1
      no_tissue <- model.matrix(no_tissue_formula, scores)
      tissue_estimable <- extended$rank > qr(cbind(no_tissue, term))$rank
      rank_gain <- extended$rank - reduced$rank
      residual_df <- nrow(base) - extended$rank
      rbindlist(lapply(pcs, function(pc) {
        y <- scores[[pc]]
        sse0 <- sum(qr.resid(reduced, y)^2)
        sse1 <- sum(qr.resid(extended, y)^2)
        data.table(cohort = if (paired_cohort) "paired" else "curated",
                   variable = variable, levels_if_categorical = if (is.character(values)) uniqueN(values) else NA_integer_,
                   pc = pc, rank_gain = rank_gain, residual_df = residual_df,
                   tissue_estimable_with_covariate = tissue_estimable,
                   partial_r_squared = if (rank_gain > 0L && residual_df > 0L && sse0 > 0) {
                     max(0, (sse0 - sse1) / sse0)
                   } else NA_real_)
      }))
    }))
  }
  batch <- rbind(batch_diagnostics(full_pca, FALSE), batch_diagnostics(paired_pca, TRUE))
  fwrite(batch, file.path(qc_dir, "batch_pc_associations.tsv"), sep = "\t", na = "NA")
  fwrite(curated[, .N, by = .(tissue_type, tss, plate, aliquot_center, preservation_method)],
         file.path(qc_dir, "technical_strata.tsv"), sep = "\t")
  paired_batches <- paired[, {
    n <- .SD[tissue_type == "Normal"]
    t <- .SD[tissue_type == "Tumor"]
    list(normal_plate = n$plate, tumor_plate = t$plate, same_plate = n$plate == t$plate,
         normal_center = n$aliquot_center, tumor_center = t$aliquot_center,
         same_center = n$aliquot_center == t$aliquot_center, tss = n$tss,
         normal_preservation = n$preservation_method, tumor_preservation = t$preservation_method)
  }, by = case_id]
  fwrite(paired_batches, file.path(qc_dir, "paired_batch_metadata.tsv"), sep = "\t")

  plot_data <- get_plot_data(primary_results)
  volcano_data <- plot_data[!is.na(padj)]
  volcano_data[, minus_log10_fdr := -log10(pmax(padj, .Machine$double.xmin))]
  top_labels <- volcano_data[padj < 0.05 & nzchar(gene_name),
                             head(.SD, 4L), by = direction_fdr05]
  volcano <- ggplot(volcano_data, aes(log2FoldChange, minus_log10_fdr)) +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", linewidth = .4, color = "grey40") +
    geom_vline(xintercept = 0, linewidth = .35, color = "grey55") +
    geom_point(aes(color = direction_fdr05), size = .75, alpha = .7) +
    ggrepel::geom_text_repel(data = top_labels, aes(label = gene_name), size = 3, seed = 1) +
    scale_color_manual(values = result_colors) +
    labs(x = "log2 fold change (tumor / normal)", y = "-log10(BH-adjusted P value)") +
    theme_project
  save_figure(volcano, "volcano", 7.1, 5.3)

  save_ma_plot(primary_results)

  # Show the strongest 15 adjusted-P-value results in each direction, relative
  # to each gene's mean across the 116 matched samples.
  heat_genes <- plot_data[!is.na(padj) & padj < .05, head(.SD, 15L), by = direction_fdr05]
  if (nrow(heat_genes) > 1L) {
    heat <- vst_paired[heat_genes$gene_id, , drop = FALSE]
    heat <- t(scale(t(heat)))
    rownames(heat) <- make.unique(ifelse(nzchar(heat_genes$gene_name),
                                         heat_genes$gene_name, heat_genes$gene_id))
    ann <- data.frame(Tissue = paired$tissue_type, row.names = paired$sample_id)
    grid <- pheatmap::pheatmap(heat, cluster_rows = FALSE, cluster_cols = FALSE, show_colnames = FALSE,
      annotation_col = ann, annotation_colors = list(Tissue = tissue_colors), border_color = NA,
      fontsize_row = 8, angle_col = "0", gaps_col = seq(2, ncol(heat) - 2L, 2L), silent = TRUE,
      color = colorRampPalette(c("#295A85", "#F7F7F5", "#A33B30"))(100), legend = TRUE)
    save_figure(label_heatmap_legend(grid$gtable), "heatmap", 11.8, 8)
    fwrite(heat_genes[, .(gene_id, gene_name, padj, direction_fdr05)],
           file.path(results_dir, "heatmap_genes.tsv"), sep = "\t")
  }
  writeLines(capture.output(sessionInfo()), "results/session_info.txt")
  rm(full_counts, primary_dds)
}

# Construct the same explicit swap list in every process from the fixed curation tables.
audit <- fread(file.path(qc_dir, "duplicate_aliquots.tsv"))
excluded <- fread(file.path(derived, "exclusions.tsv"))
all_files <- fread(file.path(qc_dir, "all_files.tsv"))
eligible_ffpe <- all_files[excluded[exclusion_reason == "FFPE", file_id], on = "file_id"]
eligible_ffpe <- eligible_ffpe[case_id %chin% paired$case_id & tissue_type == "Tumor"]
setorder(eligible_ffpe, case_id, -assignment_fraction, -assigned, file_id)
eligible_ffpe <- eligible_ffpe[!duplicated(case_id)]
swap_metadata <- rbindlist(list(
  merge(paired[, .(case_id, tissue_type, sample_id, file_id)], audit[, .(sample_id, alternative_file_id)],
        by = "sample_id")[, sensitivity := "alternative_aliquot"],
  merge(paired[tissue_type == "Tumor", .(case_id, tissue_type, sample_id, file_id)],
        eligible_ffpe[, .(case_id, alternative_file_id = file_id)], by = "case_id")[, sensitivity := "ffpe_swap"]
), use.names = TRUE)
swap_metadata[, alternative_sample_id := all_files$sample_id[match(alternative_file_id, all_files$file_id)]]
swap_metadata[, alternative_aliquot := all_files$aliquot_id[match(alternative_file_id, all_files$file_id)]]

compare_runs <- function(reference, check, label, changed, patients) {
  both <- merge(reference[, .(gene_id, pvalue, padj, log2FoldChange)], check[, .(gene_id, pvalue, padj, log2FoldChange)],
                by = "gene_id", suffixes = c("_primary", "_sensitivity"))
  shared <- both[!is.na(pvalue_primary) & !is.na(pvalue_sensitivity) &
                   is.finite(log2FoldChange_primary) & is.finite(log2FoldChange_sensitivity)]
  shared_adjusted <- both[!is.na(padj_primary) & !is.na(padj_sensitivity)]
  sig_a <- shared_adjusted$padj_primary < 0.05
  sig_b <- shared_adjusted$padj_sensitivity < 0.05
  same_sign <- sign(shared_adjusted$log2FoldChange_primary) == sign(shared_adjusted$log2FoldChange_sensitivity)
  data.table(run = label, patients = patients, samples_swapped = changed,
             shared_wald = nrow(shared), shared_bh = nrow(shared_adjusted),
             lfc_spearman = cor(shared$log2FoldChange_primary, shared$log2FoldChange_sensitivity, method = "spearman"),
             median_abs_lfc_change = median(abs(shared$log2FoldChange_primary - shared$log2FoldChange_sensitivity)),
             both_fdr05 = sum(sig_a & sig_b), both_fdr05_same_direction = sum(sig_a & sig_b & same_sign),
             primary_only_fdr05 = sum(sig_a & !sig_b), sensitivity_only_fdr05 = sum(sig_b & !sig_a),
             jaccard_fdr05 = if (any(sig_a | sig_b)) sum(sig_a & sig_b) / sum(sig_a | sig_b) else NA_real_)
}


oct_cases <- paired[preservation_method == "OCT", unique(case_id)]
for (scenario in intersect(stages, c("alternative_aliquot", "ffpe_swap"))) {
  swaps <- swap_metadata[sensitivity == scenario]
  if (nrow(swaps) == 0L) next
  alternatives <- readRDS(file.path(derived, "counts_alternatives.rds"))
  m <- copy(paired_counts)
  md <- copy(paired)
  new_counts <- alternatives[, swaps$alternative_file_id, drop = FALSE]
  expected_sizes <- all_files$assigned[match(swaps$alternative_file_id, all_files$file_id)]
  stopifnot(identical(rownames(new_counts), rownames(m)), !anyDuplicated(swaps$sample_id),
            all(colSums(new_counts) == expected_sizes))
  m[, swaps$sample_id] <- new_counts
  md[match(swaps$sample_id, sample_id), assigned := expected_sizes]
  fit_paired(m, md, scenario)
}

if ("without_oct" %chin% stages && length(oct_cases)) {
  subset <- paired[!case_id %chin% oct_cases]
  fit_paired(paired_counts[, subset$sample_id, drop = FALSE], subset, "without_oct")
}

if ("summarize" %chin% stages) {
  read_fit <- function(name) fread(file.path(results_dir, paste0(name, ".tsv")))
  read_stats <- function(name) fread(file.path(model_dir, paste0(name, ".tsv")))
  primary <- read_fit("paired_primary")
  primary_stats <- read_stats("paired_primary")
  stats <- list(primary_stats)
  comparisons <- list()
  for (scenario in scenarios) {
    changed <- nrow(swap_metadata[sensitivity == scenario])
    fitted <- changed > 0L || (scenario == "without_oct" && length(oct_cases) > 0L)
    model_stats <- if (fitted) read_stats(scenario) else primary_stats
    check <- if (fitted) read_fit(scenario) else primary
    if (fitted) stats[[scenario]] <- model_stats
    comparison <- compare_runs(primary, check, scenario, changed, model_stats$patients)
    comparison[, refit := fitted]
    comparisons[[scenario]] <- comparison
  }
  fwrite(swap_metadata, file.path(results_dir, "sensitivity_sample_swaps.tsv"), sep = "\t")
  fwrite(rbindlist(stats), file.path(results_dir, "model_summary.tsv"), sep = "\t")
  fwrite(rbindlist(comparisons), file.path(results_dir, "sensitivity_summary.tsv"), sep = "\t")
}
