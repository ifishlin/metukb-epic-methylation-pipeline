#!/usr/bin/env Rscript

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  path <- sub(file_arg, "", args[grep(file_arg, args)])
  if (length(path) > 0) {
    return(normalizePath(dirname(path[1]), winslash = "/", mustWork = FALSE))
  }

  ofile <- NULL
  if (!is.null(sys.frame(1)$ofile)) ofile <- sys.frame(1)$ofile
  if (is.null(ofile) && !is.null(sys.frames()[[1]]$ofile)) ofile <- sys.frames()[[1]]$ofile
  if (!is.null(ofile)) {
    return(normalizePath(dirname(ofile), winslash = "/", mustWork = FALSE))
  }

  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

script_dir <- get_script_dir()
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = FALSE)
source(file.path(project_root, "R", "00_project_config.R"))

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(pheatmap)
})

params <- list(
  mval_rds = files$mval_rds,
  beta_rds = files$beta_file,
  pca_metadata_file = file.path(dirs$pca_qc_dir, "tables", "pca_metadata_used.tsv"),
  sample_detp_file = file.path(dirs$methylation_dir, "sample_qc_detectionP.tsv"),
  bead_probe_qc_file = file.path(dirs$bead_qc_dir, "qc_summary_bead_count_probe_level.tsv"),
  outdir = file.path(dirs$dmp_main_dir, "..", "sample_outlier_qc"),
  figdir = file.path(dirs$dmp_main_fig_dir, "..", "sample_outlier_qc"),
  suspected_samples = c("C34", "60", "61", "63", "69"),
  density_probe_n = 100000,
  seed = 513,
  width = 10,
  height = 7,
  dpi = 300
)

params$outdir <- normalizePath(params$outdir, winslash = "/", mustWork = FALSE)
params$figdir <- normalizePath(params$figdir, winslash = "/", mustWork = FALSE)
table_dir <- file.path(params$outdir, "tables")
dir.create(table_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(params$figdir, recursive = TRUE, showWarnings = FALSE)

stop_if_missing <- function(x, label) {
  if (!file.exists(x)) stop(sprintf("Missing %s: %s", label, x), call. = FALSE)
}

read_tsv <- function(x) {
  fread(x, sep = "\t", header = TRUE, data.table = FALSE)
}

write_tsv <- function(x, file, row.names = FALSE, col.names = TRUE) {
  write.table(x, file = file, sep = "\t", quote = FALSE,
              row.names = row.names, col.names = col.names)
}

save_plot <- function(p, filename, width = params$width, height = params$height) {
  pdf_file <- file.path(params$figdir, paste0(filename, ".pdf"))
  png_file <- file.path(params$figdir, paste0(filename, ".png"))
  grDevices::pdf(pdf_file, width = width, height = height, useDingbats = FALSE)
  print(p)
  dev.off()
  ggsave(filename = png_file, plot = p, width = width, height = height, dpi = params$dpi)
}

sample_quantiles <- function(mat, prefix) {
  out <- data.frame(
    sample_id = colnames(mat),
    mean = colMeans(mat, na.rm = TRUE),
    sd = apply(mat, 2, sd, na.rm = TRUE),
    t(apply(mat, 2, quantile, probs = c(0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99), na.rm = TRUE)),
    stringsAsFactors = FALSE,
    check.names = FALSE
  )
  colnames(out) <- c("sample_id", paste0(prefix, c("_mean", "_sd", "_q01", "_q05", "_q25", "_q50", "_q75", "_q95", "_q99")))
  out
}

make_sample_long <- function(mat, value_name, probe_ids) {
  mat_use <- mat[probe_ids, , drop = FALSE]
  df <- as.data.frame(mat_use)
  df$probe_id <- rownames(df)
  long <- melt(
    as.data.table(df),
    id.vars = "probe_id",
    variable.name = "sample_id",
    value.name = value_name
  )
  long$sample_id <- as.character(long$sample_id)
  as.data.frame(long)
}

plot_density <- function(long_df, value_col, title_text, xlab_text) {
  ggplot(long_df, aes_string(x = value_col, group = "sample_id")) +
    geom_density(data = long_df[!long_df$suspected_sample, , drop = FALSE],
                 color = "grey75", alpha = 0.55, linewidth = 0.25) +
    geom_density(data = long_df[long_df$suspected_sample, , drop = FALSE],
                 aes(color = sample_id), linewidth = 0.8) +
    labs(title = title_text, x = xlab_text, y = "Density", color = "Suspected sample") +
    theme_bw(base_size = 12)
}

plot_distribution_summary <- function(summary_df, prefix, title_text, ylab_text) {
  q05 <- paste0(prefix, "_q05")
  q25 <- paste0(prefix, "_q25")
  q50 <- paste0(prefix, "_q50")
  q75 <- paste0(prefix, "_q75")
  q95 <- paste0(prefix, "_q95")

  plot_df <- summary_df[order(summary_df[[q50]], decreasing = FALSE), , drop = FALSE]
  plot_df$sample_id <- factor(plot_df$sample_id, levels = plot_df$sample_id)

  ggplot(plot_df, aes(x = sample_id)) +
    geom_linerange(aes_string(ymin = q05, ymax = q95, color = "suspected_sample"), linewidth = 0.35) +
    geom_rect(
      aes_string(
        xmin = "as.numeric(sample_id) - 0.35",
        xmax = "as.numeric(sample_id) + 0.35",
        ymin = q25,
        ymax = q75,
        fill = "suspected_sample"
      ),
      color = "black",
      linewidth = 0.2,
      alpha = 0.75
    ) +
    geom_point(aes_string(y = q50), size = 0.8) +
    scale_fill_manual(values = c(`FALSE` = "grey82", `TRUE` = "#D55E00")) +
    scale_color_manual(values = c(`FALSE` = "grey55", `TRUE` = "#D55E00")) +
    labs(title = title_text, x = "Sample", y = ylab_text, fill = "Suspected", color = "Suspected") +
    theme_bw(base_size = 11) +
    theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
}

for (nm in c("mval_rds", "beta_rds", "pca_metadata_file", "sample_detp_file", "bead_probe_qc_file")) {
  stop_if_missing(params[[nm]], nm)
}

cat("Reading methylation matrices...\n")
m_mat <- as.matrix(readRDS(params$mval_rds))
beta_mat <- as.matrix(readRDS(params$beta_rds))

common_samples <- intersect(colnames(m_mat), colnames(beta_mat))
m_mat <- m_mat[, common_samples, drop = FALSE]
beta_mat <- beta_mat[, common_samples, drop = FALSE]

metadata <- read_tsv(params$pca_metadata_file)
metadata <- metadata[match(common_samples, metadata$sample_id), , drop = FALSE]
if (!identical(common_samples, metadata$sample_id)) {
  stop("Sample order mismatch between methylation matrix and PCA metadata.", call. = FALSE)
}
metadata$array_id <- paste0(metadata$chip, "_", metadata$position)
metadata$suspected_sample <- metadata$sample_id %in% params$suspected_samples

cat("Computing sample-sample M-value correlations...\n")
sample_cor <- cor(m_mat, use = "pairwise.complete.obs")
write_tsv(as.data.frame(sample_cor), file.path(table_dir, "sample_sample_mvalue_correlation_matrix.tsv"), row.names = TRUE, col.names = NA)

cor_no_diag <- sample_cor
diag(cor_no_diag) <- NA_real_
cor_summary <- data.frame(
  sample_id = rownames(sample_cor),
  mean_correlation = rowMeans(cor_no_diag, na.rm = TRUE),
  median_correlation = apply(cor_no_diag, 1, median, na.rm = TRUE),
  min_correlation = apply(cor_no_diag, 1, min, na.rm = TRUE),
  max_correlation = apply(cor_no_diag, 1, max, na.rm = TRUE),
  stringsAsFactors = FALSE
)
cor_summary$correlation_rank_low_to_high <- rank(cor_summary$mean_correlation, ties.method = "first")
iqr_cutoff <- quantile(cor_summary$mean_correlation, 0.25, na.rm = TRUE) - 1.5 * IQR(cor_summary$mean_correlation, na.rm = TRUE)
cor_summary$low_correlation_flag <- cor_summary$mean_correlation < iqr_cutoff
cor_summary$suspected_sample <- cor_summary$sample_id %in% params$suspected_samples
write_tsv(cor_summary, file.path(table_dir, "sample_correlation_summary.tsv"))
write_tsv(cor_summary[order(cor_summary$mean_correlation), , drop = FALSE],
          file.path(table_dir, "sample_correlation_summary_ranked.tsv"))

cat("Summarizing methylation distributions...\n")
beta_summary <- sample_quantiles(beta_mat, "beta")
m_summary <- sample_quantiles(m_mat, "mvalue")
dist_summary <- merge(beta_summary, m_summary, by = "sample_id", sort = FALSE)
dist_summary$suspected_sample <- dist_summary$sample_id %in% params$suspected_samples
write_tsv(dist_summary, file.path(table_dir, "sample_methylation_distribution_summary.tsv"))

sample_detp <- read_tsv(params$sample_detp_file)
bead_qc <- read_tsv(params$bead_probe_qc_file)
array_qc <- merge(
  sample_detp[, intersect(c("sample", "sample_fail_prop", "keep_sample"), colnames(sample_detp)), drop = FALSE],
  bead_qc[, intersect(c("sample", "frac_beads_lt3", "frac_beads_lt5", "mean_beads", "median_beads", "flag_lt3_over_1pct", "flag_lt5_over_5pct"), colnames(bead_qc)), drop = FALSE],
  by = "sample",
  all = TRUE,
  sort = FALSE
)
array_qc <- merge(
  metadata[, intersect(c("sample_id", "array_id", "group", "sex", "age_op", "wbc", "age_cat_70_80", "wbc_cat_10", "pathogen_merged_group", "bacteria_aggressive_group", "bacteria_any_group", "suspected_sample"), colnames(metadata)), drop = FALSE],
  array_qc,
  by.x = "array_id",
  by.y = "sample",
  all.x = TRUE,
  sort = FALSE
)
write_tsv(array_qc, file.path(table_dir, "array_qc_summary_by_sample.tsv"))

combined <- Reduce(function(x, y) merge(x, y, by = "sample_id", all = TRUE, sort = FALSE), list(
  metadata[, intersect(c("sample_id", "array_id", "group", "sex", "age_op", "wbc", "age_cat_70_80", "wbc_cat_10", "pathogen_merged_group", "bacteria_aggressive_group", "bacteria_any_group", "suspected_sample"), colnames(metadata)), drop = FALSE],
  cor_summary[, setdiff(colnames(cor_summary), "suspected_sample"), drop = FALSE],
  dist_summary[, setdiff(colnames(dist_summary), "suspected_sample"), drop = FALSE],
  array_qc[, setdiff(colnames(array_qc), c("array_id", "group", "sex", "age_op", "wbc", "age_cat_70_80", "wbc_cat_10", "pathogen_merged_group", "bacteria_aggressive_group", "bacteria_any_group", "suspected_sample")), drop = FALSE]
))
combined$suspected_sample <- combined$sample_id %in% params$suspected_samples
combined <- combined[match(common_samples, combined$sample_id), , drop = FALSE]
write_tsv(combined, file.path(table_dir, "sample_outlier_qc_summary.tsv"))
write_tsv(combined[combined$suspected_sample, , drop = FALSE],
          file.path(table_dir, "suspected_sample_qc_summary.tsv"))

cat("Generating figures...\n")
annotation_col <- metadata[, intersect(c("group", "sex", "age_cat_70_80", "wbc_cat_10", "bacteria_aggressive_group", "bacteria_any_group", "suspected_sample"), colnames(metadata)), drop = FALSE]
rownames(annotation_col) <- metadata$sample_id
annotation_col$suspected_sample <- factor(
  ifelse(annotation_col$suspected_sample, "suspected", "not_suspected"),
  levels = c("not_suspected", "suspected")
)

pheatmap(
  sample_cor,
  annotation_col = annotation_col,
  annotation_row = annotation_col,
  clustering_distance_rows = as.dist(1 - sample_cor),
  clustering_distance_cols = as.dist(1 - sample_cor),
  main = "Sample-sample M-value correlation",
  filename = file.path(params$figdir, "01_sample_sample_mvalue_correlation_heatmap.pdf"),
  width = 10,
  height = 10,
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 6
)
grDevices::png(file.path(params$figdir, "01_sample_sample_mvalue_correlation_heatmap.png"), width = 3000, height = 3000, res = 300)
pheatmap(
  sample_cor,
  annotation_col = annotation_col,
  annotation_row = annotation_col,
  clustering_distance_rows = as.dist(1 - sample_cor),
  clustering_distance_cols = as.dist(1 - sample_cor),
  main = "Sample-sample M-value correlation",
  fontsize = 8,
  fontsize_row = 6,
  fontsize_col = 6
)
dev.off()

cor_plot_df <- merge(cor_summary, metadata[, c("sample_id", "group", "bacteria_aggressive_group", "bacteria_any_group"), drop = FALSE], by = "sample_id", all.x = TRUE, sort = FALSE)
cor_plot_df <- cor_plot_df[order(cor_plot_df$mean_correlation), , drop = FALSE]
cor_plot_df$sample_id <- factor(cor_plot_df$sample_id, levels = cor_plot_df$sample_id)
p_cor <- ggplot(cor_plot_df, aes(x = sample_id, y = mean_correlation, fill = suspected_sample)) +
  geom_col() +
  geom_hline(yintercept = iqr_cutoff, linetype = 2, color = "#D55E00") +
  scale_fill_manual(values = c(`FALSE` = "grey70", `TRUE` = "#D55E00")) +
  labs(title = "Mean sample-sample M-value correlation", x = "Sample", y = "Mean correlation", fill = "Suspected") +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
save_plot(p_cor, "02_mean_mvalue_correlation_by_sample", width = 11, height = 5.5)

set.seed(params$seed)
common_probes <- intersect(rownames(beta_mat), rownames(m_mat))
probe_n <- min(params$density_probe_n, length(common_probes))
density_probes <- sample(common_probes, probe_n)

beta_long <- make_sample_long(beta_mat, "beta", density_probes)
m_long <- make_sample_long(m_mat, "mvalue", density_probes)
beta_long <- merge(beta_long, metadata[, c("sample_id", "suspected_sample"), drop = FALSE], by = "sample_id", all.x = TRUE)
m_long <- merge(m_long, metadata[, c("sample_id", "suspected_sample"), drop = FALSE], by = "sample_id", all.x = TRUE)

p_beta_density <- plot_density(beta_long, "beta", sprintf("Beta-value density by sample (%d sampled CpGs)", probe_n), "Beta value")
save_plot(p_beta_density, "03_beta_density_by_sample", width = 9, height = 6)

p_m_density <- plot_density(m_long, "mvalue", sprintf("M-value density by sample (%d sampled CpGs)", probe_n), "M value")
save_plot(p_m_density, "04_mvalue_density_by_sample", width = 9, height = 6)

p_beta_box <- plot_distribution_summary(dist_summary, "beta", "Beta-value distribution summary by sample", "Beta value")
save_plot(p_beta_box, "05_beta_distribution_boxplot_by_sample", width = 12, height = 5.5)

p_m_box <- plot_distribution_summary(dist_summary, "mvalue", "M-value distribution summary by sample", "M value")
save_plot(p_m_box, "06_mvalue_distribution_boxplot_by_sample", width = 12, height = 5.5)

manifest <- data.frame(
  file = c(
    file.path("tables", "sample_sample_mvalue_correlation_matrix.tsv"),
    file.path("tables", "sample_correlation_summary.tsv"),
    file.path("tables", "sample_correlation_summary_ranked.tsv"),
    file.path("tables", "sample_methylation_distribution_summary.tsv"),
    file.path("tables", "array_qc_summary_by_sample.tsv"),
    file.path("tables", "sample_outlier_qc_summary.tsv"),
    file.path("tables", "suspected_sample_qc_summary.tsv"),
    "01_sample_sample_mvalue_correlation_heatmap.pdf",
    "02_mean_mvalue_correlation_by_sample.pdf",
    "03_beta_density_by_sample.pdf",
    "04_mvalue_density_by_sample.pdf",
    "05_beta_distribution_boxplot_by_sample.pdf",
    "06_mvalue_distribution_boxplot_by_sample.pdf"
  ),
  use_for = c(
    "full sample-sample M-value correlation matrix",
    "sample-level correlation metrics and low-correlation flag",
    "sample-level correlation metrics sorted from lowest to highest",
    "per-sample Beta and M-value distribution quantiles",
    "detection P and bead-count QC mapped to sample IDs",
    "combined sample outlier QC summary",
    "combined QC summary for C34, 60, 61, 63, and 69",
    "sample-sample methylation correlation heatmap",
    "mean methylation correlation by sample with suspected samples highlighted",
    "Beta-value density curves with suspected samples highlighted",
    "M-value density curves with suspected samples highlighted",
    "Beta-value quantile boxplot-style summary by sample",
    "M-value quantile boxplot-style summary by sample"
  ),
  stringsAsFactors = FALSE
)
write_tsv(manifest, file.path(params$outdir, "sample_outlier_qc_manifest.tsv"))

writeLines(
  capture.output(sessionInfo()),
  con = file.path(params$outdir, "sessionInfo_sample_outlier_qc.txt")
)

cat("Done. Sample outlier QC outputs written to:\n")
cat("  Tables: ", table_dir, "\n", sep = "")
cat("  Figures: ", params$figdir, "\n", sep = "")
