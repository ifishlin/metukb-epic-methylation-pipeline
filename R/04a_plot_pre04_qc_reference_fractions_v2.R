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
source(file.path(script_dir, "00_project_paths_config_v5.R"))

## =========================================================
## Plot pre-DMP QC / reference / fraction results
## Reads only outputs from steps 01-04
## =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
  library(pheatmap)
})

## =========================
## 1. User settings
## =========================
params <- list(
  bead_qc_dir = dirs$bead_qc_dir,
  methylation_dir = dirs$methylation_dir,
  reference_dir = dirs$reference_dir,
  fractions_dir = dirs$fractions_dir,
  phenotype_file = files$phenotype_file,
  outdir = file.path(dirs$figures_dir, "pre04_qc_reference_fractions"),

  group_col = "group",
  pheno_sample_col = "sample_id",

  top_probe_n = 50,
  width = 8,
  height = 6,
  dpi = 300
)

dir.create(params$outdir, recursive = TRUE, showWarnings = FALSE)

plot_dirs <- list(
  bead_qc = file.path(params$outdir, "01_bead_qc"),
  preprocessing = file.path(params$outdir, "02_preprocessing"),
  reference = file.path(params$outdir, "03_reference"),
  fractions = file.path(params$outdir, "04_fractions")
)
invisible(lapply(plot_dirs, function(d) dir.create(d, recursive = TRUE, showWarnings = FALSE)))

## =========================
## 2. Helper functions
## =========================
stop_if_missing <- function(x, label) {
  if (!file.exists(x)) {
    stop(sprintf("Missing %s: %s", label, x), call. = FALSE)
  }
}

read_table_auto <- function(file) {
  ext <- tolower(tools::file_ext(file))

  if (ext == "csv") {
    fread(file, sep = ",", header = TRUE, data.table = FALSE)
  } else if (ext %in% c("tsv", "txt")) {
    fread(file, sep = "\t", header = TRUE, data.table = FALSE)
  } else {
    stop(sprintf("Unsupported file extension for %s", file), call. = FALSE)
  }
}

write_tsv <- function(x, file, row.names = FALSE, col.names = TRUE) {
  write.table(x, file = file, sep = "\t", quote = FALSE,
              row.names = row.names, col.names = col.names)
}

save_plot <- function(p, filename, subdir, width = params$width, height = params$height) {
  pdf_file <- file.path(subdir, paste0(filename, ".pdf"))
  png_file <- file.path(subdir, paste0(filename, ".png"))

  grDevices::pdf(pdf_file, width = width, height = height, useDingbats = FALSE)
  print(p)
  dev.off()

  ggsave(filename = png_file, plot = p, width = width, height = height, dpi = params$dpi)
}

make_long_df <- function(df, id_col, value_cols, value_name, timevar_name) {
  out <- reshape(
    df[, c(id_col, value_cols), drop = FALSE],
    varying = value_cols,
    v.names = value_name,
    timevar = timevar_name,
    times = value_cols,
    direction = "long"
  )
  rownames(out) <- NULL
  out
}

## =========================
## 3. File paths
## =========================
files_in <- list(
  bead_probe_qc = file.path(params$bead_qc_dir, "qc_summary_bead_count_probe_level.tsv"),
  bead_probe_low = file.path(params$bead_qc_dir, "qc_summary_low_bead_by_probe.tsv"),

  sample_detp = file.path(params$methylation_dir, "sample_qc_detectionP.tsv"),
  probe_detp = file.path(params$methylation_dir, "probe_qc_detectionP.tsv"),
  preprocessing_summary = file.path(params$methylation_dir, "preprocessing_summary.tsv"),

  ref_candidates = file.path(params$reference_dir, "pbmc_5cell_reference_candidates_summary.tsv"),
  ref_selected = file.path(params$reference_dir, "pbmc_5cell_reference_selected_info.tsv"),
  ref_counts = file.path(params$reference_dir, "pbmc_5cell_reference_celltype_counts.tsv"),
  ref_selected_rds = files$pbmc_reference_file,

  fractions = file.path(params$fractions_dir, "fractions.tsv"),
  fraction_summary = file.path(params$fractions_dir, "fraction_summary.tsv")
)

for (nm in names(files_in)) {
  stop_if_missing(files_in[[nm]], nm)
}

## =========================
## 4. Read data
## =========================
bead_probe_qc <- read_table_auto(files_in$bead_probe_qc)
bead_probe_low <- read_table_auto(files_in$bead_probe_low)

sample_detp <- read_table_auto(files_in$sample_detp)
probe_detp <- read_table_auto(files_in$probe_detp)
preprocessing_summary <- read_table_auto(files_in$preprocessing_summary)

ref_candidates <- read_table_auto(files_in$ref_candidates)
ref_selected <- read_table_auto(files_in$ref_selected)
ref_counts <- read_table_auto(files_in$ref_counts)
ref_selected_mat <- readRDS(files_in$ref_selected_rds)
ref_selected_mat <- as.matrix(ref_selected_mat)

fractions <- read_table_auto(files_in$fractions)
fraction_summary <- read_table_auto(files_in$fraction_summary)

pheno <- NULL
if (file.exists(params$phenotype_file)) {
  pheno <- read_table_auto(params$phenotype_file)
}

theme_set(theme_bw(base_size = 12))

## =========================
## 5. Bead QC plots
## =========================
bead_probe_qc <- bead_probe_qc[order(bead_probe_qc$frac_beads_lt3, decreasing = TRUE), , drop = FALSE]
bead_probe_qc$sample <- factor(bead_probe_qc$sample, levels = bead_probe_qc$sample)

p_bead_sample <- ggplot(bead_probe_qc, aes(x = sample, y = frac_beads_lt3)) +
  geom_col(width = 0.75) +
  geom_hline(yintercept = 0.01, linetype = 2) +
  labs(
    title = "Sample-level low-bead proportion",
    x = NULL,
    y = "Fraction of probes with bead count < 3"
  ) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8))
save_plot(p_bead_sample, "01_sample_low_bead_fraction", plot_dirs$bead_qc, width = 10, height = 5)

p_bead_mean <- ggplot(bead_probe_qc, aes(x = frac_beads_lt3, y = mean_beads)) +
  geom_point(size = 2, alpha = 0.8) +
  labs(
    title = "Sample-level bead QC summary",
    x = "Fraction of probes with bead count < 3",
    y = "Mean bead count"
  )
save_plot(p_bead_mean, "02_sample_low_bead_vs_mean_beads", plot_dirs$bead_qc)

p_probe_hist <- ggplot(bead_probe_low, aes(x = frac_samples_lt3)) +
  geom_histogram(bins = 50, boundary = 0) +
  labs(
    title = "Probe-level low-bead distribution",
    x = "Fraction of samples with bead count < 3",
    y = "Number of probes"
  )
save_plot(p_probe_hist, "03_probe_low_bead_histogram", plot_dirs$bead_qc)

bead_probe_low_top <- bead_probe_low[order(bead_probe_low$frac_samples_lt3, decreasing = TRUE), , drop = FALSE]
bead_probe_low_top <- bead_probe_low_top[seq_len(min(params$top_probe_n, nrow(bead_probe_low_top))), , drop = FALSE]
bead_probe_low_top$probe_id <- factor(bead_probe_low_top$probe_id, levels = rev(bead_probe_low_top$probe_id))

p_probe_top <- ggplot(bead_probe_low_top, aes(x = frac_samples_lt3, y = probe_id)) +
  geom_col() +
  labs(
    title = sprintf("Top %d probes with highest low-bead frequency", nrow(bead_probe_low_top)),
    x = "Fraction of samples with bead count < 3",
    y = NULL
  )
save_plot(p_probe_top, "04_top_probes_low_bead_fraction", plot_dirs$bead_qc, width = 8, height = 10)

## =========================
## 6. Preprocessing QC plots
## =========================
preprocessing_summary$step <- factor(preprocessing_summary$step, levels = preprocessing_summary$step)

p_pre_flow <- ggplot(preprocessing_summary, aes(x = step, y = n)) +
  geom_col(width = 0.75) +
  geom_text(aes(label = n), vjust = -0.35, size = 3.2) +
  labs(
    title = "Preprocessing summary",
    x = NULL,
    y = "Count"
  ) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
save_plot(p_pre_flow, "01_preprocessing_flow", plot_dirs$preprocessing, width = 11, height = 5.5)

sample_detp <- sample_detp[order(sample_detp$sample_fail_prop, decreasing = TRUE), , drop = FALSE]
sample_detp$sample <- factor(sample_detp$sample, levels = sample_detp$sample)

p_sample_detp <- ggplot(sample_detp, aes(x = sample, y = sample_fail_prop, fill = keep_sample)) +
  geom_col(width = 0.75) +
  geom_hline(yintercept = 0.01, linetype = 2) +
  labs(
    title = "Sample detection P fail proportion",
    x = NULL,
    y = "Fraction of probes with detection P > cutoff"
  ) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8))
save_plot(p_sample_detp, "02_sample_detectionP_fail_fraction", plot_dirs$preprocessing, width = 10, height = 5)

p_probe_detp <- ggplot(probe_detp, aes(x = fail_prop)) +
  geom_histogram(bins = 50, boundary = 0) +
  geom_vline(xintercept = 0.05, linetype = 2) +
  labs(
    title = "Probe detection P fail proportion",
    x = "Fraction of samples with detection P > cutoff",
    y = "Number of probes"
  )
save_plot(p_probe_detp, "03_probe_detectionP_fail_histogram", plot_dirs$preprocessing)

## =========================
## 7. Reference plots
## =========================
ref_counts$CellType <- factor(ref_counts$CellType, levels = ref_counts$CellType)

p_ref_counts <- ggplot(ref_counts, aes(x = CellType, y = N)) +
  geom_col(width = 0.75) +
  geom_text(aes(label = N), vjust = -0.35, size = 3.2) +
  labs(
    title = "GSE35069 reference sample counts by cell type",
    x = NULL,
    y = "Number of samples"
  ) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
save_plot(p_ref_counts, "01_reference_celltype_counts", plot_dirs$reference)

ref_candidates$selected <- FALSE
if ("candidate_name" %in% colnames(ref_selected) && nrow(ref_selected) > 0) {
  ref_candidates$selected <- ref_candidates$candidate_name %in% ref_selected$candidate_name
}

metrics_to_plot <- intersect(
  c("n_common_cpg", "mean_abs_ref_cor", "near_boundary_rate", "mean_fraction_sd"),
  colnames(ref_candidates)
)

if (length(metrics_to_plot) > 0) {
  ref_long <- make_long_df(
    df = ref_candidates,
    id_col = "candidate_name",
    value_cols = metrics_to_plot,
    value_name = "value",
    timevar_name = "metric"
  )
  ref_long$selected <- ref_candidates$selected[match(ref_long$candidate_name, ref_candidates$candidate_name)]
  ref_long$candidate_name <- factor(ref_long$candidate_name, levels = ref_candidates$candidate_name)

  p_ref_cmp <- ggplot(ref_long, aes(x = candidate_name, y = value, fill = selected)) +
    geom_col() +
    facet_wrap(~ metric, scales = "free_y") +
    labs(
      title = "Reference candidate comparison",
      x = NULL,
      y = "Value"
    ) +
    theme(axis.text.x = element_text(angle = 35, hjust = 1))
  save_plot(p_ref_cmp, "02_reference_candidate_comparison", plot_dirs$reference, width = 11, height = 7)
}

if ("total_rank" %in% colnames(ref_candidates)) {
  ref_candidates$rank_plot_name <- factor(ref_candidates$candidate_name, levels = rev(ref_candidates$candidate_name))

  p_ref_rank <- ggplot(ref_candidates, aes(x = total_rank, y = rank_plot_name, fill = selected)) +
    geom_col() +
    labs(
      title = "Reference candidate total rank",
      x = "Total rank (lower is better)",
      y = NULL
    )
  save_plot(p_ref_rank, "03_reference_candidate_total_rank", plot_dirs$reference, width = 8, height = 5)
}

if (!is.null(ref_selected_mat) && ncol(ref_selected_mat) > 1) {
  ref_cor_mat <- suppressWarnings(cor(ref_selected_mat, use = "pairwise.complete.obs"))
  pheatmap(
    ref_cor_mat,
    cluster_rows = FALSE,
    cluster_cols = FALSE,
    display_numbers = TRUE,
    main = "Selected reference: cell-type correlation matrix",
    filename = file.path(plot_dirs$reference, "04_selected_reference_correlation_heatmap.pdf"),
    width = 6,
    height = 5.5
  )

  write_tsv(
    as.data.frame(ref_cor_mat),
    file.path(plot_dirs$reference, "04_selected_reference_correlation_matrix.tsv"),
    row.names = TRUE,
    col.names = NA
  )
}

## =========================
## 8. Fraction plots
## =========================
fraction_cols <- setdiff(colnames(fractions), "sample_id")

fractions_long <- make_long_df(
  df = fractions,
  id_col = "sample_id",
  value_cols = fraction_cols,
  value_name = "fraction",
  timevar_name = "cell_type"
)

fractions_plot_df <- fractions
if (!is.null(pheno) &&
    params$pheno_sample_col %in% colnames(pheno) &&
    params$group_col %in% colnames(pheno)) {
  fractions_plot_df <- merge(
    fractions_plot_df,
    pheno[, c(params$pheno_sample_col, params$group_col), drop = FALSE],
    by.x = "sample_id",
    by.y = params$pheno_sample_col,
    all.x = TRUE,
    sort = FALSE
  )
}

fractions_long <- merge(
  fractions_long,
  fractions_plot_df[, intersect(c("sample_id", params$group_col), colnames(fractions_plot_df)), drop = FALSE],
  by = "sample_id",
  all.x = TRUE,
  sort = FALSE
)

sample_order <- fractions$sample_id
if (params$group_col %in% colnames(fractions_plot_df)) {
  ord <- order(fractions_plot_df[[params$group_col]], fractions_plot_df$sample_id)
  sample_order <- fractions_plot_df$sample_id[ord]
}
fractions_long$sample_id <- factor(fractions_long$sample_id, levels = sample_order)

p_frac_stack <- ggplot(fractions_long, aes(x = sample_id, y = fraction, fill = cell_type)) +
  geom_col(width = 0.85) +
  labs(
    title = "Estimated PBMC fractions by sample",
    x = NULL,
    y = "Estimated fraction"
  ) +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))
save_plot(p_frac_stack, "01_fractions_stacked_by_sample", plot_dirs$fractions, width = 12, height = 5.5)

if (params$group_col %in% colnames(fractions_long) && any(!is.na(fractions_long[[params$group_col]]))) {
  p_frac_group <- ggplot(fractions_long, aes_string(x = params$group_col, y = "fraction", fill = params$group_col)) +
    geom_violin(trim = FALSE, alpha = 0.4) +
    geom_boxplot(width = 0.18, outlier.size = 0.6) +
    facet_wrap(~ cell_type, scales = "free_y") +
    labs(
      title = "Estimated PBMC fractions by group",
      x = NULL,
      y = "Estimated fraction"
    ) +
    theme(legend.position = "none")
  save_plot(p_frac_group, "02_fractions_by_group", plot_dirs$fractions, width = 10, height = 6)
}

frac_cor <- cor(fractions[, fraction_cols, drop = FALSE], use = "pairwise.complete.obs")
pheatmap(
  frac_cor,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  display_numbers = TRUE,
  number_format = "%.2f",
  filename = file.path(plot_dirs$fractions, "03_fraction_correlation_heatmap.pdf"),
  width = 5,
  height = 4.5
)

p_frac_summary <- ggplot(fraction_summary, aes(x = metric, y = value)) +
  geom_col(width = 0.75) +
  geom_text(aes(label = value), vjust = -0.35, size = 3.2) +
  labs(
    title = "Fraction estimation summary",
    x = NULL,
    y = "Value"
  ) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))
save_plot(p_frac_summary, "04_fraction_summary", plot_dirs$fractions, width = 8, height = 4.5)

## =========================
## 9. Save plot manifest
## =========================
plot_manifest <- data.frame(
  file = c(
    file.path("01_bead_qc", "01_sample_low_bead_fraction.pdf"),
    file.path("01_bead_qc", "02_sample_low_bead_vs_mean_beads.pdf"),
    file.path("01_bead_qc", "03_probe_low_bead_histogram.pdf"),
    file.path("01_bead_qc", "04_top_probes_low_bead_fraction.pdf"),

    file.path("02_preprocessing", "01_preprocessing_flow.pdf"),
    file.path("02_preprocessing", "02_sample_detectionP_fail_fraction.pdf"),
    file.path("02_preprocessing", "03_probe_detectionP_fail_histogram.pdf"),

    file.path("03_reference", "01_reference_celltype_counts.pdf"),
    file.path("03_reference", "02_reference_candidate_comparison.pdf"),

    file.path("04_fractions", "01_fractions_stacked_by_sample.pdf"),
    file.path("04_fractions", "03_fraction_correlation_heatmap.pdf"),
    file.path("04_fractions", "04_fraction_summary.pdf")
  ),
  use_for = c(
    "sample-level low-bead QC",
    "low-bead vs mean-bead relationship",
    "probe-level low-bead distribution",
    "top probes with frequent low-bead counts",

    "preprocessing flow summary",
    "sample detection P QC",
    "probe detection P QC",

    "reference cell-type counts",
    "reference candidate comparison",

    "fraction stacked barplot by sample",
    "fraction correlation heatmap",
    "fraction estimation summary"
  ),
  stringsAsFactors = FALSE
)

if ("total_rank" %in% colnames(ref_candidates)) {
  plot_manifest <- rbind(
    plot_manifest,
    data.frame(
      file = file.path("03_reference", "03_reference_candidate_total_rank.pdf"),
      use_for = "reference candidate total rank",
      stringsAsFactors = FALSE
    )
  )
}

if (!is.null(ref_selected_mat) && ncol(ref_selected_mat) > 1) {
  plot_manifest <- rbind(
    plot_manifest,
    data.frame(
      file = file.path("03_reference", "04_selected_reference_correlation_heatmap.pdf"),
      use_for = "selected reference correlation heatmap",
      stringsAsFactors = FALSE
    )
  )
}

if (params$group_col %in% colnames(fractions_long) && any(!is.na(fractions_long[[params$group_col]]))) {
  plot_manifest <- rbind(
    plot_manifest,
    data.frame(
      file = file.path("04_fractions", "02_fractions_by_group.pdf"),
      use_for = "fraction violin plots by group",
      stringsAsFactors = FALSE
    )
  )
}

write_tsv(plot_manifest, file.path(params$outdir, "plot_manifest_pre04.tsv"))

writeLines(
  capture.output(sessionInfo()),
  con = file.path(params$outdir, "sessionInfo_pre04_plotting.txt")
)

cat("Done. Pre-04 figures written to: ", params$outdir, "\n", sep = "")
