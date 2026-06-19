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
source(file.path(script_dir, "00_project_config.R"))

## =========================================================
## Plot candidate main-model DMP outputs and downstream interpretation outputs
## Reads files saved by 05_run_dmp_main_and_sensitivity_v11.R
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
  main_outdir = dirs$dmp_main_dir,
  main_figdir = dirs$dmp_main_fig_dir,
  top_heatmap_n = 50,
  top_boxplot_n = 6,
  width = 8,
  height = 6,
  dpi = 300
)

dir.create(params$main_figdir, recursive = TRUE, showWarnings = FALSE)

main_fig_subdirs <- list(
  overview = file.path(params$main_figdir, "01_overview"),
  covariates = file.path(params$main_figdir, "02_covariates"),
  main_model = file.path(params$main_figdir, "03_main_model"),
  downstream = file.path(params$main_figdir, "04_downstream"),
  candidate_models = file.path(params$main_figdir, "05_candidate_models")
)

invisible(lapply(main_fig_subdirs, function(d) dir.create(d, recursive = TRUE, showWarnings = FALSE)))

## =========================
## 2. Helper functions
## =========================
stop_if_missing <- function(x) {
  if (!file.exists(x)) {
    stop(sprintf("Required file not found: %s", x), call. = FALSE)
  }
}

read_tsv <- function(x) {
  fread(x, sep = "\t", header = TRUE, data.table = FALSE)
}

save_plot <- function(p, filename, subdir, width = params$width, height = params$height) {
  pdf_file <- file.path(subdir, paste0(filename, ".pdf"))
  png_file <- file.path(subdir, paste0(filename, ".png"))

  grDevices::pdf(pdf_file, width = width, height = height, useDingbats = FALSE)
  print(p)
  dev.off()

  ggsave(filename = png_file, plot = p, width = width, height = height, dpi = params$dpi)
}

save_plot_raster_pdf <- function(p, filename, subdir, width = params$width, height = params$height, dpi = params$dpi) {
  if (!requireNamespace("png", quietly = TRUE)) {
    stop("Package 'png' is required for raster-style PDF export.", call. = FALSE)
  }

  png_file <- file.path(subdir, paste0(filename, ".png"))
  pdf_file <- file.path(subdir, paste0(filename, ".pdf"))

  ggsave(filename = png_file, plot = p, width = width, height = height, dpi = dpi)

  img <- png::readPNG(png_file)
  grDevices::pdf(pdf_file, width = width, height = height, useDingbats = FALSE)
  grid::grid.newpage()
  grid::grid.raster(img, width = grid::unit(1, "npc"), height = grid::unit(1, "npc"), interpolate = FALSE)
  dev.off()
}

make_qq_df <- function(pvals) {
  pvals <- pvals[is.finite(pvals) & !is.na(pvals) & pvals > 0 & pvals <= 1]
  n <- length(pvals)
  p_sorted <- sort(pvals)
  data.frame(
    expected = -log10(ppoints(n)),
    observed = -log10(p_sorted)
  )
}

make_long_from_matrix <- function(mat, sample_order) {
  df <- as.data.frame(mat)
  df$cpg_id <- rownames(df)
  long <- reshape(
    df,
    varying = sample_order,
    v.names = "value",
    timevar = "sample_id",
    times = sample_order,
    direction = "long"
  )
  rownames(long) <- NULL
  long[, c("cpg_id", "sample_id", "value")]
}

make_scatter_plot <- function(df, model_a, model_b) {
  xcol <- paste0("logFC_", model_a)
  ycol <- paste0("logFC_", model_b)
  r <- suppressWarnings(cor(df[[xcol]], df[[ycol]], use = "pairwise.complete.obs"))

  ggplot(df, aes_string(x = xcol, y = ycol)) +
    geom_point(alpha = 0.5, size = 0.8) +
    geom_abline(slope = 1, intercept = 0, linetype = 2) +
    labs(
      title = paste0(model_a, " vs ", model_b, " (r = ", round(r, 3), ")"),
      x = xcol,
      y = ycol
    ) +
    theme_bw(base_size = 12)
}


make_composition_plot <- function(count_df, feature_name, title_text = NULL) {
  value_cols <- setdiff(colnames(count_df), "group")
  long <- reshape(
    count_df,
    varying = value_cols,
    v.names = "n",
    timevar = feature_name,
    times = value_cols,
    direction = "long"
  )
  rownames(long) <- NULL
  names(long)[names(long) == feature_name] <- "category"
  long$n <- suppressWarnings(as.numeric(long$n))

  ggplot(long, aes(x = group, y = n, fill = category)) +
    geom_col(position = "fill") +
    scale_y_continuous(labels = scales::percent_format()) +
    labs(title = ifelse(is.null(title_text), paste0(feature_name, " composition by group"), title_text),
         x = NULL, y = "Proportion", fill = feature_name) +
    theme_bw(base_size = 12)
}

count_table_to_long <- function(count_df, feature_name) {
  value_cols <- setdiff(colnames(count_df), "group")
  long <- reshape(
    count_df,
    varying = value_cols,
    v.names = "n",
    timevar = feature_name,
    times = value_cols,
    direction = "long"
  )
  rownames(long) <- NULL
  names(long)[names(long) == feature_name] <- "category"
  long$n <- suppressWarnings(as.numeric(long$n))
  long
}

make_count_plot <- function(count_df, feature_name, title_text = NULL) {
  long <- count_table_to_long(count_df, feature_name)
  ggplot(long, aes(x = group, y = n, fill = category)) +
    geom_col(position = "stack") +
    geom_text(aes(label = n), position = position_stack(vjust = 0.5), size = 3) +
    labs(title = ifelse(is.null(title_text), paste0(feature_name, " counts by group"), title_text),
         x = NULL, y = "Number of samples", fill = feature_name) +
    theme_bw(base_size = 12)
}

make_combined_count_plot <- function(specs, title_text) {
  long_all <- do.call(
    rbind,
    lapply(specs, function(spec) {
      tmp <- count_table_to_long(spec$df, spec$feature)
      tmp$feature <- spec$feature
      tmp
    })
  )
  long_all$feature <- factor(long_all$feature, levels = vapply(specs, function(x) x$feature, character(1)))

  ggplot(long_all, aes(x = group, y = n, fill = category)) +
    geom_col(position = "stack") +
    geom_text(aes(label = ifelse(n > 0, n, "")), position = position_stack(vjust = 0.5), size = 2.8) +
    facet_wrap(~ feature, scales = "free_y") +
    labs(title = title_text, x = NULL, y = "Number of samples", fill = "Category") +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))
}

make_combined_proportion_plot <- function(specs, title_text) {
  long_all <- do.call(
    rbind,
    lapply(specs, function(spec) {
      tmp <- count_table_to_long(spec$df, spec$feature)
      tmp$feature <- spec$feature
      tmp
    })
  )
  long_all$feature <- factor(long_all$feature, levels = vapply(specs, function(x) x$feature, character(1)))

  ggplot(long_all, aes(x = group, y = n, fill = category)) +
    geom_col(position = "fill") +
    scale_y_continuous(labels = scales::percent_format()) +
    facet_wrap(~ feature) +
    labs(title = title_text, x = NULL, y = "Proportion", fill = "Category") +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 20, hjust = 1))
}

make_pathogen_flag_heatmap <- function(pathogen_flags_by_sample) {
  flag_cols <- c("streptococcus_flag", "s_aureus_flag", "coagulase_neg_staph_flag", "enterococcus_flag")
  keep_cols <- c("sample_id", "group", "pathogen_merged_group", "staphylococcus_related", flag_cols)
  df <- pathogen_flags_by_sample[, intersect(keep_cols, colnames(pathogen_flags_by_sample)), drop = FALSE]
  df <- df[order(df$group, df$pathogen_merged_group, df$sample_id), , drop = FALSE]
  df$sample_id <- factor(df$sample_id, levels = df$sample_id)

  long <- reshape(
    df[, c("sample_id", "group", "pathogen_merged_group", flag_cols), drop = FALSE],
    varying = flag_cols,
    v.names = "positive",
    timevar = "pathogen",
    times = c("Streptococcus", "S. aureus", "CoNS", "Enterococcus"),
    direction = "long"
  )
  rownames(long) <- NULL
  long$positive <- factor(ifelse(as.numeric(long$positive) == 1, "positive", "negative"), levels = c("negative", "positive"))
  long$pathogen <- factor(long$pathogen, levels = c("Streptococcus", "S. aureus", "CoNS", "Enterococcus"))

  ggplot(long, aes(x = sample_id, y = pathogen, fill = positive)) +
    geom_tile(color = "grey80") +
    facet_grid(group ~ pathogen_merged_group, scales = "free_x", space = "free_x") +
    labs(title = "Original pathogen flags by sample", x = "Samples", y = NULL, fill = NULL) +
    theme_bw(base_size = 11) +
    theme(
      axis.text.x = element_blank(),
      axis.ticks.x = element_blank(),
      panel.spacing.x = grid::unit(0.7, "lines")
    )
}

make_original_pathogen_count_plot <- function(original_pathogen_counts) {
  original_pathogen_counts$n_positive <- suppressWarnings(as.numeric(original_pathogen_counts$n_positive))
  ggplot(original_pathogen_counts, aes(x = pathogen, y = n_positive, fill = group)) +
    geom_col(position = position_dodge(width = 0.75), width = 0.7) +
    geom_text(aes(label = n_positive), position = position_dodge(width = 0.75), vjust = -0.3, size = 3) +
    labs(title = "Original pathogen-positive counts by group", x = NULL, y = "Positive samples", fill = "Group") +
    theme_bw(base_size = 12) +
    theme(axis.text.x = element_text(angle = 25, hjust = 1))
}

read_optional_tsv <- function(x) {
  if (is.null(x) || length(x) != 1L || !nzchar(x) || !file.exists(x)) return(NULL)
  tryCatch(
    suppressWarnings(read_tsv(x)),
    error = function(e) NULL
  )
}

get_first_existing_col <- function(df, candidates) {
  hit <- intersect(candidates, colnames(df))
  if (length(hit) == 0) return(NULL)
  hit[1]
}

pick_enrichment_term_col <- function(df) {
  candidates <- c("TERM", "Description", "Term", "term", "ID")
  hit <- intersect(candidates, colnames(df))
  if (length(hit) == 0) return(NULL)
  hit[1]
}

make_top_barplot <- function(df, label_col, value_col, n_top = 15,
                             title_text = "", xlab = "", ylab = "") {
  plot_df <- df[is.finite(df[[value_col]]) & !is.na(df[[label_col]]), , drop = FALSE]
  plot_df <- plot_df[order(plot_df[[value_col]], decreasing = TRUE), , drop = FALSE]
  plot_df <- head(plot_df, n_top)
  if (nrow(plot_df) == 0) return(NULL)

  plot_df[[label_col]] <- factor(plot_df[[label_col]], levels = rev(plot_df[[label_col]]))

  ggplot(plot_df, aes_string(x = value_col, y = label_col)) +
    geom_col() +
    labs(title = title_text, x = xlab, y = ylab) +
    theme_bw(base_size = 12)
}

shorten_labels <- function(x, max_len = 65) {
  x <- as.character(x)
  ifelse(nchar(x) > max_len, paste0(substr(x, 1, max_len - 3), "..."), x)
}

make_enrichment_bubble <- function(df, title_text = "", n_top = 15) {
  term_col <- pick_enrichment_term_col(df)
  if (is.null(term_col) || !("P.DE" %in% colnames(df))) return(NULL)

  plot_df <- df[, intersect(c(term_col, "P.DE", "FDR", "DE", "N", "analysis_mode"), colnames(df)), drop = FALSE]
  plot_df$P.DE <- suppressWarnings(as.numeric(plot_df$P.DE))
  if ("FDR" %in% colnames(plot_df)) plot_df$FDR <- suppressWarnings(as.numeric(plot_df$FDR)) else plot_df$FDR <- NA_real_
  if ("DE" %in% colnames(plot_df)) plot_df$DE <- suppressWarnings(as.numeric(plot_df$DE)) else plot_df$DE <- 1

  plot_df <- plot_df[
    !is.na(plot_df[[term_col]]) &
      is.finite(plot_df$P.DE) & plot_df$P.DE > 0 &
      is.finite(plot_df$DE) & plot_df$DE > 0,
    , drop = FALSE
  ]
  if (nrow(plot_df) == 0) return(NULL)

  plot_df <- plot_df[order(plot_df$P.DE, -plot_df$DE), , drop = FALSE]
  plot_df <- head(plot_df, n_top)
  plot_df$neglog10_p <- -log10(pmax(plot_df$P.DE, 1e-300))
  plot_df$term_label <- shorten_labels(plot_df[[term_col]], max_len = 65)
  plot_df$term_label <- make.unique(plot_df$term_label)
  plot_df$term_label <- factor(plot_df$term_label, levels = rev(plot_df$term_label))

  ggplot(plot_df, aes(x = neglog10_p, y = term_label)) +
    geom_point(aes(size = DE, color = FDR), alpha = 0.9) +
    labs(
      title = title_text,
      x = "-log10(P.DE)",
      y = NULL,
      size = "DE",
      color = "FDR"
    ) +
    theme_bw(base_size = 12) +
    theme(
      plot.title = element_text(hjust = 0.5),
      axis.text.y = element_text(size = 9),
      panel.grid.major.y = element_blank()
    )
}

write_tsv <- function(x, file, row.names = FALSE, col.names = TRUE) {
  write.table(x, file = file, sep = "\t", quote = FALSE,
              row.names = row.names, col.names = col.names)
}

## =========================
## 3. File paths
## =========================
files <- list(
  sample_tracking = file.path(params$main_outdir, "tables", "sample_tracking.tsv"),
  analysis_df     = file.path(params$main_outdir, "tables", "analysis_df_used.tsv"),
  m_mat2_rds      = file.path(params$main_outdir, "rds", "m_mat2_used.rds"),
  fraction_long   = file.path(params$main_outdir, "tables", "fraction_long_for_plot.tsv"),
  cov_num         = file.path(params$main_outdir, "tables", "covariate_long_numeric_for_plot.tsv"),
  cov_bin         = file.path(params$main_outdir, "tables", "covariate_long_binary_for_plot.tsv"),
  cov_cat         = file.path(params$main_outdir, "tables", "covariate_long_categorical_for_plot.tsv"),
  cov_tests       = file.path(params$main_outdir, "tables", "group_vs_covariate_tests.tsv"),
  cat_tests       = file.path(params$main_outdir, "tables", "group_vs_categorical_tests.tsv"),
  sex_counts      = file.path(params$main_outdir, "tables", "group_by_sex_counts.tsv"),
  prosthetic_counts = file.path(params$main_outdir, "tables", "group_by_prosthetic_counts.tsv"),
  age_cat_counts = file.path(params$main_outdir, "tables", "group_by_age_cat_70_80_counts.tsv"),
  wbc_cat_counts = file.path(params$main_outdir, "tables", "group_by_wbc_cat_10_counts.tsv"),
  staphylococcus_counts = file.path(params$main_outdir, "tables", "group_by_staphylococcus_related_counts.tsv"),
  pathogen_merged_counts = file.path(params$main_outdir, "tables", "group_by_pathogen_merged_group_counts.tsv"),
  bacteria_aggressive_counts = file.path(params$main_outdir, "tables", "group_by_bacteria_aggressive_group_counts.tsv"),
  bacteria_any_counts = file.path(params$main_outdir, "tables", "group_by_bacteria_any_group_counts.tsv"),
  pathogen_flags = file.path(params$main_outdir, "tables", "pathogen_flags_by_sample.tsv"),
  original_pathogen_counts = file.path(params$main_outdir, "tables", "group_by_original_pathogen_positive_counts.tsv"),
  pathogen_category_summary = file.path(params$main_outdir, "tables", "pathogen_category_summary.tsv"),
  fraction_corr   = file.path(params$main_outdir, "tables", "fraction_correlation_matrix.tsv"),
  categorical_imbalance = file.path(params$main_outdir, "tables", "covariate_imbalance_summary_categorical.tsv"),
  numeric_imbalance = file.path(params$main_outdir, "tables", "covariate_imbalance_summary_numeric.tsv"),
  covariate_corr = file.path(params$main_outdir, "tables", "covariate_spearman_correlation_matrix.tsv"),
  wbc_fraction_summary = file.path(params$main_outdir, "tables", "wbc_category_vs_fraction_summary.tsv"),
  collinearity_summary = file.path(params$main_outdir, "tables", "model_collinearity_summary.tsv"),
  main_registry   = file.path(params$main_outdir, "tables", "main_model_registry.tsv"),
  candidate_registry = file.path(params$main_outdir, "tables", "candidate_main_model_registry.tsv"),
  main_dmp        = file.path(params$main_outdir, "DMP_main.tsv"),
  main_summary    = file.path(params$main_outdir, "DMP_main_summary.tsv"),
  main_m_top      = file.path(params$main_outdir, "m_mat2_top100_main.rds"),
  candidate_full  = file.path(params$main_outdir, "candidate_models", "comparison", "DMP_candidate_main_comparison_full.tsv"),
  candidate_pair  = file.path(params$main_outdir, "candidate_models", "comparison", "DMP_candidate_main_pairwise_summary.tsv"),
  candidate_summary_long = file.path(params$main_outdir, "candidate_models", "comparison", "DMP_candidate_main_summary_long.tsv"),
  candidate_summary_wide = file.path(params$main_outdir, "candidate_models", "comparison", "DMP_candidate_main_summary_wide.tsv"),
  gometh_kegg_req = file.path(params$main_outdir, "downstream", "enrichment", "gometh_KEGG_main_top_hits.tsv")
)

optional_files <- list(
  downstream_status = file.path(params$main_outdir, "downstream", "downstream_status.tsv"),
  main_annot        = file.path(params$main_outdir, "downstream", "annotation", "DMP_main_annotated.tsv"),
  top_hits_annot    = file.path(params$main_outdir, "downstream", "annotation", "DMP_main_top_hits_annotated.tsv"),
  top100_annot      = file.path(params$main_outdir, "downstream", "annotation", "DMP_main_top100_annotated.tsv"),
  gene_top_hits     = file.path(params$main_outdir, "downstream", "gene_summary", "gene_summary_top_hits.tsv"),
  gene_top100       = file.path(params$main_outdir, "downstream", "gene_summary", "gene_summary_top100.tsv"),
  candidate_regions = file.path(params$main_outdir, "downstream", "region_candidates", "candidate_regions_from_top_dmp.tsv"),
  dmr_table         = file.path(params$main_outdir, "downstream", "dmr", "DMR_main.tsv"),
  gometh_go         = file.path(params$main_outdir, "downstream", "enrichment", "gometh_GO_main_top_hits.tsv")
)

for (nm in names(files)) stop_if_missing(files[[nm]])

## =========================
## 4. Read common data
## =========================
sample_tracking <- read_tsv(files$sample_tracking)
analysis_df     <- read_tsv(files$analysis_df)
m_mat2          <- readRDS(files$m_mat2_rds)
fraction_long   <- read_tsv(files$fraction_long)
cov_num         <- read_tsv(files$cov_num)
cov_bin         <- read_tsv(files$cov_bin)
cov_cat         <- read_tsv(files$cov_cat)
cov_tests       <- read_tsv(files$cov_tests)
cat_tests       <- read_tsv(files$cat_tests)
sex_counts      <- read_tsv(files$sex_counts)
prosthetic_counts <- read_tsv(files$prosthetic_counts)
age_cat_counts <- read_tsv(files$age_cat_counts)
wbc_cat_counts <- read_tsv(files$wbc_cat_counts)
staphylococcus_counts <- read_tsv(files$staphylococcus_counts)
pathogen_merged_counts <- read_tsv(files$pathogen_merged_counts)
bacteria_aggressive_counts <- read_tsv(files$bacteria_aggressive_counts)
bacteria_any_counts <- read_tsv(files$bacteria_any_counts)
pathogen_flags <- read_tsv(files$pathogen_flags)
original_pathogen_counts <- read_tsv(files$original_pathogen_counts)
pathogen_category_summary <- read_tsv(files$pathogen_category_summary)
fraction_corr   <- as.matrix(read.table(files$fraction_corr, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE))
categorical_imbalance <- read_tsv(files$categorical_imbalance)
numeric_imbalance <- read_tsv(files$numeric_imbalance)
covariate_corr <- as.matrix(read.table(files$covariate_corr, sep = "\t", header = TRUE, row.names = 1, check.names = FALSE))
wbc_fraction_summary <- read_tsv(files$wbc_fraction_summary)
collinearity_summary <- read_tsv(files$collinearity_summary)
main_registry   <- read_tsv(files$main_registry)
candidate_registry <- read_tsv(files$candidate_registry)
main_dmp        <- read_tsv(files$main_dmp)
main_summary    <- read_tsv(files$main_summary)
main_m_top      <- readRDS(files$main_m_top)
candidate_full  <- read_tsv(files$candidate_full)
candidate_pair  <- read_tsv(files$candidate_pair)
candidate_summary_long <- read_tsv(files$candidate_summary_long)
candidate_summary_wide <- read_tsv(files$candidate_summary_wide)

downstream_status <- read_optional_tsv(optional_files$downstream_status)
main_annot        <- read_optional_tsv(optional_files$main_annot)
top_hits_annot    <- read_optional_tsv(optional_files$top_hits_annot)
top100_annot      <- read_optional_tsv(optional_files$top100_annot)
gene_top_hits     <- read_optional_tsv(optional_files$gene_top_hits)
gene_top100       <- read_optional_tsv(optional_files$gene_top100)
candidate_regions <- read_optional_tsv(optional_files$candidate_regions)
dmr_table         <- read_optional_tsv(optional_files$dmr_table)
gometh_go         <- read_optional_tsv(optional_files$gometh_go)
gometh_kegg       <- read_tsv(files$gometh_kegg_req)

analysis_df$group <- factor(analysis_df$group, levels = c("other", "endo"))
fraction_long$group <- factor(fraction_long$group, levels = c("other", "endo"))
cov_num$group <- factor(cov_num$group, levels = c("other", "endo"))
cov_bin$group <- factor(cov_bin$group, levels = c("other", "endo"))

theme_set(theme_bw(base_size = 12))

## =========================
## 5. Overview plots
## =========================
flow_df <- data.frame(
  step = factor(c("Phenotype rows", "Present in all 3 inputs", "Complete-case in candidate models"),
                levels = c("Phenotype rows", "Present in all 3 inputs", "Complete-case in candidate models")),
  n = {
    complete_case_col <- if ("complete_case_for_candidate_main_models" %in% colnames(sample_tracking)) {
      "complete_case_for_candidate_main_models"
    } else {
      "complete_case_for_main_and_sensitivity"
    }
    c(
      nrow(sample_tracking),
      sum(sample_tracking$in_m_mat & sample_tracking$in_fractions),
      sum(sample_tracking[[complete_case_col]])
    )
  }
)

p_flow <- ggplot(flow_df, aes(x = step, y = n)) +
  geom_col(width = 0.7) +
  geom_text(aes(label = n), vjust = -0.4) +
  labs(title = "Sample inclusion summary", x = NULL, y = "Number of samples") +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_plot(p_flow, "01_sample_inclusion_summary", main_fig_subdirs$overview)

main_summary$metric <- factor(
  main_summary$metric,
  levels = c("n_samples", "n_cpg", "n_fdr_lt_0.05", "n_p_lt_1e_5")
)
p_main_summary <- ggplot(main_summary, aes(x = model, y = value, fill = model)) +
  geom_col() +
  facet_wrap(~ metric, scales = "free_y") +
  labs(title = "Main-model DMP summary", x = NULL, y = "Value") +
  theme(axis.text.x = element_text(angle = 20, hjust = 1), legend.position = "none")
save_plot(p_main_summary, "02_main_model_summary", main_fig_subdirs$overview, width = 10, height = 6)


candidate_summary_long$value <- suppressWarnings(as.numeric(candidate_summary_long$value))
candidate_summary_long$metric <- factor(
  candidate_summary_long$metric,
  levels = c("n_samples", "n_cpg", "n_fdr_lt_0.05", "n_p_lt_1e_5")
)
p_candidate_overview <- ggplot(candidate_summary_long, aes(x = model, y = value, fill = model)) +
  geom_col() +
  facet_wrap(~ metric, scales = "free_y") +
  labs(title = "Candidate main-model DMP summary", x = NULL, y = "Value") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "none")
save_plot(p_candidate_overview, "03_candidate_main_model_summary", main_fig_subdirs$overview, width = 13, height = 7)

## =========================
## 6. Covariate plots
## =========================
label_map <- setNames(cov_tests$p_value, cov_tests$variable)
cov_num$label <- paste0("p = ", signif(label_map[cov_num$variable], 3))
label_df_num <- aggregate(value ~ variable + label, data = cov_num, FUN = max)
label_df_num$value <- label_df_num$value * 1.08

p_cov_num <- ggplot(cov_num, aes(x = group, y = value, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.4) +
  geom_boxplot(width = 0.18, outlier.size = 0.6) +
  facet_wrap(~ variable, scales = "free_y") +
  geom_text(data = label_df_num, aes(x = 1.5, y = value, label = label), inherit.aes = FALSE, size = 3) +
  labs(title = "Numeric covariates by group", x = NULL, y = "Value") +
  theme(legend.position = "none")
save_plot(p_cov_num, "03_numeric_covariates_by_group", main_fig_subdirs$covariates, width = 9, height = 5)

fraction_tests <- cov_tests[cov_tests$variable %in% unique(fraction_long$cell_type), , drop = FALSE]
fraction_label_map <- setNames(fraction_tests$p_value, fraction_tests$variable)
fraction_long$label <- paste0("p = ", signif(fraction_label_map[fraction_long$cell_type], 3))
label_df_frac <- aggregate(fraction ~ cell_type + label, data = fraction_long, FUN = max)
label_df_frac$fraction <- label_df_frac$fraction * 1.08

p_fraction <- ggplot(fraction_long, aes(x = group, y = fraction, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.4) +
  geom_boxplot(width = 0.18, outlier.size = 0.6) +
  facet_wrap(~ cell_type, scales = "free_y") +
  geom_text(data = label_df_frac, aes(x = 1.5, y = fraction, label = label), inherit.aes = FALSE, size = 3) +
  labs(title = "PBMC fractions by group", x = NULL, y = "Estimated fraction") +
  theme(legend.position = "none")
save_plot(p_fraction, "04_fractions_by_group", main_fig_subdirs$covariates, width = 10, height = 6)

pheatmap(
  fraction_corr,
  cluster_rows = FALSE,
  cluster_cols = FALSE,
  display_numbers = TRUE,
  number_format = "%.2f",
  filename = file.path(main_fig_subdirs$covariates, "05_fraction_correlation_heatmap.pdf"),
  width = 5,
  height = 4
)

pheatmap(
  covariate_corr,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  display_numbers = TRUE,
  number_format = "%.2f",
  filename = file.path(main_fig_subdirs$covariates, "06_covariate_spearman_correlation_heatmap.pdf"),
  width = 6.5,
  height = 5.5
)

categorical_imbalance$variable <- factor(
  categorical_imbalance$variable,
  levels = categorical_imbalance$variable[order(categorical_imbalance$max_single_group_fraction_within_level, decreasing = TRUE)]
)
categorical_imbalance$imbalance_concern <- factor(
  categorical_imbalance$imbalance_concern,
  levels = c("low", "moderate", "high")
)
p_cat_imbalance <- ggplot(
  categorical_imbalance,
  aes(x = variable, y = max_single_group_fraction_within_level, fill = imbalance_concern)
) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = c(0.8, 0.9), linetype = c(3, 2), color = "grey40") +
  scale_y_continuous(labels = scales::percent_format(), limits = c(0, 1)) +
  labs(
    title = "Categorical covariate imbalance against group",
    x = NULL,
    y = "Max group fraction within any feature level",
    fill = "Concern"
  ) +
  theme(axis.text.x = element_text(angle = 25, hjust = 1))
save_plot(p_cat_imbalance, "07_categorical_covariate_imbalance_summary", main_fig_subdirs$covariates, width = 10, height = 5)

wbc_fraction_summary$variable <- factor(wbc_fraction_summary$variable, levels = wbc_fraction_summary$variable)
wbc_fraction_long <- reshape(
  wbc_fraction_summary,
  varying = c("median_wbc_lt10", "median_wbc_ge10"),
  v.names = "median_fraction",
  timevar = "wbc_cat_10",
  times = c("<10", ">=10"),
  direction = "long"
)
rownames(wbc_fraction_long) <- NULL
p_wbc_fraction <- ggplot(wbc_fraction_long, aes(x = variable, y = median_fraction, fill = wbc_cat_10)) +
  geom_col(position = position_dodge(width = 0.7), width = 0.65) +
  labs(
    title = "PBMC fractions by WBC category",
    x = NULL,
    y = "Median estimated fraction",
    fill = "WBC category"
  ) +
  theme(axis.text.x = element_text(angle = 20, hjust = 1))
save_plot(p_wbc_fraction, "08_wbc_category_vs_fraction_summary", main_fig_subdirs$covariates, width = 8.5, height = 5)

collinearity_summary$model <- factor(collinearity_summary$model, levels = collinearity_summary$model)
p_vif <- ggplot(collinearity_summary, aes(x = model, y = max_vif)) +
  geom_col(width = 0.7) +
  geom_hline(yintercept = c(5, 10), linetype = c(3, 2), color = "grey40") +
  labs(title = "Clean main-model collinearity summary", x = NULL, y = "Max VIF") +
  theme(axis.text.x = element_text(angle = 30, hjust = 1))
save_plot(p_vif, "09_clean_main_model_max_vif", main_fig_subdirs$covariates, width = 10, height = 5)

composition_specs <- list(
  list(df = sex_counts, feature = "sex", file = "10_sex_composition_by_group", title = "Sex composition by group"),
  list(df = prosthetic_counts, feature = "prosthetic_valve", file = "11_prosthetic_composition_by_group", title = "Prosthetic valve composition by group"),
  list(df = age_cat_counts, feature = "age_cat_70_80", file = "12_age_cat_70_80_composition_by_group", title = "Age category composition by group"),
  list(df = wbc_cat_counts, feature = "wbc_cat_10", file = "13_wbc_cat_10_composition_by_group", title = "WBC category composition by group"),
  list(df = staphylococcus_counts, feature = "staphylococcus_related", file = "14_staphylococcus_related_composition_by_group", title = "Staphylococcus-related infection composition by group"),
  list(df = pathogen_merged_counts, feature = "pathogen_merged_group", file = "15_pathogen_merged_group_composition_by_group", title = "Merged pathogen group composition by group"),
  list(df = bacteria_aggressive_counts, feature = "bacteria_aggressive_group", file = "16_bacteria_aggressive_group_composition_by_group", title = "Aggressive bacteria composition by group"),
  list(df = bacteria_any_counts, feature = "bacteria_any_group", file = "17_bacteria_any_group_composition_by_group", title = "Any bacteria composition by group")
)

for (spec in composition_specs) {
  p_comp <- make_composition_plot(spec$df, spec$feature, spec$title)
  save_plot(p_comp, spec$file, main_fig_subdirs$covariates, width = 8.5, height = 5.2)

  p_count <- make_count_plot(spec$df, spec$feature, paste0(spec$title, " (counts)"))
  save_plot(p_count, paste0(spec$file, "_counts"), main_fig_subdirs$covariates, width = 8.5, height = 5.2)
}

derived_feature_specs <- composition_specs[3:8]
p_derived_counts <- make_combined_count_plot(derived_feature_specs, "Derived phenotype counts by group")
save_plot(p_derived_counts, "18_derived_phenotype_counts_by_group", main_fig_subdirs$covariates, width = 13, height = 8)

p_derived_prop <- make_combined_proportion_plot(derived_feature_specs, "Derived phenotype proportions by group")
save_plot(p_derived_prop, "19_derived_phenotype_proportions_by_group", main_fig_subdirs$covariates, width = 13, height = 8)

p_original_pathogen <- make_original_pathogen_count_plot(original_pathogen_counts)
save_plot(p_original_pathogen, "20_original_pathogen_positive_counts_by_group", main_fig_subdirs$covariates, width = 9.5, height = 5.5)

p_pathogen_heatmap <- make_pathogen_flag_heatmap(pathogen_flags)
save_plot(p_pathogen_heatmap, "21_pathogen_flags_by_sample_heatmap", main_fig_subdirs$covariates, width = 12, height = 5.5)

plot_manifest_covariates <- data.frame(
  file = c(
    file.path("02_covariates", "06_covariate_spearman_correlation_heatmap.pdf"),
    file.path("02_covariates", "07_categorical_covariate_imbalance_summary.pdf"),
    file.path("02_covariates", "08_wbc_category_vs_fraction_summary.pdf"),
    file.path("02_covariates", "09_clean_main_model_max_vif.pdf"),
    file.path("02_covariates", "12_age_cat_70_80_composition_by_group.pdf"),
    file.path("02_covariates", "13_wbc_cat_10_composition_by_group.pdf"),
    file.path("02_covariates", "14_staphylococcus_related_composition_by_group.pdf"),
    file.path("02_covariates", "15_pathogen_merged_group_composition_by_group.pdf"),
    file.path("02_covariates", "16_bacteria_aggressive_group_composition_by_group.pdf"),
    file.path("02_covariates", "17_bacteria_any_group_composition_by_group.pdf"),
    file.path("02_covariates", "18_derived_phenotype_counts_by_group.pdf"),
    file.path("02_covariates", "19_derived_phenotype_proportions_by_group.pdf"),
    file.path("02_covariates", "20_original_pathogen_positive_counts_by_group.pdf"),
    file.path("02_covariates", "21_pathogen_flags_by_sample_heatmap.pdf")
  ),
  use_for = c(
    "numeric covariate Spearman correlation heatmap",
    "categorical covariate imbalance summary",
    "WBC category versus PBMC fraction summary",
    "clean main model VIF summary",
    "age-category proportion by group",
    "WBC-category proportion by group",
    "staphylococcus-related proportion by group",
    "merged pathogen-group proportion by group",
    "aggressive bacteria proportion by group",
    "any bacteria proportion by group",
    "all derived phenotype sample counts by group",
    "all derived phenotype sample proportions by group",
    "original four pathogen positive counts by group",
    "sample-level pathogen flags and merged category check"
  ),
  stringsAsFactors = FALSE
)
write_tsv(plot_manifest_covariates, file.path(params$main_figdir, "plot_manifest_covariates.tsv"))

## =========================
## 7. Main-model plots
## =========================
main_dmp$neglog10P <- -log10(main_dmp$P.Value)
main_dmp$category <- "NS"
main_dmp$category[main_dmp$P.Value < 1e-5] <- "P < 1e-5"
main_dmp$category[main_dmp$adj.P.Val < 0.05] <- "FDR < 0.05"
main_dmp$category <- factor(main_dmp$category, levels = c("NS", "P < 1e-5", "FDR < 0.05"))

top_label_n <- min(10, nrow(main_dmp))
main_dmp$label <- ""
main_dmp$label[seq_len(top_label_n)] <- main_dmp$cpg_id[seq_len(top_label_n)]

p_volcano <- ggplot(main_dmp, aes(x = logFC, y = neglog10P, color = category)) +
  geom_point(alpha = 0.7, size = 1.1) +
  geom_vline(xintercept = 0, linetype = 2) +
  geom_hline(yintercept = -log10(1e-5), linetype = 3) +
  geom_text(data = main_dmp[seq_len(top_label_n), ], aes(label = label),
            size = 3, vjust = -0.5, check_overlap = TRUE) +
  labs(title = "Main model: volcano plot", x = "logFC (endo vs other)", y = "-log10(P)")
save_plot_raster_pdf(p_volcano, "01_main_volcano", main_fig_subdirs$main_model)

p_hist <- ggplot(main_dmp, aes(x = P.Value)) +
  geom_histogram(bins = 50, boundary = 0) +
  labs(title = "Main model: p-value histogram", x = "P-value", y = "Count")
save_plot(p_hist, "02_main_pvalue_histogram", main_fig_subdirs$main_model)

qq_df <- make_qq_df(main_dmp$P.Value)
max_axis <- max(c(qq_df$expected, qq_df$observed), na.rm = TRUE)
p_qq <- ggplot(qq_df, aes(x = expected, y = observed)) +
  geom_point(size = 1, alpha = 0.7) +
  geom_abline(slope = 1, intercept = 0, linetype = 2) +
  coord_equal(xlim = c(0, max_axis), ylim = c(0, max_axis)) +
  labs(title = "Main model: QQ plot", x = "Expected -log10(P)", y = "Observed -log10(P)")
save_plot_raster_pdf(p_qq, "03_main_QQplot", main_fig_subdirs$main_model)

heatmap_n <- min(params$top_heatmap_n, nrow(main_m_top))
mat_heat <- main_m_top[seq_len(heatmap_n), , drop = FALSE]
annotation_col <- data.frame(group = analysis_df$group)
rownames(annotation_col) <- analysis_df$sample_id

pheatmap(
  mat_heat,
  scale = "row",
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  show_rownames = FALSE,
  annotation_col = annotation_col,
  filename = file.path(main_fig_subdirs$main_model, "04_main_top50_heatmap.pdf"),
  width = 11,
  height = 10,
  cellwidth = 7,
  fontsize = 8,
  fontsize_col = 7
)

box_n <- min(params$top_boxplot_n, nrow(main_dmp))
box_cpgs <- main_dmp$cpg_id[seq_len(box_n)]
mat_box <- m_mat2[box_cpgs, , drop = FALSE]
long_box <- make_long_from_matrix(mat_box, sample_order = analysis_df$sample_id)
long_box <- merge(long_box, analysis_df[, c("sample_id", "group")], by = "sample_id")
long_box$cpg_id <- factor(long_box$cpg_id, levels = box_cpgs)

p_box <- ggplot(long_box, aes(x = group, y = value, fill = group)) +
  geom_violin(trim = FALSE, alpha = 0.4) +
  geom_boxplot(width = 0.18, outlier.size = 0.6) +
  facet_wrap(~ cpg_id, scales = "free_y", ncol = 3) +
  labs(title = "Main model: top CpG M-values", x = NULL, y = "M-value") +
  theme(legend.position = "none")
save_plot(p_box, "05_main_topCpG_boxplots", main_fig_subdirs$main_model, width = 9, height = 7)

## =========================
## 8. Candidate main-model summary plots
## =========================
baseline_model <- candidate_registry$model_name[
  match("baseline_candidate_main_model", candidate_registry$role)
]
if (is.na(baseline_model)) {
  baseline_model <- candidate_registry$model_name[[1]]
}
candidate_models <- candidate_registry$model_name

candidate_pair_long <- reshape(
  candidate_pair,
  varying = c("cor_logFC", "same_sign", "top100_overlap", "mean_P_b_gt_a"),
  v.names = "value",
  timevar = "metric",
  times = c("cor_logFC", "same_sign", "top100_overlap", "mean_P_b_gt_a"),
  direction = "long"
)
rownames(candidate_pair_long) <- NULL
candidate_pair_long$metric <- factor(
  candidate_pair_long$metric,
  levels = c("cor_logFC", "same_sign", "top100_overlap", "mean_P_b_gt_a")
)

p_candidate_pair_summary <- ggplot(candidate_pair_long, aes(x = comparison, y = value, fill = comparison)) +
  geom_col() +
  facet_wrap(~ metric, scales = "free_y") +
  labs(title = paste("Candidate main-model comparison against", baseline_model), x = NULL, y = "Value") +
  theme(axis.text.x = element_text(angle = 35, hjust = 1), legend.position = "none")
save_plot(p_candidate_pair_summary, "01_candidate_pairwise_summary", main_fig_subdirs$candidate_models, width = 13, height = 7)

for (model_b in setdiff(candidate_models, baseline_model)) {
  xcol <- paste0("logFC_", baseline_model)
  ycol <- paste0("logFC_", model_b)
  if (all(c(xcol, ycol) %in% colnames(candidate_full))) {
    p_cmp <- make_scatter_plot(candidate_full, baseline_model, model_b)
    save_plot_raster_pdf(p_cmp, paste0("02_logFC_", baseline_model, "_vs_", model_b), main_fig_subdirs$candidate_models)
  }
}

candidate_manifest <- data.frame(
  file = character(0),
  use_for = character(0),
  stringsAsFactors = FALSE
)

add_candidate_manifest <- function(rel_file, use_for) {
  full_path <- file.path(params$main_figdir, rel_file)
  if (file.exists(full_path)) {
    candidate_manifest <<- rbind(
      candidate_manifest,
      data.frame(file = rel_file, use_for = use_for, stringsAsFactors = FALSE)
    )
  }
}

add_candidate_manifest(file.path("05_candidate_models", "01_candidate_pairwise_summary.pdf"),
                       "candidate model pairwise comparison summary")
for (model_b in setdiff(candidate_models, baseline_model)) {
  add_candidate_manifest(file.path("05_candidate_models", paste0("02_logFC_", baseline_model, "_vs_", model_b, ".pdf")),
                         paste0("logFC comparison: ", baseline_model, " vs ", model_b))
}

for (model_name in candidate_models) {
  dmp_file <- file.path(params$main_outdir, "candidate_models", model_name, paste0("DMP_", model_name, ".tsv"))
  top_rds_file <- file.path(params$main_outdir, "candidate_models", model_name, paste0("m_mat2_top100_", model_name, ".rds"))
  if (!file.exists(dmp_file)) next

  dmp <- read_tsv(dmp_file)
  dmp$neglog10P <- -log10(dmp$P.Value)
  dmp$category <- "NS"
  dmp$category[dmp$P.Value < 1e-5] <- "P < 1e-5"
  dmp$category[dmp$adj.P.Val < 0.05] <- "FDR < 0.05"
  dmp$category <- factor(dmp$category, levels = c("NS", "P < 1e-5", "FDR < 0.05"))
  top_label_n2 <- min(10, nrow(dmp))
  dmp$label <- ""
  dmp$label[seq_len(top_label_n2)] <- dmp$cpg_id[seq_len(top_label_n2)]

  p_v <- ggplot(dmp, aes(x = logFC, y = neglog10P, color = category)) +
    geom_point(alpha = 0.7, size = 1.1) +
    geom_vline(xintercept = 0, linetype = 2) +
    geom_hline(yintercept = -log10(1e-5), linetype = 3) +
    geom_text(data = dmp[seq_len(top_label_n2), ], aes(label = label),
              size = 3, vjust = -0.5, check_overlap = TRUE) +
    labs(title = paste0(model_name, ": volcano plot"), x = "logFC (endo vs other)", y = "-log10(P)")
  save_plot_raster_pdf(p_v, paste0("03_volcano_", model_name), main_fig_subdirs$candidate_models)
  add_candidate_manifest(file.path("05_candidate_models", paste0("03_volcano_", model_name, ".pdf")),
                         paste0("volcano plot for ", model_name))

  p_h <- ggplot(dmp, aes(x = P.Value)) +
    geom_histogram(bins = 50, boundary = 0) +
    labs(title = paste0(model_name, ": p-value histogram"), x = "P-value", y = "Count")
  save_plot(p_h, paste0("04_pvalue_histogram_", model_name), main_fig_subdirs$candidate_models)
  add_candidate_manifest(file.path("05_candidate_models", paste0("04_pvalue_histogram_", model_name, ".pdf")),
                         paste0("p-value histogram for ", model_name))

  qq_df2 <- make_qq_df(dmp$P.Value)
  max_axis2 <- max(c(qq_df2$expected, qq_df2$observed), na.rm = TRUE)
  p_q <- ggplot(qq_df2, aes(x = expected, y = observed)) +
    geom_point(size = 1, alpha = 0.7) +
    geom_abline(slope = 1, intercept = 0, linetype = 2) +
    coord_equal(xlim = c(0, max_axis2), ylim = c(0, max_axis2)) +
    labs(title = paste0(model_name, ": QQ plot"), x = "Expected -log10(P)", y = "Observed -log10(P)")
  save_plot_raster_pdf(p_q, paste0("05_QQplot_", model_name), main_fig_subdirs$candidate_models)
  add_candidate_manifest(file.path("05_candidate_models", paste0("05_QQplot_", model_name, ".pdf")),
                         paste0("QQ plot for ", model_name))

  if (file.exists(top_rds_file)) {
    top_mat <- readRDS(top_rds_file)
    heatmap_n2 <- min(params$top_heatmap_n, nrow(top_mat))
    if (heatmap_n2 > 1) {
      pheatmap(
        top_mat[seq_len(heatmap_n2), , drop = FALSE],
        scale = "row",
        cluster_rows = TRUE,
        cluster_cols = TRUE,
        show_rownames = FALSE,
        annotation_col = annotation_col,
        filename = file.path(main_fig_subdirs$candidate_models, paste0("06_top50_heatmap_", model_name, ".pdf")),
        width = 11,
        height = 10,
        cellwidth = 7,
        fontsize = 8,
        fontsize_col = 7
      )
      add_candidate_manifest(file.path("05_candidate_models", paste0("06_top50_heatmap_", model_name, ".pdf")),
                             paste0("top50 heatmap for ", model_name))
    }
  }
}

if (nrow(candidate_manifest) > 0) {
  write_tsv(candidate_manifest, file.path(params$main_figdir, "plot_manifest_candidate_models.tsv"))
}

## =========================
## 9. Downstream interpretation plots
## =========================
if (!is.null(top_hits_annot) && nrow(top_hits_annot) > 0) {
  island_col <- get_first_existing_col(top_hits_annot, c("Relation_to_Island", "relation_to_island"))
  chr_col <- get_first_existing_col(top_hits_annot, c("chr", "CHR"))

  if (!is.null(island_col)) {
    island_df <- as.data.frame(table(top_hits_annot[[island_col]]), stringsAsFactors = FALSE)
    colnames(island_df) <- c("category", "n_cpg")
    island_df <- island_df[!is.na(island_df$category) & island_df$category != "", , drop = FALSE]
    if (nrow(island_df) > 0) {
      island_df$category <- factor(island_df$category, levels = island_df$category[order(island_df$n_cpg, decreasing = TRUE)])
      p_island <- ggplot(island_df, aes(x = category, y = n_cpg)) +
        geom_col() +
        labs(title = "Top-hit CpGs by island annotation", x = NULL, y = "Number of CpGs") +
        theme(axis.text.x = element_text(angle = 35, hjust = 1))
      save_plot(p_island, "01_top_hits_island_annotation", main_fig_subdirs$downstream, width = 9, height = 5)
    }
  }

  if (!is.null(chr_col)) {
    chr_df <- as.data.frame(table(top_hits_annot[[chr_col]]), stringsAsFactors = FALSE)
    colnames(chr_df) <- c("chr", "n_cpg")
    chr_df <- chr_df[!is.na(chr_df$chr) & chr_df$chr != "", , drop = FALSE]
    if (nrow(chr_df) > 0) {
      chr_df$chr <- factor(chr_df$chr, levels = chr_df$chr[order(chr_df$n_cpg, decreasing = TRUE)])
      p_chr <- ggplot(chr_df, aes(x = chr, y = n_cpg)) +
        geom_col() +
        labs(title = "Top-hit CpGs by chromosome", x = NULL, y = "Number of CpGs") +
        theme(axis.text.x = element_text(angle = 35, hjust = 1))
      save_plot(p_chr, "02_top_hits_chromosome_distribution", main_fig_subdirs$downstream, width = 9, height = 5)
    }
  }
}

if (!is.null(gene_top_hits) && nrow(gene_top_hits) > 0 && all(c("gene", "n_cpg") %in% colnames(gene_top_hits))) {
  p_gene <- make_top_barplot(
    df = gene_top_hits,
    label_col = "gene",
    value_col = "n_cpg",
    n_top = 15,
    title_text = "Top genes among suggestive CpGs",
    xlab = "Number of CpGs",
    ylab = NULL
  )
  if (!is.null(p_gene)) {
    save_plot(p_gene, "03_top_genes_from_top_hits", main_fig_subdirs$downstream, width = 9, height = 6)
  }
}

if (!is.null(gometh_go) && nrow(gometh_go) > 0) {
  go_title <- if ("analysis_mode" %in% colnames(gometh_go) && length(unique(gometh_go$analysis_mode)) == 1L) {
    if (unique(gometh_go$analysis_mode) == "primary_p_lt_cutoff") "Top GO terms" else paste0("Top GO terms (", unique(gometh_go$analysis_mode), ")")
  } else {
    "Top GO terms"
  }
  p_go <- make_enrichment_bubble(gometh_go, title_text = go_title, n_top = 15)
  if (!is.null(p_go)) {
    save_plot(p_go, "04_gometh_GO_top_terms", main_fig_subdirs$downstream, width = 10.5, height = 7)
  }
}

if (nrow(gometh_kegg) == 0) {
  stop("Required KEGG enrichment table is empty; cannot plot KEGG results.", call. = FALSE)
}
kegg_title <- if ("analysis_mode" %in% colnames(gometh_kegg) && length(unique(gometh_kegg$analysis_mode)) == 1L) {
  if (unique(gometh_kegg$analysis_mode) == "primary_p_lt_cutoff") "Top KEGG terms" else paste0("Top KEGG terms (", unique(gometh_kegg$analysis_mode), ")")
} else {
  "Top KEGG terms"
}
p_kegg <- make_enrichment_bubble(gometh_kegg, title_text = kegg_title, n_top = 15)
if (is.null(p_kegg)) {
  stop("Failed to build KEGG bubble plot object.", call. = FALSE)
}
save_plot(p_kegg, "05_gometh_KEGG_top_terms", main_fig_subdirs$downstream, width = 10.5, height = 6.5)

if (!is.null(candidate_regions) && nrow(candidate_regions) > 0) {
  region_plot_df <- candidate_regions
  region_plot_df$region_label <- paste0(region_plot_df$chr, ":", region_plot_df$start, "-", region_plot_df$end)
  region_plot_df$plot_score <- -log10(pmax(region_plot_df$min_p, 1e-300))
  p_regions <- make_top_barplot(
    df = region_plot_df,
    label_col = "region_label",
    value_col = "plot_score",
    n_top = 15,
    title_text = "Candidate multi-CpG regions",
    xlab = "-log10(min P)",
    ylab = NULL
  )
  if (!is.null(p_regions)) {
    save_plot(p_regions, "06_candidate_regions", main_fig_subdirs$downstream, width = 10, height = 6.5)
  }
}

if (!is.null(dmr_table) && nrow(dmr_table) > 0) {
  dmr_plot_df <- dmr_table

  score_col <- get_first_existing_col(dmr_plot_df, c("minfdr", "HMFDR", "Fisher", "Stouffer"))
  if (!is.null(score_col)) {
    if (score_col %in% c("minfdr", "HMFDR")) {
      dmr_plot_df$plot_score <- -log10(pmax(dmr_plot_df[[score_col]], 1e-300))
      score_label <- paste0("-log10(", score_col, ")")
    } else {
      dmr_plot_df$plot_score <- dmr_plot_df[[score_col]]
      score_label <- score_col
    }
    dmr_plot_df$region_label <- paste0(dmr_plot_df$seqnames, ":", dmr_plot_df$start, "-", dmr_plot_df$end)
    p_dmr <- make_top_barplot(
      df = dmr_plot_df,
      label_col = "region_label",
      value_col = "plot_score",
      n_top = 15,
      title_text = "Top formal DMRs (DMRcate)",
      xlab = score_label,
      ylab = NULL
    )
    if (!is.null(p_dmr)) {
      save_plot(p_dmr, "07_dmrcate_top_dmrs", main_fig_subdirs$downstream, width = 10, height = 7)
    }
  }

  if (all(c("seqnames", "start", "end") %in% colnames(dmr_plot_df))) {
    dmr_plot_df$width_bp <- dmr_plot_df$end - dmr_plot_df$start + 1
    dmr_plot_df$region_label2 <- paste0(dmr_plot_df$seqnames, ":", dmr_plot_df$start, "-", dmr_plot_df$end)
    p_dmr_width <- make_top_barplot(
      df = dmr_plot_df,
      label_col = "region_label2",
      value_col = "width_bp",
      n_top = 15,
      title_text = "Formal DMR widths",
      xlab = "Width (bp)",
      ylab = NULL
    )
    if (!is.null(p_dmr_width)) {
      save_plot(p_dmr_width, "08_dmrcate_dmr_widths", main_fig_subdirs$downstream, width = 10, height = 7)
    }
  }
}

plot_manifest_downstream <- data.frame(
  file = character(0),
  use_for = character(0),
  stringsAsFactors = FALSE
)

candidate_manifest_rows <- list(
  c(file.path("04_downstream", "01_top_hits_island_annotation.pdf"), "top-hit island annotation"),
  c(file.path("04_downstream", "02_top_hits_chromosome_distribution.pdf"), "top-hit chromosome distribution"),
  c(file.path("04_downstream", "03_top_genes_from_top_hits.pdf"), "top-hit gene summary"),
  c(file.path("04_downstream", "04_gometh_GO_top_terms.pdf"), "GO enrichment summary"),
  c(file.path("04_downstream", "05_gometh_KEGG_top_terms.pdf"), "KEGG enrichment summary"),
  c(file.path("04_downstream", "06_candidate_regions.pdf"), "candidate region summary"),
  c(file.path("04_downstream", "07_dmrcate_top_dmrs.pdf"), "formal DMR summary"),
  c(file.path("04_downstream", "08_dmrcate_dmr_widths.pdf"), "formal DMR width summary")
)

for (row in candidate_manifest_rows) {
  full_path <- file.path(params$main_figdir, row[1])
  if (file.exists(full_path)) {
    plot_manifest_downstream <- rbind(
      plot_manifest_downstream,
      data.frame(file = row[1], use_for = row[2], stringsAsFactors = FALSE)
    )
  }
}

if (nrow(plot_manifest_downstream) > 0) {
  write_tsv(plot_manifest_downstream, file.path(params$main_figdir, "plot_manifest_downstream.tsv"))
}

## =========================
## 10. Save session info
## =========================
writeLines(
  capture.output(sessionInfo()),
  con = file.path(params$main_figdir, "sessionInfo_plotting_main.txt")
)

cat("Done. Main and candidate figures written to: ", params$main_figdir, "\n", sep = "")
