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
source(file.path(script_dir, "lib", "utils_config.R"))
source(file.path(script_dir, "lib", "utils_model_generation.R"))

## =========================================================
## PCA QC script
## Purpose:
##   run sample-level PCA QC after preprocessing and before downstream analysis
## =========================================================
## Inputs
##   1. m_mat_filtered_pid.rds
##   2. phenotype.tsv
##   3. SeqID_patient_map.tsv
## Outputs
##   1. PCA score tables
##   2. explained variance tables
##   3. metadata table used for plotting
##   4. scree plots and PC1/PC2 scatter plots for key metadata
## =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

## =========================
## 1. User settings
## =========================
params <- list(
  mval_file       = files$mval_rds,
  phenotype_file  = files$phenotype_file,
  sample_map_file = files$sample_map_file,
  analysis_config_file = file.path(project_root, "config", "analysis_config.yml"),
  outdir          = dirs$pca_qc_dir,

  pheno_sample_col = "sample_id",
  group_col        = "group",
  sex_col          = "sex",
  age_col          = "age_op",
  prosthetic_col   = "prosthetic_valve",
  wbc_col          = "wbc",

  top_var_frac     = 0.05,
  max_pcs_to_save  = 10,
  point_size       = 2.8,
  dpi              = 300,
  width            = 7,
  height           = 5.5,
  label_points     = TRUE,
  label_col        = "sample_id",
  label_size       = 3,
  label_max_overlaps = Inf
)

analysis_config <- read_analysis_config(params$analysis_config_file)
params$top_var_frac <- cfg_num(analysis_config, c("pca_qc", "top_var_frac"), params$top_var_frac)
params$max_pcs_to_save <- cfg_int(analysis_config, c("pca_qc", "max_pcs_to_save"), params$max_pcs_to_save)
params$color_by <- cfg_vec(
  analysis_config,
  c("pca_qc", "color_by"),
  c(params$group_col, params$sex_col, params$age_col, params$prosthetic_col, params$wbc_col)
)

dir.create(params$outdir, recursive = TRUE, showWarnings = FALSE)

dirs_local <- list(
  tables = file.path(params$outdir, "tables"),
  figdir = file.path(params$outdir, "figures"),
  fig_all = file.path(params$outdir, "figures", "all_probes"),
  fig_top = file.path(params$outdir, "figures", "top5pct_variable")
)
invisible(lapply(dirs_local, function(d) dir.create(d, recursive = TRUE, showWarnings = FALSE)))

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

save_plot <- function(p, filename, width = params$width, height = params$height) {
  ggsave(filename = filename, plot = p, width = width, height = height, dpi = params$dpi)
}

make_axis_label <- function(pc_name, var_df) {
  idx <- match(pc_name, var_df$PC)
  if (is.na(idx)) return(pc_name)
  sprintf("%s (%.1f%%)", pc_name, 100 * var_df$prop_var[idx])
}

read_sample_map <- function(file) {
  mp <- fread(file, header = TRUE, data.table = FALSE)

  required_cols <- c("raw_sample_id", "sample_id", "sentrix_id", "sentrix_position")
  if (!all(required_cols %in% colnames(mp))) {
    mp <- fread(file, header = FALSE, data.table = FALSE)
    if (ncol(mp) < 4) {
      stop("sample_map_file must have at least 4 columns.", call. = FALSE)
    }
    colnames(mp)[1:4] <- required_cols
  }

  miss <- setdiff(required_cols, colnames(mp))
  if (length(miss) > 0) {
    stop(sprintf("sample_map_file is missing required columns: %s", paste(miss, collapse = ", ")),
         call. = FALSE)
  }

  mp$key <- paste0(mp$sentrix_id, "_", mp$sentrix_position)
  if (anyDuplicated(mp$sample_id)) {
    dup <- unique(mp$sample_id[duplicated(mp$sample_id)])
    stop(sprintf("sample_map_file has duplicated sample_id values: %s", paste(dup, collapse = ", ")),
         call. = FALSE)
  }
  if (anyDuplicated(mp$key)) {
    dup <- unique(mp$key[duplicated(mp$key)])
    stop(sprintf("sample_map_file has duplicated Sentrix keys: %s", paste(dup, collapse = ", ")),
         call. = FALSE)
  }

  mp
}

build_tech_metadata <- function(sample_map) {
  tech <- unique(sample_map[, c("sample_id", "sentrix_id", "sentrix_position")])
  colnames(tech) <- c("sample_id", "chip", "position")
  tech
}

run_pca_from_matrix <- function(m_mat, mode_name, top_var_frac = NULL, max_pcs_to_save = 10) {
  probe_var <- apply(m_mat, 1, var, na.rm = TRUE)
  probe_var[!is.finite(probe_var)] <- 0

  if (is.null(top_var_frac)) {
    keep_probes <- probe_var > 0
  } else {
    n_keep <- max(2L, ceiling(length(probe_var) * top_var_frac))
    ord <- order(probe_var, decreasing = TRUE)
    keep_probes <- rep(FALSE, length(probe_var))
    keep_probes[ord[seq_len(n_keep)]] <- TRUE
    keep_probes <- keep_probes & (probe_var > 0)
  }

  mat_use <- m_mat[keep_probes, , drop = FALSE]
  pca <- prcomp(t(mat_use), center = TRUE, scale. = FALSE)

  prop_var <- (pca$sdev ^ 2) / sum(pca$sdev ^ 2)
  n_save <- min(max_pcs_to_save, ncol(pca$x))

  scores <- as.data.frame(pca$x[, seq_len(n_save), drop = FALSE])
  scores$sample_id <- rownames(scores)
  scores <- scores[, c("sample_id", paste0("PC", seq_len(n_save))), drop = FALSE]

  var_df <- data.frame(
    PC = paste0("PC", seq_along(prop_var)),
    prop_var = prop_var,
    cum_prop_var = cumsum(prop_var),
    mode = mode_name,
    n_probes_used = nrow(mat_use),
    stringsAsFactors = FALSE
  )

  list(
    pca = pca,
    scores = scores,
    variance = var_df,
    n_probes_used = nrow(mat_use)
  )
}

add_point_labels <- function(p, plot_df, x_pc, y_pc,
                             label_col = params$label_col,
                             label_size = params$label_size,
                             max_overlaps = params$label_max_overlaps) {
  if (!isTRUE(params$label_points)) return(p)
  if (!label_col %in% colnames(plot_df)) return(p)

  label_df <- plot_df[!is.na(plot_df[[label_col]]) & nzchar(as.character(plot_df[[label_col]])), , drop = FALSE]
  if (nrow(label_df) == 0) return(p)

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    p + ggrepel::geom_text_repel(
      data = label_df,
      aes_string(x = x_pc, y = y_pc, label = label_col),
      size = label_size,
      max.overlaps = max_overlaps,
      box.padding = 0.35,
      point.padding = 0.2,
      segment.alpha = 0.5,
      show.legend = FALSE
    )
  } else {
    p + geom_text(
      data = label_df,
      aes_string(x = x_pc, y = y_pc, label = label_col),
      size = label_size,
      vjust = -0.7,
      show.legend = FALSE
    )
  }
}

plot_scree <- function(var_df, title_text) {
  top_df <- head(var_df, 10)
  ggplot(top_df, aes(x = factor(PC, levels = PC), y = 100 * prop_var)) +
    geom_col(width = 0.7) +
    geom_text(aes(label = sprintf("%.1f%%", 100 * prop_var)), vjust = -0.35, size = 3) +
    labs(
      title = title_text,
      x = NULL,
      y = "Explained variance (%)"
    ) +
    theme_bw(base_size = 12)
}

plot_pca_discrete <- function(plot_df, x_pc, y_pc, var_df, color_var, title_text, point_size = params$point_size) {
  p <- ggplot(plot_df, aes_string(x = x_pc, y = y_pc, color = color_var)) +
    geom_point(size = point_size, alpha = 0.9) +
    labs(
      title = title_text,
      x = make_axis_label(x_pc, var_df),
      y = make_axis_label(y_pc, var_df),
      color = color_var
    ) +
    theme_bw(base_size = 12)

  add_point_labels(p, plot_df, x_pc, y_pc)
}

plot_pca_continuous <- function(plot_df, x_pc, y_pc, var_df, color_var, title_text, point_size = params$point_size) {
  p <- ggplot(plot_df, aes_string(x = x_pc, y = y_pc, color = color_var)) +
    geom_point(size = point_size, alpha = 0.9) +
    labs(
      title = title_text,
      x = make_axis_label(x_pc, var_df),
      y = make_axis_label(y_pc, var_df),
      color = color_var
    ) +
    theme_bw(base_size = 12)

  add_point_labels(p, plot_df, x_pc, y_pc)
}

maybe_make_plot <- function(plot_df, var_df, color_var, discrete = TRUE, prefix, subtitle_text, outdir_plot) {
  if (!color_var %in% colnames(plot_df)) return(invisible(NULL))
  vv <- plot_df[[color_var]]
  if (all(is.na(vv))) return(invisible(NULL))
  if (length(unique(vv[!is.na(vv)])) < 2) return(invisible(NULL))

  title_text <- paste0(subtitle_text, ": PC1 vs PC2 colored by ", color_var)

  p <- if (discrete) {
    plot_pca_discrete(plot_df, "PC1", "PC2", var_df, color_var, title_text)
  } else {
    plot_pca_continuous(plot_df, "PC1", "PC2", var_df, color_var, title_text)
  }

  save_plot(p, file.path(outdir_plot, paste0(prefix, "_PC1_PC2_by_", color_var, ".png")))
  save_plot(p, file.path(outdir_plot, paste0(prefix, "_PC1_PC2_by_", color_var, ".pdf")))
}

## =========================
## 3. Check inputs
## =========================
stop_if_missing(params$mval_file, "mval_file")
stop_if_missing(params$phenotype_file, "phenotype_file")
stop_if_missing(params$sample_map_file, "sample_map_file")

## =========================
## 4. Read data
## =========================
m_mat <- readRDS(params$mval_file)
m_mat <- as.matrix(m_mat)

pheno <- read_table_auto(params$phenotype_file)
sample_map <- read_sample_map(params$sample_map_file)
tech <- build_tech_metadata(sample_map)

if (!params$pheno_sample_col %in% colnames(pheno)) {
  stop(sprintf("phenotype_file must contain column: %s", params$pheno_sample_col), call. = FALSE)
}

sample_ids <- colnames(m_mat)
miss_in_pheno <- setdiff(sample_ids, pheno[[params$pheno_sample_col]])
if (length(miss_in_pheno) > 0) {
  stop(sprintf("These M-value samples are missing in phenotype: %s",
               paste(head(miss_in_pheno, 10), collapse = ", ")),
       call. = FALSE)
}

pheno2 <- pheno[match(sample_ids, pheno[[params$pheno_sample_col]]), , drop = FALSE]
stopifnot(identical(sample_ids, pheno2[[params$pheno_sample_col]]))

metadata <- merge(
  data.frame(sample_id = sample_ids, stringsAsFactors = FALSE),
  pheno2,
  by.x = "sample_id",
  by.y = params$pheno_sample_col,
  all.x = TRUE,
  sort = FALSE
)

metadata <- merge(
  metadata,
  tech,
  by = "sample_id",
  all.x = TRUE,
  sort = FALSE
)

metadata <- metadata[match(sample_ids, metadata$sample_id), , drop = FALSE]
stopifnot(identical(sample_ids, metadata$sample_id))

metadata <- apply_config_feature_specs(metadata, analysis_config)
metadata <- apply_config_derived_features(metadata, analysis_config)

if ("chip" %in% colnames(metadata)) metadata$chip <- as.factor(metadata$chip)
if ("position" %in% colnames(metadata)) metadata$position <- as.factor(metadata$position)

write.table(
  metadata,
  file = file.path(dirs_local$tables, "pca_metadata_used.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

## =========================
## 5. Run PCA
## =========================
res_all <- run_pca_from_matrix(
  m_mat = m_mat,
  mode_name = "all_probes",
  top_var_frac = NULL,
  max_pcs_to_save = params$max_pcs_to_save
)

res_top <- run_pca_from_matrix(
  m_mat = m_mat,
  mode_name = "top5pct_variable",
  top_var_frac = params$top_var_frac,
  max_pcs_to_save = params$max_pcs_to_save
)

write.table(
  res_all$scores,
  file = file.path(dirs_local$tables, "pca_scores_all_probes.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  res_all$variance,
  file = file.path(dirs_local$tables, "pca_variance_all_probes.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

write.table(
  res_top$scores,
  file = file.path(dirs_local$tables, "pca_scores_top5pct_variable.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)
write.table(
  res_top$variance,
  file = file.path(dirs_local$tables, "pca_variance_top5pct_variable.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

summary_df <- data.frame(
  mode = c("all_probes", "top5pct_variable"),
  n_samples = c(ncol(m_mat), ncol(m_mat)),
  n_probes_used = c(res_all$n_probes_used, res_top$n_probes_used),
  stringsAsFactors = FALSE
)
write.table(
  summary_df,
  file = file.path(dirs_local$tables, "pca_run_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

## =========================
## 6. Merge scores with metadata
## =========================
plot_df_all <- merge(res_all$scores, metadata, by = "sample_id", all.x = TRUE, sort = FALSE)
plot_df_all <- plot_df_all[match(sample_ids, plot_df_all$sample_id), , drop = FALSE]

plot_df_top <- merge(res_top$scores, metadata, by = "sample_id", all.x = TRUE, sort = FALSE)
plot_df_top <- plot_df_top[match(sample_ids, plot_df_top$sample_id), , drop = FALSE]

## =========================
## 7. Save scree plots
## =========================
p_scree_all <- plot_scree(res_all$variance, "PCA scree plot: all probes")
save_plot(p_scree_all, file.path(dirs_local$fig_all, "01_scree_all_probes.png"))
save_plot(p_scree_all, file.path(dirs_local$fig_all, "01_scree_all_probes.pdf"))

p_scree_top <- plot_scree(res_top$variance, "PCA scree plot: top 5% variable probes")
save_plot(p_scree_top, file.path(dirs_local$fig_top, "01_scree_top5pct_variable.png"))
save_plot(p_scree_top, file.path(dirs_local$fig_top, "01_scree_top5pct_variable.pdf"))

## =========================
## 8. Save PCA scatter plots
## =========================
configured_color_vars <- unique(params$color_by)
continuous_vars <- configured_color_vars[vapply(
  configured_color_vars,
  function(vv) vv %in% colnames(metadata) && is.numeric(metadata[[vv]]),
  logical(1)
)]
discrete_vars <- setdiff(configured_color_vars, continuous_vars)
discrete_vars <- unique(c(discrete_vars, "chip", "position"))

for (vv in discrete_vars) {
  maybe_make_plot(
    plot_df = plot_df_all,
    var_df = res_all$variance,
    color_var = vv,
    discrete = TRUE,
    prefix = "02_all_probes",
    subtitle_text = "All probes",
    outdir_plot = dirs_local$fig_all
  )

  maybe_make_plot(
    plot_df = plot_df_top,
    var_df = res_top$variance,
    color_var = vv,
    discrete = TRUE,
    prefix = "02_top5pct_variable",
    subtitle_text = "Top 5% variable probes",
    outdir_plot = dirs_local$fig_top
  )
}

for (vv in continuous_vars) {
  maybe_make_plot(
    plot_df = plot_df_all,
    var_df = res_all$variance,
    color_var = vv,
    discrete = FALSE,
    prefix = "02_all_probes",
    subtitle_text = "All probes",
    outdir_plot = dirs_local$fig_all
  )

  maybe_make_plot(
    plot_df = plot_df_top,
    var_df = res_top$variance,
    color_var = vv,
    discrete = FALSE,
    prefix = "02_top5pct_variable",
    subtitle_text = "Top 5% variable probes",
    outdir_plot = dirs_local$fig_top
  )
}

p_overview_all <- ggplot(plot_df_all, aes(x = PC1, y = PC2)) +
  geom_point(size = params$point_size, alpha = 0.9) +
  labs(
    title = "All probes: PCA overview",
    x = make_axis_label("PC1", res_all$variance),
    y = make_axis_label("PC2", res_all$variance)
  ) +
  theme_bw(base_size = 12)
p_overview_all <- add_point_labels(p_overview_all, plot_df_all, "PC1", "PC2")
save_plot(p_overview_all, file.path(dirs_local$fig_all, "00_overview_all_probes.png"))
save_plot(p_overview_all, file.path(dirs_local$fig_all, "00_overview_all_probes.pdf"))

p_overview_top <- ggplot(plot_df_top, aes(x = PC1, y = PC2)) +
  geom_point(size = params$point_size, alpha = 0.9) +
  labs(
    title = "Top 5% variable probes: PCA overview",
    x = make_axis_label("PC1", res_top$variance),
    y = make_axis_label("PC2", res_top$variance)
  ) +
  theme_bw(base_size = 12)
p_overview_top <- add_point_labels(p_overview_top, plot_df_top, "PC1", "PC2")
save_plot(p_overview_top, file.path(dirs_local$fig_top, "00_overview_top5pct_variable.png"))
save_plot(p_overview_top, file.path(dirs_local$fig_top, "00_overview_top5pct_variable.pdf"))

writeLines(
  capture.output(sessionInfo()),
  con = file.path(params$outdir, "sessionInfo_pca_qc.txt")
)

message("Done. PCA QC outputs written to: ", params$outdir)
