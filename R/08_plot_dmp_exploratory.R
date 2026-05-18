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
## Plot exploratory DMP summary
## Reads only files saved by 07_run_dmp_exploratory.R
## =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

## =========================
## 1. User settings
## =========================
params <- list(
  exploratory_outdir = dirs$dmp_exploratory_dir,
  exploratory_figdir = dirs$dmp_exploratory_fig_dir,
  width = 10,
  height = 6,
  dpi = 300
)

dir.create(params$exploratory_figdir, recursive = TRUE, showWarnings = FALSE)

fig_dirs <- list(
  overview = file.path(params$exploratory_figdir, "01_overview")
)

invisible(lapply(fig_dirs, function(d) dir.create(d, recursive = TRUE, showWarnings = FALSE)))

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

## =========================
## 3. File paths
## =========================
files <- list(
  registry = file.path(params$exploratory_outdir, "exploratory_model_registry.tsv"),
  summary = file.path(params$exploratory_outdir, "exploratory_model_summary.tsv")
)

for (nm in names(files)) stop_if_missing(files[[nm]])

## =========================
## 4. Read data
## =========================
registry_df <- read_tsv(files$registry)
summary_df <- read_tsv(files$summary)

theme_set(theme_bw(base_size = 12))

## =========================
## 5. Prepare summary table
## =========================
summary_plot_df <- merge(
  summary_df,
  registry_df[, c("feature", "status"), drop = FALSE],
  by = "feature",
  all.x = TRUE,
  sort = FALSE
)

summary_plot_df <- summary_plot_df[summary_plot_df$status == "run", , drop = FALSE]
summary_plot_df <- summary_plot_df[order(-summary_plot_df$n_p_lt_1e_5,
                                         -summary_plot_df$n_fdr_lt_0_05), , drop = FALSE]
summary_plot_df$feature <- factor(summary_plot_df$feature, levels = summary_plot_df$feature)

plot_long <- reshape(
  summary_plot_df[, c("feature", "n_fdr_lt_0_05", "n_p_lt_1e_5"), drop = FALSE],
  varying = c("n_fdr_lt_0_05", "n_p_lt_1e_5"),
  v.names = "count",
  timevar = "metric",
  times = c("FDR < 0.05", "P < 1e-5"),
  direction = "long"
)
rownames(plot_long) <- NULL
plot_long$metric <- factor(plot_long$metric, levels = c("FDR < 0.05", "P < 1e-5"))

## =========================
## 6. Plot exploratory summary
## =========================
p_summary <- ggplot(plot_long, aes(x = feature, y = count, fill = metric)) +
  geom_col(position = "dodge") +
  geom_text(aes(label = count), position = position_dodge(width = 0.9), vjust = -0.35, size = 3) +
  labs(
    title = "Exploratory model summary",
    x = NULL,
    y = "Number of CpGs"
  ) +
  theme(axis.text.x = element_text(angle = 35, hjust = 1))

save_plot(p_summary, "01_exploratory_model_summary", fig_dirs$overview)

## =========================
## 7. Save plot manifest
## =========================
plot_manifest <- data.frame(
  file = file.path("01_overview", "01_exploratory_model_summary.pdf"),
  use_for = "exploratory model summary",
  stringsAsFactors = FALSE
)

write.table(
  plot_manifest,
  file = file.path(params$exploratory_figdir, "plot_manifest_exploratory.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

writeLines(
  capture.output(sessionInfo()),
  con = file.path(params$exploratory_figdir, "sessionInfo_plotting_exploratory.txt")
)

cat("Done. Exploratory figures written to: ", params$exploratory_figdir, "\n", sep = "")
