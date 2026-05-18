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
## Clean bead-count QC builder for EPIC / Illumina methylation array
## Purpose: generate qc_summary_low_bead_by_probe.tsv and related bead QC tables
## =========================================================
## Inputs
##   1. IDAT directory readable by read.metharray.exp()
## Outputs
##   1. probe_bead_mapping_address_level.tsv
##   2. probe_bead_mapping_probe_level_full.tsv
##   3. probe_bead_mapping_probe_level_small.tsv
##   4. qc_summary_bead_count_address_level.tsv
##   5. qc_summary_bead_count_probe_level.tsv
##   6. qc_summary_low_bead_by_probe.tsv
## =========================================================

## =========================
## Install packages (run once)
## =========================
# if (!requireNamespace("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
#
# if (!requireNamespace("minfi", quietly = TRUE))
#   BiocManager::install("minfi")

suppressPackageStartupMessages({
  library(minfi)
})

## =========================
## 0. User settings
## =========================
params <- list(
  idat_dir   = dirs$raw_idat_dir,
  output_dir = dirs$bead_qc_dir
)

if (!dir.exists(params$output_dir)) {
  dir.create(params$output_dir, recursive = TRUE)
}

## =========================
## 1. Helper functions
## =========================
write_tsv <- function(x, file) {
  write.table(x, file = file, sep = "\t", quote = FALSE, row.names = FALSE)
}

## =========================
## 2. Read IDAT
## =========================
RGset <- read.metharray.exp(base = params$idat_dir, recursive = TRUE, extended = TRUE)

message("Loaded ", ncol(RGset), " samples.")

## =========================
## 3. Get annotation and nBeads
## =========================
ann <- getAnnotation(RGset)
ann_df <- as.data.frame(ann, stringsAsFactors = FALSE)
ann_df$probe_id <- rownames(ann_df)

nb <- getNBeads(RGset)
nb_df <- as.data.frame(nb, stringsAsFactors = FALSE)
nb_df$address <- rownames(nb_df)

## =========================
## 4. Standardize types
## =========================
ann_df$probe_id <- as.character(ann_df$probe_id)
ann_df$AddressA <- as.character(ann_df$AddressA)
ann_df$AddressB <- as.character(ann_df$AddressB)
nb_df$address   <- as.character(nb_df$address)

sample_cols <- setdiff(colnames(nb_df), "address")
nb_df[, sample_cols] <- lapply(nb_df[, sample_cols, drop = FALSE], function(x) as.numeric(as.character(x)))

## =========================
## 5. Build address -> probe map
## =========================
mapA <- ann_df[, c("probe_id", "AddressA")]
colnames(mapA) <- c("probe_id", "address")

mapB <- ann_df[, c("probe_id", "AddressB")]
colnames(mapB) <- c("probe_id", "address")

address_map <- rbind(mapA, mapB)
address_map <- address_map[!is.na(address_map$address) & address_map$address != "", , drop = FALSE]
address_map <- unique(address_map)

## =========================
## 6. Merge address-level bead counts
## =========================
mapping_long <- merge(address_map, nb_df, by = "address", all.x = TRUE)

ann_keep_cols <- intersect(
  c("probe_id", "Name", "AddressA", "AddressB", "Type", "Color",
    "Probe_Type", "Infinium_Design", "chr", "pos", "strand"),
  colnames(ann_df)
)
ann_keep <- ann_df[, ann_keep_cols, drop = FALSE]
ann_keep <- ann_keep[!duplicated(ann_keep$probe_id), , drop = FALSE]

mapping_long <- merge(mapping_long, ann_keep, by = "probe_id", all.x = TRUE)

meta_cols_long <- c("probe_id", "address", setdiff(ann_keep_cols, "probe_id"))
meta_cols_long <- unique(meta_cols_long)
meta_cols_long <- meta_cols_long[meta_cols_long %in% colnames(mapping_long)]
mapping_long <- mapping_long[, c(meta_cols_long, sample_cols), drop = FALSE]

## =========================
## 7. Build probe-level table
##    For probes with two addresses, average A/B
## =========================
probe_bead_df <- aggregate(
  mapping_long[, sample_cols, drop = FALSE],
  by = list(probe_id = mapping_long$probe_id),
  FUN = function(x) {
    x <- as.numeric(x)
    if (all(is.na(x))) return(NA_real_)
    mean(x, na.rm = TRUE)
  }
)

final_df <- merge(ann_keep, probe_bead_df, by = "probe_id", all.y = TRUE)

preferred_cols <- c(
  "probe_id", "Name", "AddressA", "AddressB",
  "Type", "Color", "Probe_Type", "Infinium_Design",
  "chr", "pos", "strand"
)
existing_preferred <- intersect(preferred_cols, colnames(final_df))
mapping_df_small <- final_df[, c(existing_preferred, sample_cols), drop = FALSE]

## =========================
## 8. Write mapping outputs
## =========================
write_tsv(mapping_long,    file.path(params$output_dir, "probe_bead_mapping_address_level.tsv"))
write_tsv(final_df,        file.path(params$output_dir, "probe_bead_mapping_probe_level_full.tsv"))
write_tsv(mapping_df_small, file.path(params$output_dir, "probe_bead_mapping_probe_level_small.tsv"))

## =========================
## 9. Address-level bead QC
## =========================
address_qc <- data.frame(
  sample = sample_cols,
  n_addresses = sapply(mapping_long[, sample_cols, drop = FALSE], function(x) sum(!is.na(x))),
  n_beads_lt3 = sapply(mapping_long[, sample_cols, drop = FALSE], function(x) sum(x < 3, na.rm = TRUE)),
  frac_beads_lt3 = sapply(mapping_long[, sample_cols, drop = FALSE], function(x) mean(x < 3, na.rm = TRUE)),
  n_beads_lt5 = sapply(mapping_long[, sample_cols, drop = FALSE], function(x) sum(x < 5, na.rm = TRUE)),
  frac_beads_lt5 = sapply(mapping_long[, sample_cols, drop = FALSE], function(x) mean(x < 5, na.rm = TRUE)),
  mean_beads = sapply(mapping_long[, sample_cols, drop = FALSE], function(x) mean(x, na.rm = TRUE)),
  median_beads = sapply(mapping_long[, sample_cols, drop = FALSE], function(x) median(x, na.rm = TRUE)),
  sd_beads = sapply(mapping_long[, sample_cols, drop = FALSE], function(x) sd(x, na.rm = TRUE)),
  min_beads = sapply(mapping_long[, sample_cols, drop = FALSE], function(x) min(x, na.rm = TRUE)),
  max_beads = sapply(mapping_long[, sample_cols, drop = FALSE], function(x) max(x, na.rm = TRUE)),
  stringsAsFactors = FALSE
)

address_qc$flag_lt3_over_1pct <- address_qc$frac_beads_lt3 > 0.01
address_qc$flag_lt5_over_5pct <- address_qc$frac_beads_lt5 > 0.05
address_qc <- address_qc[order(address_qc$frac_beads_lt3, decreasing = TRUE), , drop = FALSE]

write_tsv(address_qc, file.path(params$output_dir, "qc_summary_bead_count_address_level.tsv"))

## =========================
## 10. Probe-level bead QC
## =========================
final_df[, sample_cols] <- lapply(final_df[, sample_cols, drop = FALSE], function(x) as.numeric(as.character(x)))

probe_qc <- data.frame(
  sample = sample_cols,
  n_probes = sapply(final_df[, sample_cols, drop = FALSE], function(x) sum(!is.na(x))),
  n_beads_lt3 = sapply(final_df[, sample_cols, drop = FALSE], function(x) sum(x < 3, na.rm = TRUE)),
  frac_beads_lt3 = sapply(final_df[, sample_cols, drop = FALSE], function(x) mean(x < 3, na.rm = TRUE)),
  n_beads_lt5 = sapply(final_df[, sample_cols, drop = FALSE], function(x) sum(x < 5, na.rm = TRUE)),
  frac_beads_lt5 = sapply(final_df[, sample_cols, drop = FALSE], function(x) mean(x < 5, na.rm = TRUE)),
  mean_beads = sapply(final_df[, sample_cols, drop = FALSE], function(x) mean(x, na.rm = TRUE)),
  median_beads = sapply(final_df[, sample_cols, drop = FALSE], function(x) median(x, na.rm = TRUE)),
  sd_beads = sapply(final_df[, sample_cols, drop = FALSE], function(x) sd(x, na.rm = TRUE)),
  min_beads = sapply(final_df[, sample_cols, drop = FALSE], function(x) min(x, na.rm = TRUE)),
  max_beads = sapply(final_df[, sample_cols, drop = FALSE], function(x) max(x, na.rm = TRUE)),
  stringsAsFactors = FALSE
)

probe_qc$flag_lt3_over_1pct <- probe_qc$frac_beads_lt3 > 0.01
probe_qc$flag_lt5_over_5pct <- probe_qc$frac_beads_lt5 > 0.05
probe_qc <- probe_qc[order(probe_qc$frac_beads_lt3, decreasing = TRUE), , drop = FALSE]

write_tsv(probe_qc, file.path(params$output_dir, "qc_summary_bead_count_probe_level.tsv"))

## =========================
## 11. Probe-level low-bead frequency across samples
## =========================
probe_low_bead_summary <- data.frame(
  probe_id = final_df$probe_id,
  n_samples_nonNA = apply(final_df[, sample_cols, drop = FALSE], 1, function(x) sum(!is.na(x))),
  n_samples_lt3 = apply(final_df[, sample_cols, drop = FALSE], 1, function(x) sum(x < 3, na.rm = TRUE)),
  frac_samples_lt3 = apply(final_df[, sample_cols, drop = FALSE], 1, function(x) mean(x < 3, na.rm = TRUE)),
  n_samples_lt5 = apply(final_df[, sample_cols, drop = FALSE], 1, function(x) sum(x < 5, na.rm = TRUE)),
  frac_samples_lt5 = apply(final_df[, sample_cols, drop = FALSE], 1, function(x) mean(x < 5, na.rm = TRUE)),
  stringsAsFactors = FALSE
)

write_tsv(
  probe_low_bead_summary,
  file.path(params$output_dir, "qc_summary_low_bead_by_probe.tsv")
)

message("Done.")
message("Output files written to: ", params$output_dir)
message("Main downstream file: ", file.path(params$output_dir, "qc_summary_low_bead_by_probe.tsv"))
