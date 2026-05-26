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

## =========================================================
## Clean PBMC fraction estimation script
## Improved version:
##   - uses the selected default reference from step 03
##   - harmonizes CpG IDs with the same prefix-collapse logic used in step 03
## =========================================================

suppressPackageStartupMessages({
  library(EpiDISH)
})

## =========================
## 0. User settings
## =========================
params <- list(
  beta_file = files$beta_file,
  reference_file = files$pbmc_reference_file,
  output_dir = dirs$fractions_dir,
  method = "RPC",
  collapse_target_prefix = TRUE,
  expected_celltypes = c("CD4T", "CD8T", "NK", "Bcell", "Mono")
)

analysis_config <- read_analysis_config(file.path(project_root, "config", "analysis_config.yml"))
params$method <- cfg_get(analysis_config, c("pbmc_fractions", "method"), params$method)
params$collapse_target_prefix <- cfg_get(analysis_config, c("pbmc_fractions", "collapse_target_prefix"), params$collapse_target_prefix)
params$expected_celltypes <- cfg_vec(analysis_config, c("pbmc_fractions", "expected_celltypes"), params$expected_celltypes)

if (!dir.exists(params$output_dir)) {
  dir.create(params$output_dir, recursive = TRUE)
}

## =========================
## 1. Helper functions
## =========================
stop_if_missing <- function(x, label) {
  if (!file.exists(x)) {
    stop(sprintf("Missing %s: %s", label, x), call. = FALSE)
  }
}

collapse_to_prefix <- function(mat) {
  mat <- as.matrix(mat)
  ids <- rownames(mat)
  if (is.null(ids)) stop("Input matrix has no rownames.", call. = FALSE)

  prefix <- sub("_.*$", "", ids)
  split_idx <- split(seq_along(prefix), prefix)

  out <- t(vapply(
    split_idx,
    function(idx) {
      if (length(idx) == 1L) {
        as.numeric(mat[idx, , drop = TRUE])
      } else {
        colMeans(mat[idx, , drop = FALSE], na.rm = TRUE)
      }
    },
    numeric(ncol(mat))
  ))

  out <- as.matrix(out)
  rownames(out) <- names(split_idx)
  colnames(out) <- colnames(mat)
  out
}

load_reference_matrix <- function(x) {
  ref_obj <- readRDS(x)

  if (is.matrix(ref_obj) || is.data.frame(ref_obj)) {
    ref_m <- as.matrix(ref_obj)
  } else if (is.list(ref_obj) && "ref.m" %in% names(ref_obj)) {
    ref_m <- as.matrix(ref_obj$ref.m)
  } else {
    stop("reference_file must be either a matrix/data.frame or a list containing ref.m", call. = FALSE)
  }

  rownames(ref_m) <- sub("_.*$", "", rownames(ref_m))
  ref_m
}

## =========================
## 2. Check inputs
## =========================
stop_if_missing(params$beta_file, "beta_file")
stop_if_missing(params$reference_file, "reference_file")

## =========================
## 3. Read beta matrix and reference
## =========================
Betas <- readRDS(params$beta_file)
Betas <- as.matrix(Betas)
ref.m <- load_reference_matrix(params$reference_file)

if (isTRUE(params$collapse_target_prefix)) {
  Betas <- collapse_to_prefix(Betas)
} else {
  rownames(Betas) <- sub("_.*$", "", rownames(Betas))
}

## =========================
## 4. Align CpGs between target and reference
## =========================
common_cpg <- intersect(rownames(Betas), rownames(ref.m))

if (length(common_cpg) == 0) {
  stop("No overlapping CpGs between target beta matrix and reference.", call. = FALSE)
}

Betas_use <- Betas[common_cpg, , drop = FALSE]
ref_use   <- ref.m[common_cpg, , drop = FALSE]

## =========================
## 5. Check cell types in reference
## =========================
celltypes_keep <- intersect(params$expected_celltypes, colnames(ref_use))

if (length(celltypes_keep) == 0) {
  stop("None of the expected cell types were found in the reference matrix.", call. = FALSE)
}

ref_use <- ref_use[, celltypes_keep, drop = FALSE]

## =========================
## 6. Estimate fractions
## =========================
res <- epidish(
  beta.m = Betas_use,
  ref.m  = ref_use,
  method = params$method
)

fractions <- as.data.frame(res$estF)
fractions$sample_id <- rownames(fractions)

fractions_out <- fractions[, c("sample_id", celltypes_keep), drop = FALSE]

## =========================
## 7. Save outputs
## =========================
saveRDS(fractions_out, file.path(params$output_dir, "fractions.rds"))

write.table(
  fractions_out,
  file = file.path(params$output_dir, "fractions.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

fraction_summary <- data.frame(
  metric = c(
    "n_samples",
    "n_cpg_in_target",
    "n_cpg_in_reference",
    "n_common_cpg",
    "n_celltypes_used"
  ),
  value = c(
    ncol(Betas_use),
    nrow(Betas),
    nrow(ref.m),
    length(common_cpg),
    length(celltypes_keep)
  ),
  stringsAsFactors = FALSE
)

write.table(
  fraction_summary,
  file = file.path(params$output_dir, "fraction_summary.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Done.")
message("Output files created:")
message("  ", file.path(params$output_dir, "fractions.tsv"))
message("  ", file.path(params$output_dir, "fractions.rds"))
message("Samples: ", nrow(fractions_out), "; cell types: ", paste(celltypes_keep, collapse = ", "))
message("Common CpGs used for deconvolution: ", length(common_cpg))
