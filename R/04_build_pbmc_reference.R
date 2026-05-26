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
## Build PBMC 5-cell methylation reference from GSE35069
## Improved version:
##   - can harmonize marker selection to the final target beta matrix
##   - tests multiple candidate references automatically
##   - selects one candidate as the project default reference
## =========================================================

suppressPackageStartupMessages({
  library(GEOquery)
  library(limma)
  library(EpiDISH)
})

## =========================
## 0. User settings
## =========================
params <- list(
  geo_accession = "GSE35069",
  output_dir = dirs$reference_dir,
  reference_rds = files$pbmc_reference_file,
  reference_csv = file.path(dirs$reference_dir, "pbmc_5cell_reference_from_GSE35069.csv"),
  reference_full_rds = file.path(dirs$reference_dir, "pbmc_5cell_reference_from_GSE35069_full.rds"),
  celltype_count_tsv = file.path(dirs$reference_dir, "pbmc_5cell_reference_celltype_counts.tsv"),
  excluded_sex_chr_cpg_tsv = file.path(dirs$reference_dir, "pbmc_5cell_reference_excluded_sex_chr_cpgs.tsv"),
  chromosome_filter_summary_tsv = file.path(dirs$reference_dir, "pbmc_5cell_reference_chromosome_filter_summary.tsv"),

  target_beta_file = files$beta_file,
  collapse_target_prefix = TRUE,
  candidate_top_n = c(50, 100, 200),

  wanted_celltypes = c("CD4T", "CD8T", "NK", "Bcell", "Mono"),
  default_reference_mode = "autosome_only", # choose "autosome_only" or "all_cpgs"
  min_common_cpg_for_evaluation = 100,

  ## new decision-tree style selection rule
  min_n_common_cpg_required = 400,

  candidate_dir = file.path(dirs$reference_dir, "candidate_references"),
  candidate_summary_tsv = file.path(dirs$reference_dir, "pbmc_5cell_reference_candidates_summary.tsv"),
  selected_info_tsv = file.path(dirs$reference_dir, "pbmc_5cell_reference_selected_info.tsv"),
  selected_ref_cor_tsv = file.path(dirs$reference_dir, "pbmc_5cell_reference_selected_cor_matrix.tsv"),
  geo_cache_dir = file.path(dirs$reference_dir, "geo_cache")
)

analysis_config <- read_analysis_config(file.path(project_root, "config", "analysis_config.yml"))
params$geo_accession <- cfg_get(analysis_config, c("pbmc_reference", "geo_accession"), params$geo_accession)
params$collapse_target_prefix <- cfg_get(analysis_config, c("pbmc_reference", "collapse_target_prefix"), params$collapse_target_prefix)
params$candidate_top_n <- as.numeric(cfg_vec(analysis_config, c("pbmc_reference", "candidate_top_n"), params$candidate_top_n))
params$wanted_celltypes <- cfg_vec(analysis_config, c("pbmc_reference", "wanted_celltypes"), params$wanted_celltypes)
params$default_reference_mode <- cfg_get(analysis_config, c("pbmc_reference", "default_reference_mode"), params$default_reference_mode)
params$min_common_cpg_for_evaluation <- cfg_get(analysis_config, c("pbmc_reference", "min_common_cpg_for_evaluation"), params$min_common_cpg_for_evaluation)
params$min_n_common_cpg_required <- cfg_get(analysis_config, c("pbmc_reference", "min_n_common_cpg_required"), params$min_n_common_cpg_required)

if (!dir.exists(params$output_dir)) {
  dir.create(params$output_dir, recursive = TRUE)
}
if (!dir.exists(params$candidate_dir)) {
  dir.create(params$candidate_dir, recursive = TRUE)
}
if (!dir.exists(params$geo_cache_dir)) {
  dir.create(params$geo_cache_dir, recursive = TRUE)
}

## =========================
## 1. Helper functions
## =========================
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

normalize_reference_ids <- function(mat) {
  mat <- as.matrix(mat)
  rownames(mat) <- sub("_.*$", "", rownames(mat))
  mat
}

get_marker_chr_filter_from_gse <- function(gse) {
  platform_data <- fData(gse)
  chr_col <- intersect(c("CHR", "Chromosome", "chromosome", "chr"), colnames(platform_data))
  if (length(chr_col) == 0) {
    warning("No chromosome column found in GEO platform annotation; sex-chromosome CpGs were not filtered.")
    return(list(
      all_cpgs = unique(sub("_.*$", "", rownames(platform_data))),
      autosomal_cpgs = NULL,
      excluded_sex_chr_cpgs = data.frame(cpg_id = character(0), chromosome = character(0))
    ))
  }

  cpg_ids <- sub("_.*$", "", rownames(platform_data))
  chr <- as.character(platform_data[[chr_col[1]]])
  chr <- sub("^chr", "", chr, ignore.case = TRUE)

  sex_chr_keep <- chr %in% c("X", "Y", "23", "24")
  excluded <- unique(data.frame(
    cpg_id = cpg_ids[sex_chr_keep],
    chromosome = chr[sex_chr_keep],
    stringsAsFactors = FALSE
  ))

  list(
    all_cpgs = unique(cpg_ids),
    autosomal_cpgs = unique(cpg_ids[chr %in% as.character(1:22)]),
    excluded_sex_chr_cpgs = excluded
  )
}

download_gse_series <- function(accession, destdir) {
  options(timeout = max(600, getOption("timeout")))
  gse <- tryCatch(
    GEOquery::getGEO(accession, GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = destdir),
    error = function(e1) {
      message("First GEO download attempt failed. Retrying once from cache dir...")
      GEOquery::getGEO(accession, GSEMatrix = TRUE, AnnotGPL = FALSE, destdir = destdir)
    }
  )
  if (is.list(gse)) gse <- gse[[1]]

  beta <- exprs(gse)
  pheno <- pData(gse)
  pheno$GSM <- rownames(pheno)

  title_col <- if ("title" %in% colnames(pheno)) "title" else colnames(pheno)[1]
  tt <- tolower(pheno[[title_col]])

  pheno$CellType <- NA_character_
  pheno$CellType[grepl("^cd14\\+", tt)] <- "Mono"
  pheno$CellType[grepl("^cd19\\+", tt)] <- "Bcell"
  pheno$CellType[grepl("^cd56\\+", tt)] <- "NK"
  pheno$CellType[grepl("^cd8\\+",  tt)] <- "CD8T"
  pheno$CellType[grepl("^cd4\\+",  tt)] <- "CD4T"
  pheno$CellType[grepl("^pbmc",     tt)] <- "PBMC"
  pheno$CellType[grepl("^gran",     tt)] <- "Gran"
  pheno$CellType[grepl("^wb|^whole",tt)] <- "WBC"
  pheno$CellType[grepl("^neu",      tt)] <- "Neu"
  pheno$CellType[grepl("^eos",      tt)] <- "Eos"

  list(beta = beta, pheno = pheno, gse = gse)
}

build_pbmc_reference_from_gse <- function(beta,
                                          pheno,
                                          wanted,
                                          top_n_per_direction,
                                          allowed_cpgs = NULL) {
  keep <- pheno$CellType %in% wanted
  if (sum(keep) == 0) {
    stop("No sorted PBMC-like samples found. Check table(pheno$CellType).", call. = FALSE)
  }

  beta_ref <- beta[, keep, drop = FALSE]
  pheno_ref <- pheno[keep, , drop = FALSE]

  beta_ref <- normalize_reference_ids(beta_ref)

  ok <- apply(beta_ref, 1, function(x) all(is.finite(x)) && all(x >= 0) && all(x <= 1))
  beta_ref <- beta_ref[ok, , drop = FALSE]

  if (!is.null(allowed_cpgs)) {
    beta_ref <- beta_ref[intersect(rownames(beta_ref), allowed_cpgs), , drop = FALSE]
  }

  if (nrow(beta_ref) < length(wanted) * top_n_per_direction) {
    warning(sprintf(
      "Only %d CpGs remain before marker selection for top_n=%d.",
      nrow(beta_ref), top_n_per_direction
    ))
  }

  group <- factor(pheno_ref$CellType, levels = wanted)
  design <- model.matrix(~0 + group)
  colnames(design) <- levels(group)
  fit <- lmFit(beta_ref, design)

  selected <- character(0)
  for (ct in wanted) {
    others <- setdiff(wanted, ct)
    cm <- makeContrasts(
      contrasts = paste0(ct, " - (", paste(others, collapse = " + "), ")/", length(others)),
      levels = design
    )
    fit2 <- eBayes(contrasts.fit(fit, cm))
    tt <- topTable(fit2, number = Inf, sort.by = "none")
    hi <- rownames(tt)[order(tt$logFC, decreasing = TRUE)]
    lo <- rownames(tt)[order(tt$logFC, decreasing = FALSE)]
    selected <- unique(c(selected, head(hi, top_n_per_direction), head(lo, top_n_per_direction)))
  }

  ref.m <- sapply(wanted, function(ct) {
    rowMeans(beta_ref[selected, group == ct, drop = FALSE], na.rm = TRUE)
  })
  ref.m <- as.matrix(ref.m)
  rownames(ref.m) <- selected

  list(
    ref.m = ref.m,
    marker_cpgs = rownames(ref.m),
    beta_reference = beta_ref,
    pheno_reference = pheno_ref
  )
}

evaluate_reference_on_target <- function(ref.m,
                                         target_beta,
                                         min_common_cpg = 100) {
  common_cpg <- intersect(rownames(target_beta), rownames(ref.m))

  ref_cor <- suppressWarnings(cor(ref.m, use = "pairwise.complete.obs"))
  offdiag_ref <- abs(ref_cor[upper.tri(ref_cor)])
  mean_abs_ref_cor <- if (length(offdiag_ref) > 0) mean(offdiag_ref, na.rm = TRUE) else NA_real_
  max_abs_ref_cor  <- if (length(offdiag_ref) > 0) max(offdiag_ref, na.rm = TRUE) else NA_real_

  out <- list(
    n_common_cpg = length(common_cpg),
    mean_abs_ref_cor = mean_abs_ref_cor,
    max_abs_ref_cor = max_abs_ref_cor,
    zero_fraction_rate = NA_real_,
    near_boundary_rate = NA_real_,
    mean_fraction_sd = NA_real_
  )

  if (length(common_cpg) < min_common_cpg) return(out)

  target_use <- target_beta[common_cpg, , drop = FALSE]
  ref_use <- ref.m[common_cpg, , drop = FALSE]

  res <- epidish(
    beta.m = target_use,
    ref.m = ref_use,
    method = "RPC"
  )

  estF <- as.matrix(res$estF)

  out$zero_fraction_rate <- mean(estF <= 1e-8, na.rm = TRUE)
  out$near_boundary_rate <- mean(estF <= 1e-4 | estF >= 0.9999, na.rm = TRUE)
  out$mean_fraction_sd <- mean(apply(estF, 2, sd, na.rm = TRUE), na.rm = TRUE)
  out
}

build_reference_set <- function(set_name,
                                allowed_marker_cpgs,
                                exclude_sex_chr_cpgs,
                                obj,
                                target_beta_use,
                                params,
                                reference_dir) {
  set_candidate_dir <- file.path(params$candidate_dir, set_name)
  dir.create(set_candidate_dir, recursive = TRUE, showWarnings = FALSE)

  candidate_grid <- data.frame(
    top_n_per_direction = params$candidate_top_n,
    stringsAsFactors = FALSE
  )

  candidate_records <- vector("list", nrow(candidate_grid))
  candidate_refs <- vector("list", nrow(candidate_grid))

  for (i in seq_len(nrow(candidate_grid))) {
    top_n <- candidate_grid$top_n_per_direction[i]
    candidate_name <- paste0(set_name, "_top", top_n)

    message("Building candidate: ", candidate_name)

    cand <- build_pbmc_reference_from_gse(
      beta = obj$beta,
      pheno = obj$pheno,
      wanted = params$wanted_celltypes,
      top_n_per_direction = top_n,
      allowed_cpgs = allowed_marker_cpgs
    )

    eval <- if (!is.null(target_beta_use)) {
      evaluate_reference_on_target(
        ref.m = cand$ref.m,
        target_beta = target_beta_use,
        min_common_cpg = params$min_common_cpg_for_evaluation
      )
    } else {
      list(
        n_common_cpg = NA_integer_,
        mean_abs_ref_cor = suppressWarnings(mean(abs(cor(cand$ref.m))[upper.tri(cor(cand$ref.m))]), na.rm = TRUE),
        max_abs_ref_cor = suppressWarnings(max(abs(cor(cand$ref.m))[upper.tri(cor(cand$ref.m))]), na.rm = TRUE),
        zero_fraction_rate = NA_real_,
        near_boundary_rate = NA_real_,
        mean_fraction_sd = NA_real_
      )
    }

    candidate_records[[i]] <- data.frame(
      reference_mode = set_name,
      candidate_name = candidate_name,
      top_n_per_direction = top_n,
      n_marker_cpg = nrow(cand$ref.m),
      exclude_sex_chr_cpgs = exclude_sex_chr_cpgs,
      n_marker_selection_pool_cpg = if (is.null(allowed_marker_cpgs)) NA_integer_ else length(allowed_marker_cpgs),
      n_common_cpg = eval$n_common_cpg,
      mean_abs_ref_cor = eval$mean_abs_ref_cor,
      max_abs_ref_cor = eval$max_abs_ref_cor,
      zero_fraction_rate = eval$zero_fraction_rate,
      near_boundary_rate = eval$near_boundary_rate,
      mean_fraction_sd = eval$mean_fraction_sd,
      stringsAsFactors = FALSE
    )

    candidate_refs[[i]] <- cand

    saveRDS(cand$ref.m, file = file.path(set_candidate_dir, paste0(candidate_name, ".rds")))
    write.csv(cand$ref.m, file = file.path(set_candidate_dir, paste0(candidate_name, ".csv")))
  }

  candidate_summary <- do.call(rbind, candidate_records)

  candidate_summary$pass_overlap_threshold <- candidate_summary$n_common_cpg >= params$min_n_common_cpg_required
  candidate_summary$rank_overlap <- rank(-candidate_summary$n_common_cpg, ties.method = "min", na.last = "keep")
  candidate_summary$rank_boundary <- rank(candidate_summary$near_boundary_rate, ties.method = "min", na.last = "keep")
  candidate_summary$rank_refcor <- rank(candidate_summary$mean_abs_ref_cor, ties.method = "min", na.last = "keep")
  candidate_summary$rank_fraction_sd <- rank(-candidate_summary$mean_fraction_sd, ties.method = "min", na.last = "keep")

  eligible_summary <- candidate_summary[candidate_summary$pass_overlap_threshold %in% TRUE, , drop = FALSE]
  if (nrow(eligible_summary) == 0) {
    warning(sprintf(
      "No %s candidate passed n_common_cpg >= %d. Falling back to all candidates.",
      set_name, params$min_n_common_cpg_required
    ))
    eligible_summary <- candidate_summary
  }

  eligible_summary <- eligible_summary[order(
    eligible_summary$near_boundary_rate,
    eligible_summary$mean_abs_ref_cor,
    -eligible_summary$mean_fraction_sd,
    -eligible_summary$n_common_cpg
  ), , drop = FALSE]
  eligible_summary$decision_tree_rank <- seq_len(nrow(eligible_summary))

  selected_name <- eligible_summary$candidate_name[1]
  selected_idx <- match(selected_name, vapply(candidate_records, function(x) as.character(x$candidate_name[1]), character(1)))
  selected_ref <- candidate_refs[[selected_idx]]

  candidate_summary$selected <- candidate_summary$candidate_name == selected_name
  candidate_summary$selection_rule <- ifelse(
    candidate_summary$pass_overlap_threshold,
    paste0("eligible_if_n_common_cpg>=", params$min_n_common_cpg_required),
    paste0("filtered_out_if_n_common_cpg<", params$min_n_common_cpg_required)
  )
  candidate_summary$decision_tree_rank <- eligible_summary$decision_tree_rank[
    match(candidate_summary$candidate_name, eligible_summary$candidate_name)
  ]
  candidate_summary$total_rank <- candidate_summary$decision_tree_rank
  candidate_summary <- candidate_summary[order(
    is.na(candidate_summary$decision_tree_rank),
    candidate_summary$decision_tree_rank,
    candidate_summary$near_boundary_rate,
    candidate_summary$mean_abs_ref_cor,
    -candidate_summary$mean_fraction_sd,
    -candidate_summary$n_common_cpg
  ), , drop = FALSE]

  selected_info <- candidate_summary[candidate_summary$selected, , drop = FALSE]
  selected_ref_cor <- suppressWarnings(cor(selected_ref$ref.m, use = "pairwise.complete.obs"))

  prefix <- file.path(reference_dir, paste0("pbmc_5cell_reference_from_GSE35069_", set_name))
  paths <- list(
    reference_rds = paste0(prefix, ".rds"),
    reference_csv = paste0(prefix, ".csv"),
    reference_full_rds = paste0(prefix, "_full.rds"),
    candidate_summary_tsv = file.path(reference_dir, paste0("pbmc_5cell_reference_candidates_summary_", set_name, ".tsv")),
    selected_info_tsv = file.path(reference_dir, paste0("pbmc_5cell_reference_selected_info_", set_name, ".tsv")),
    selected_ref_cor_tsv = file.path(reference_dir, paste0("pbmc_5cell_reference_selected_cor_matrix_", set_name, ".tsv"))
  )

  write.table(candidate_summary, file = paths$candidate_summary_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(selected_info, file = paths$selected_info_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
  write.csv(selected_ref$ref.m, paths$reference_csv)
  saveRDS(selected_ref$ref.m, paths$reference_rds)
  write.table(selected_ref_cor, file = paths$selected_ref_cor_tsv, sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

  selected_full <- list(
    reference_mode = set_name,
    selected_candidate = selected_info,
    candidate_summary = candidate_summary,
    ref.m = selected_ref$ref.m,
    marker_cpgs = rownames(selected_ref$ref.m),
    beta_reference = selected_ref$beta_reference,
    pheno_reference = selected_ref$pheno_reference,
    exclude_sex_chr_cpgs = exclude_sex_chr_cpgs,
    allowed_marker_cpgs = allowed_marker_cpgs,
    target_beta_file_used = if (file.exists(params$target_beta_file)) params$target_beta_file else NA_character_
  )
  saveRDS(selected_full, paths$reference_full_rds)

  list(
    reference_mode = set_name,
    selected_name = selected_name,
    selected_ref = selected_ref,
    selected_info = selected_info,
    candidate_summary = candidate_summary,
    selected_ref_cor = selected_ref_cor,
    selected_full = selected_full,
    paths = paths
  )
}

## =========================
## 2. Optional target beta matrix for candidate evaluation only
## Note: this is no longer used to pre-filter candidate marker CpGs.
## =========================
target_beta_use <- NULL
target_cpgs <- NULL

if (file.exists(params$target_beta_file)) {
  message("Loading target beta matrix for overlap-aware reference selection...")
  target_beta_use <- readRDS(params$target_beta_file)
  target_beta_use <- as.matrix(target_beta_use)

  if (isTRUE(params$collapse_target_prefix)) {
    target_beta_use <- collapse_to_prefix(target_beta_use)
  } else {
    rownames(target_beta_use) <- sub("_.*$", "", rownames(target_beta_use))
  }

  target_cpgs <- rownames(target_beta_use)
  message("Target CpGs available for reference matching: ", length(target_cpgs))
} else {
  message("Target beta file not found. Will build candidates without target-overlap restriction.")
}

## =========================
## 3. Download GEO and inspect cell-type counts
## =========================
obj <- download_gse_series(params$geo_accession, destdir = params$geo_cache_dir)

chr_filter <- get_marker_chr_filter_from_gse(obj$gse)
all_marker_cpgs <- chr_filter$all_cpgs
autosomal_marker_cpgs <- chr_filter$autosomal_cpgs
excluded_sex_chr_cpgs <- chr_filter$excluded_sex_chr_cpgs

message("All CpGs available for marker selection: ", length(all_marker_cpgs))
if (!is.null(autosomal_marker_cpgs)) {
  message("Autosomal CpGs available for marker selection: ", length(autosomal_marker_cpgs))
}
message("Sex-chromosome CpGs excluded from autosome-only marker selection: ", nrow(excluded_sex_chr_cpgs))

write.table(
  excluded_sex_chr_cpgs,
  file = params$excluded_sex_chr_cpg_tsv,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

chromosome_filter_summary <- data.frame(
  metric = c("all_cpgs", "excluded_sex_chr_cpgs", "autosomal_cpgs"),
  value = c(length(all_marker_cpgs), nrow(excluded_sex_chr_cpgs), length(autosomal_marker_cpgs)),
  stringsAsFactors = FALSE
)
write.table(
  chromosome_filter_summary,
  file = params$chromosome_filter_summary_tsv,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

celltype_counts <- as.data.frame(table(obj$pheno$CellType, useNA = "ifany"), stringsAsFactors = FALSE)
colnames(celltype_counts) <- c("CellType", "N")
write.table(
  celltype_counts,
  file = params$celltype_count_tsv,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

## =========================
## 4. Build candidate references
## =========================
all_cpgs_result <- build_reference_set(
  set_name = "all_cpgs",
  allowed_marker_cpgs = all_marker_cpgs,
  exclude_sex_chr_cpgs = FALSE,
  obj = obj,
  target_beta_use = target_beta_use,
  params = params,
  reference_dir = dirs$reference_dir
)

autosome_only_result <- build_reference_set(
  set_name = "autosome_only",
  allowed_marker_cpgs = autosomal_marker_cpgs,
  exclude_sex_chr_cpgs = TRUE,
  obj = obj,
  target_beta_use = target_beta_use,
  params = params,
  reference_dir = dirs$reference_dir
)

reference_results <- list(
  all_cpgs = all_cpgs_result,
  autosome_only = autosome_only_result
)

if (!params$default_reference_mode %in% names(reference_results)) {
  stop("default_reference_mode must be one of: ", paste(names(reference_results), collapse = ", "), call. = FALSE)
}

default_result <- reference_results[[params$default_reference_mode]]

## =========================
## 5. Save selected default reference to the workflow path
## =========================
write.table(default_result$candidate_summary, file = params$candidate_summary_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
write.table(default_result$selected_info, file = params$selected_info_tsv, sep = "\t", quote = FALSE, row.names = FALSE)
write.csv(default_result$selected_ref$ref.m, params$reference_csv)
saveRDS(default_result$selected_ref$ref.m, params$reference_rds)
write.table(default_result$selected_ref_cor, file = params$selected_ref_cor_tsv, sep = "\t", quote = FALSE, row.names = TRUE, col.names = NA)

default_full <- default_result$selected_full
default_full$default_reference_mode <- params$default_reference_mode
default_full$all_reference_modes <- names(reference_results)
default_full$mode_specific_paths <- lapply(reference_results, function(x) x$paths)
default_full$excluded_sex_chr_cpgs <- excluded_sex_chr_cpgs
default_full$chromosome_filter_summary <- chromosome_filter_summary
saveRDS(default_full, params$reference_full_rds)

message("Done.")
message("Default reference mode: ", params$default_reference_mode)
message("Selected candidate by decision tree: ", default_result$selected_name)
message("Selected marker CpGs: ", nrow(default_result$selected_ref$ref.m))
message("Default workflow reference updated:")
message("  ", params$reference_rds)
message("  ", params$reference_csv)
message("Default candidate summary:")
message("  ", params$candidate_summary_tsv)
message("Mode-specific references also written for: ", paste(names(reference_results), collapse = ", "))
