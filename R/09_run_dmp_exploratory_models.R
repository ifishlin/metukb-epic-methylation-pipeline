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
## Run exploratory DMP models for additional phenotype features
## Purpose:
##   run one direct-effect model per exploratory feature
##   and save each model to its own subdirectory
## =========================================================

suppressPackageStartupMessages({
  library(data.table)
  library(limma)
})

## =========================
## 1. User settings
## =========================
params <- list(
  mval_rds       = files$mval_rds,
  phenotype_file = files$phenotype_file,
  fractions_file = files$fractions_file,
  outdir         = dirs$dmp_exploratory_dir,

  pheno_sample_col = "sample_id",
  sex_col          = "sex",
  age_col          = "age_op",

  fraction_cols    = c("CD4T", "CD8T", "NK", "Bcell"),

  exploratory_features = c(
    "prosthetic_valve",
    "wbc",
    "log_wbc",
    "streptococcus",
    "s_aureus",
    "coagulase_neg_staph",
    "enterococcus",
    "mortality_10wk",
    "sex",
    "age_op"
  ),

  sex_levels       = c("w", "m"),
  yesno_levels     = c(0, 1),
  yesno_labels     = c("no", "yes"),

  binary_min_n_per_level = 3,
  top_n_save = 100
)

analysis_config <- read_analysis_config(file.path(project_root, "config", "analysis_config.yml"))
if (!isTRUE(cfg_get(analysis_config, c("exploratory_models", "enabled"), TRUE))) {
  stop("exploratory_models.enabled must be true to run exploratory DMP models.", call. = FALSE)
}
params$pheno_sample_col <- cfg_get(analysis_config, c("metadata", "sample_id_col"), params$pheno_sample_col)
params$sex_col <- cfg_get(analysis_config, c("features", "sex", "source_column"), params$sex_col)
params$age_col <- cfg_get(analysis_config, c("features", "age_op", "source_column"), params$age_col)
params$fraction_cols <- cfg_vec(analysis_config, c("fractions", "covariates"), params$fraction_cols)
params$exploratory_features <- cfg_vec(analysis_config, c("exploratory_models", "features"), params$exploratory_features)
params$sex_levels <- cfg_vec(analysis_config, c("features", "sex", "levels"), params$sex_levels)
params$yesno_levels <- cfg_vec(analysis_config, c("features", "prosthetic_valve", "levels"), params$yesno_levels)
params$yesno_labels <- cfg_vec(analysis_config, c("features", "prosthetic_valve", "labels"), params$yesno_labels)
params$binary_min_n_per_level <- cfg_int(analysis_config, c("exploratory_models", "binary_min_n_per_level"), params$binary_min_n_per_level)
params$top_n_save <- cfg_int(analysis_config, c("exploratory_models", "top_n_save"), params$top_n_save)

dir.create(params$outdir, recursive = TRUE, showWarnings = FALSE)

## =========================
## 2. Helper functions
## =========================
stop_if_missing <- function(x, name) {
  if (!file.exists(x)) {
    stop(sprintf("Input file not found: %s (%s)", name, x), call. = FALSE)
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

assert_required_cols <- function(df, cols, df_name) {
  miss <- setdiff(cols, colnames(df))
  if (length(miss) > 0) {
    stop(sprintf("%s is missing required columns: %s",
                 df_name, paste(miss, collapse = ", ")),
         call. = FALSE)
  }
}

assert_unique <- function(x, what) {
  if (anyDuplicated(x)) {
    dup <- unique(x[duplicated(x)])
    stop(sprintf("Duplicate %s found: %s", what, paste(head(dup, 10), collapse = ", ")),
         call. = FALSE)
  }
}

align_by_sample_ids <- function(m_mat, pheno, fractions, sample_col = "sample_id") {
  pheno_ids <- pheno[[sample_col]]
  frac_ids  <- fractions[[sample_col]]
  m_ids     <- colnames(m_mat)

  miss_in_frac <- setdiff(pheno_ids, frac_ids)
  miss_in_mmat <- setdiff(pheno_ids, m_ids)

  if (length(miss_in_frac) > 0) {
    stop(sprintf("These phenotype samples are missing in fractions: %s",
                 paste(head(miss_in_frac, 10), collapse = ", ")),
         call. = FALSE)
  }

  if (length(miss_in_mmat) > 0) {
    stop(sprintf("These phenotype samples are missing in M-value matrix: %s",
                 paste(head(miss_in_mmat, 10), collapse = ", ")),
         call. = FALSE)
  }

  fractions2 <- fractions[match(pheno_ids, frac_ids), , drop = FALSE]
  m_mat2     <- m_mat[, match(pheno_ids, m_ids), drop = FALSE]

  stopifnot(identical(pheno_ids, fractions2[[sample_col]]))
  stopifnot(identical(pheno_ids, colnames(m_mat2)))

  list(m_mat = m_mat2, pheno = pheno, fractions = fractions2)
}

make_yesno_factor <- function(x) {
  factor(x, levels = params$yesno_levels, labels = as.character(params$yesno_labels))
}

run_dmp_model <- function(model_name, formula_obj, analysis_df, m_mat2, outdir,
                          coef_name, top_n_save = 100) {
  design <- model.matrix(formula_obj, data = analysis_df)

  fit <- lmFit(m_mat2, design)
  fit <- eBayes(fit, robust = TRUE)

  if (!coef_name %in% colnames(coef(fit))) {
    stop(sprintf("Coefficient '%s' was not found for model '%s'. Available coefficients: %s",
                 coef_name, model_name, paste(colnames(coef(fit)), collapse = ", ")),
         call. = FALSE)
  }

  res <- topTable(fit, coef = coef_name, number = Inf, sort.by = "P")
  res$cpg_id <- rownames(res)
  res <- res[, c("cpg_id", setdiff(colnames(res), "cpg_id"))]

  write_tsv(design,
            file.path(outdir, sprintf("design_matrix_%s.tsv", model_name)),
            row.names = TRUE, col.names = NA)

  write_tsv(res,
            file.path(outdir, sprintf("DMP_%s.tsv", model_name)))

  summary_df <- data.frame(
    model = model_name,
    metric = c("n_samples", "n_cpg", "n_fdr_lt_0.05", "n_p_lt_1e_5"),
    value = c(
      nrow(analysis_df),
      nrow(res),
      sum(res$adj.P.Val < 0.05, na.rm = TRUE),
      sum(res$P.Value < 1e-5, na.rm = TRUE)
    ),
    stringsAsFactors = FALSE
  )

  write_tsv(summary_df,
            file.path(outdir, sprintf("DMP_%s_summary.tsv", model_name)))

  top_n <- min(top_n_save, nrow(res))
  top_cpg_ids <- res$cpg_id[seq_len(top_n)]
  m_top <- m_mat2[top_cpg_ids, , drop = FALSE]

  saveRDS(m_top,
          file.path(outdir, sprintf("m_mat2_top%d_%s.rds", top_n_save, model_name)))

  write_tsv(data.frame(cpg_id = top_cpg_ids),
            file.path(outdir, sprintf("top%d_cpg_ids_%s.tsv", top_n_save, model_name)))

  list(result = res, summary = summary_df)
}

build_model_spec <- function(feature) {
  yesno_features <- c("prosthetic_valve", "streptococcus", "s_aureus", "coagulase_neg_staph", "enterococcus", "mortality_10wk")

  if (feature %in% yesno_features) {
    return(list(
      feature = feature,
      feature_type = "binary_factor",
      formula = as.formula(paste("~", paste(c(feature, "sex", "age_op", params$fraction_cols), collapse = " + "))),
      coef_name = paste0(feature, "yes"),
      question = paste0(feature, " effect adjusted for sex, age, and PBMC fractions")
    ))
  }

  if (feature == "wbc") {
    return(list(
      feature = feature,
      feature_type = "numeric",
      formula = ~ wbc + sex + age_op + CD4T + CD8T + NK + Bcell,
      coef_name = "wbc",
      question = "Raw WBC effect adjusted for sex, age, and PBMC fractions"
    ))
  }

  if (feature == "log_wbc") {
    return(list(
      feature = feature,
      feature_type = "numeric",
      formula = ~ log_wbc + sex + age_op + CD4T + CD8T + NK + Bcell,
      coef_name = "log_wbc",
      question = "Log-transformed WBC effect adjusted for sex, age, and PBMC fractions"
    ))
  }

  if (feature == "sex") {
    return(list(
      feature = feature,
      feature_type = "binary_factor",
      formula = ~ sex + age_op + CD4T + CD8T + NK + Bcell,
      coef_name = "sexm",
      question = "Sex effect adjusted for age and PBMC fractions"
    ))
  }

  if (feature == "age_op") {
    return(list(
      feature = feature,
      feature_type = "numeric",
      formula = ~ age_op + sex + CD4T + CD8T + NK + Bcell,
      coef_name = "age_op",
      question = "Age effect adjusted for sex and PBMC fractions"
    ))
  }

  stop(sprintf("No model specification defined for feature: %s", feature), call. = FALSE)
}

## =========================
## 3. Read and prepare data
## =========================
stop_if_missing(params$mval_rds, "mval_rds")
stop_if_missing(params$phenotype_file, "phenotype_file")
stop_if_missing(params$fractions_file, "fractions_file")

m_mat <- readRDS(params$mval_rds)
m_mat <- as.matrix(m_mat)
pheno <- read_table_auto(params$phenotype_file)
fractions <- read_table_auto(params$fractions_file)

assert_required_cols(pheno, c(params$pheno_sample_col, params$sex_col, params$age_col), "phenotype file")
assert_required_cols(fractions, c(params$pheno_sample_col, params$fraction_cols), "fractions file")

assert_unique(colnames(m_mat), "sample IDs in M-value matrix")
assert_unique(pheno[[params$pheno_sample_col]], "sample IDs in phenotype file")
assert_unique(fractions[[params$pheno_sample_col]], "sample IDs in fractions file")

aligned <- align_by_sample_ids(
  m_mat      = m_mat,
  pheno      = pheno,
  fractions  = fractions,
  sample_col = params$pheno_sample_col
)

m_mat <- aligned$m_mat
pheno <- aligned$pheno
fractions <- aligned$fractions

analysis_df0 <- data.frame(sample_id = pheno[[params$pheno_sample_col]], stringsAsFactors = FALSE)
analysis_df0$sex <- factor(pheno[[params$sex_col]], levels = params$sex_levels)
analysis_df0$age_op <- suppressWarnings(as.numeric(pheno[[params$age_col]]))

for (cc in params$fraction_cols) {
  analysis_df0[[cc]] <- suppressWarnings(as.numeric(fractions[[cc]]))
}

for (cc in intersect(c("prosthetic_valve", "streptococcus", "s_aureus", "coagulase_neg_staph", "enterococcus", "mortality_10wk"), colnames(pheno))) {
  analysis_df0[[cc]] <- make_yesno_factor(pheno[[cc]])
}

if ("wbc" %in% colnames(pheno)) {
  analysis_df0$wbc <- suppressWarnings(as.numeric(pheno$wbc))
  analysis_df0$log_wbc <- ifelse(is.finite(analysis_df0$wbc) & analysis_df0$wbc > 0, log(analysis_df0$wbc), NA_real_)
}
if ("group" %in% colnames(pheno)) analysis_df0$group <- pheno$group

sample_availability <- data.frame(
  feature = params$exploratory_features,
  present_in_analysis_df = params$exploratory_features %in% colnames(analysis_df0),
  stringsAsFactors = FALSE
)
write_tsv(sample_availability, file.path(params$outdir, "exploratory_sample_availability.tsv"))

## =========================
## 4. Run exploratory models
## =========================
registry_rows <- list()
summary_rows <- list()

for (feature in params$exploratory_features) {
  feature_dir <- file.path(params$outdir, feature)
  dir.create(feature_dir, recursive = TRUE, showWarnings = FALSE)

  if (!feature %in% colnames(analysis_df0)) {
    registry_rows[[length(registry_rows) + 1L]] <- data.frame(
      feature = feature,
      feature_type = NA_character_,
      formula = NA_character_,
      coef_name = NA_character_,
      question = NA_character_,
      status = "skipped_missing_feature",
      n_samples = NA_integer_,
      note = "Feature not found in phenotype file",
      stringsAsFactors = FALSE
    )
    next
  }

  spec <- build_model_spec(feature)
  required_vars <- unique(c("sample_id", all.vars(spec$formula)))
  analysis_df <- analysis_df0[complete.cases(analysis_df0[, required_vars, drop = FALSE]), , drop = FALSE]
  m_mat2 <- m_mat[, match(analysis_df$sample_id, colnames(m_mat)), drop = FALSE]

  status <- "run"
  note <- ""

  if (nrow(analysis_df) < 4) {
    status <- "skipped_too_few_samples"
    note <- "Fewer than 4 complete-case samples"
  }

  if (status == "run" && spec$feature_type == "binary_factor") {
    vv <- droplevels(analysis_df[[feature]])
    level_counts <- table(vv)

    if (length(level_counts) < 2) {
      status <- "skipped_single_level"
      note <- "Only one non-missing level after filtering"
    } else if (min(level_counts) < params$binary_min_n_per_level) {
      status <- "skipped_sparse_binary"
      note <- sprintf("At least one level has fewer than %d samples", params$binary_min_n_per_level)
    }
  }

  if (status == "run" && spec$feature_type == "numeric") {
    vv <- analysis_df[[feature]]
    if (length(unique(vv[is.finite(vv)])) < 2) {
      status <- "skipped_no_variation"
      note <- "Numeric feature has fewer than 2 unique values"
    }
  }

  if (status != "run") {
    registry_rows[[length(registry_rows) + 1L]] <- data.frame(
      feature = feature,
      feature_type = spec$feature_type,
      formula = deparse(spec$formula),
      coef_name = spec$coef_name,
      question = spec$question,
      status = status,
      n_samples = nrow(analysis_df),
      note = note,
      stringsAsFactors = FALSE
    )
    next
  }

  write_tsv(data.frame(sample_id = analysis_df$sample_id), file.path(feature_dir, sprintf("samples_used_%s.tsv", feature)))
  write_tsv(analysis_df, file.path(feature_dir, sprintf("analysis_df_used_%s.tsv", feature)))
  saveRDS(m_mat2, file.path(feature_dir, sprintf("m_mat2_used_%s.rds", feature)))

  res <- run_dmp_model(
    model_name = feature,
    formula_obj = spec$formula,
    analysis_df = analysis_df,
    m_mat2 = m_mat2,
    outdir = feature_dir,
    coef_name = spec$coef_name,
    top_n_save = params$top_n_save
  )

  feature_info <- data.frame(
    feature = feature,
    feature_type = spec$feature_type,
    formula = deparse(spec$formula),
    coef_name = spec$coef_name,
    question = spec$question,
    stringsAsFactors = FALSE
  )
  write_tsv(feature_info, file.path(feature_dir, sprintf("exploratory_model_info_%s.tsv", feature)))

  registry_rows[[length(registry_rows) + 1L]] <- data.frame(
    feature = feature,
    feature_type = spec$feature_type,
    formula = deparse(spec$formula),
    coef_name = spec$coef_name,
    question = spec$question,
    status = status,
    n_samples = nrow(analysis_df),
    note = "",
    stringsAsFactors = FALSE
  )

  summary_rows[[length(summary_rows) + 1L]] <- data.frame(
    feature = feature,
    n_samples = nrow(analysis_df),
    n_cpg = nrow(res$result),
    n_fdr_lt_0_05 = sum(res$result$adj.P.Val < 0.05, na.rm = TRUE),
    n_p_lt_1e_5 = sum(res$result$P.Value < 1e-5, na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

registry_df <- do.call(rbind, registry_rows)
write_tsv(registry_df, file.path(params$outdir, "exploratory_model_registry.tsv"))

if (length(summary_rows) > 0) {
  summary_df <- do.call(rbind, summary_rows)
  write_tsv(summary_df, file.path(params$outdir, "exploratory_model_summary.tsv"))
}

writeLines(
  capture.output(sessionInfo()),
  con = file.path(params$outdir, "sessionInfo_exploratory.txt")
)

cat("Done. Exploratory DMP outputs written to: ", params$outdir, "\n", sep = "")
