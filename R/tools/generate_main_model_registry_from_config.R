#!/usr/bin/env Rscript

## Preview helper for config-driven main-model generation.
## This script is not called by the pipeline runner yet.

suppressPackageStartupMessages({
  library(data.table)
  library(yaml)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  path <- sub(file_arg, "", args[grep(file_arg, args)])
  if (length(path) > 0) {
    return(normalizePath(dirname(path[1]), winslash = "/", mustWork = FALSE))
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

project_root <- normalizePath(file.path(get_script_dir(), "..", ".."), winslash = "/", mustWork = FALSE)

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  hit <- match(flag, args)
  if (is.na(hit) || hit == length(args)) return(default)
  args[[hit + 1]]
}

config_file <- get_arg("--config", file.path(project_root, "config", "analysis_config.yml"))
outdir <- get_arg("--outdir", file.path(project_root, "03_derived", "model_generation_preview"))

read_tsv <- function(file) {
  fread(file, sep = "\t", header = TRUE, data.table = FALSE)
}

write_tsv <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  write.table(x, file = file, sep = "\t", quote = FALSE, row.names = FALSE)
}

to_binary01 <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  if (is.character(x)) {
    x <- trimws(tolower(x))
    return(ifelse(x %in% c("1", "yes", "y", "true", "positive", "pos"), 1L, 0L))
  }
  ifelse(is.na(x), NA_integer_, ifelse(as.numeric(x) == 1, 1L, 0L))
}

as_break <- function(x) {
  if (identical(x, "-Inf") || identical(x, "-inf")) return(-Inf)
  if (identical(x, "Inf") || identical(x, "inf")) return(Inf)
  as.numeric(x)
}

apply_feature_specs <- function(df, cfg) {
  features <- cfg$features
  for (nm in names(features)) {
    spec <- features[[nm]]
    if (!nm %in% colnames(df)) next

    if (spec$type %in% c("categorical", "binary")) {
      levels <- unlist(spec$levels, use.names = FALSE)
      labels <- unlist(spec$labels, use.names = FALSE)
      if (length(labels) == length(levels)) {
        df[[nm]] <- factor(df[[nm]], levels = levels, labels = labels)
      } else {
        df[[nm]] <- factor(df[[nm]], levels = levels)
      }
      if (!is.null(spec$reference) && spec$reference %in% levels(df[[nm]])) {
        df[[nm]] <- relevel(df[[nm]], ref = spec$reference)
      }
    } else if (spec$type == "numeric") {
      df[[nm]] <- suppressWarnings(as.numeric(df[[nm]]))
    }
  }
  df
}

apply_derived_features <- function(df, cfg) {
  derived <- cfg$derived_features
  for (nm in names(derived)) {
    spec <- derived[[nm]]

    if (identical(spec$type, "transform")) {
      if (!spec$source %in% colnames(df)) next
      if (identical(spec$transform, "log1p")) {
        df[[nm]] <- log1p(suppressWarnings(as.numeric(df[[spec$source]])))
      }
    }

    if (identical(spec$type, "cut")) {
      if (!spec$source %in% colnames(df)) next
      breaks <- vapply(spec$breaks, as_break, numeric(1))
      labels <- unlist(spec$labels, use.names = FALSE)
      df[[nm]] <- cut(
        suppressWarnings(as.numeric(df[[spec$source]])),
        breaks = breaks,
        labels = labels,
        right = TRUE,
        include.lowest = FALSE
      )
      if (!is.null(spec$levels)) {
        df[[nm]] <- factor(df[[nm]], levels = unlist(spec$levels, use.names = FALSE))
      }
    }

    if (identical(spec$type, "threshold")) {
      if (!spec$source %in% colnames(df)) next
      x <- suppressWarnings(as.numeric(df[[spec$source]]))
      labels <- unlist(spec$labels, use.names = FALSE)
      if (identical(spec$operator, "<")) {
        val <- ifelse(is.na(x), NA_character_, ifelse(x < spec$cutoff, labels[[1]], labels[[2]]))
      } else {
        stop(sprintf("Unsupported threshold operator for %s: %s", nm, spec$operator), call. = FALSE)
      }
      df[[nm]] <- factor(val, levels = unlist(spec$levels, use.names = FALSE))
    }

    if (identical(spec$type, "any_positive")) {
      sources <- unlist(spec$sources, use.names = FALSE)
      if (!all(sources %in% colnames(df))) next
      mat <- do.call(cbind, lapply(sources, function(src) to_binary01(df[[src]])))
      labels <- unlist(spec$labels, use.names = FALSE)
      val <- ifelse(rowSums(mat == 1L, na.rm = TRUE) > 0, labels[[2]], labels[[1]])
      df[[nm]] <- factor(val, levels = unlist(spec$levels, use.names = FALSE))
    }

    if (identical(spec$type, "priority_group")) {
      priority <- unlist(spec$priority, use.names = FALSE)
      val <- rep(spec$default, nrow(df))
      for (grp in rev(priority)) {
        sources <- unlist(spec$groups[[grp]]$any_positive, use.names = FALSE)
        if (!all(sources %in% colnames(df))) next
        mat <- do.call(cbind, lapply(sources, function(src) to_binary01(df[[src]])))
        val[rowSums(mat == 1L, na.rm = TRUE) > 0] <- grp
      }
      df[[nm]] <- factor(val, levels = unlist(spec$levels, use.names = FALSE))
    }
  }
  df
}

family_features <- function(cfg, family_name, policy) {
  fam <- cfg$feature_families[[family_name]]
  if (is.null(fam)) stop(sprintf("Unknown feature family: %s", family_name), call. = FALSE)
  if (identical(policy, "preferred_only")) return(fam$preferred)
  if (identical(policy, "both")) return(c(fam$preferred, unlist(fam$alternatives, use.names = FALSE)))
  if (identical(policy, "sensitivity_only")) return(character(0))
  stop(sprintf("Unsupported main_policy for %s: %s", family_name, policy), call. = FALSE)
}

expand_grid_list <- function(x) {
  if (length(x) == 0) return(list(character(0)))
  grid <- expand.grid(x, stringsAsFactors = FALSE, KEEP.OUT.ATTRS = FALSE)
  lapply(seq_len(nrow(grid)), function(i) as.character(grid[i, ]))
}

generate_main_models <- function(cfg) {
  gen <- cfg$main_models$generation
  policies <- gen$family_policies
  rows <- list()

  for (block in gen$blocks) {
    families <- unlist(block$include_families, use.names = FALSE)
    choices <- lapply(families, function(fam) family_features(cfg, fam, policies[[fam]]))
    names(choices) <- families
    choices <- choices[lengths(choices) > 0]

    for (selected in expand_grid_list(choices)) {
      fraction_covariates <- if (isTRUE(gen$include_fraction_covariates)) {
        unlist(cfg$fractions$covariates, use.names = FALSE)
      } else {
        character(0)
      }
      covariates <- unique(c(unlist(gen$base_covariates, use.names = FALSE), selected, fraction_covariates))
      terms <- unique(c(gen$exposure, covariates))
      formula <- paste("~", paste(terms, collapse = " + "))
      selected_suffix <- paste(selected, collapse = "_")
      model_name <- paste(c(block$name, selected_suffix), collapse = "_")
      preferred_selected <- all(vapply(names(choices), function(fam) {
        cfg$feature_families[[fam]]$preferred %in% selected
      }, logical(1)))
      role <- if (identical(block$name, "core") && preferred_selected) {
        gen$baseline_role
      } else {
        gen$role_default
      }
      rows[[length(rows) + 1L]] <- data.frame(
        model_name = model_name,
        role = role,
        block = block$name,
        exposure = gen$exposure,
        selected_features = paste(selected, collapse = ","),
        covariates = paste(covariates, collapse = ","),
        coefficient = gen$coefficient,
        formula = formula,
        stringsAsFactors = FALSE
      )
    }
  }

  do.call(rbind, rows)
}

validate_models <- function(model_registry, analysis_df) {
  do.call(rbind, lapply(seq_len(nrow(model_registry)), function(i) {
    row <- model_registry[i, , drop = FALSE]
    terms <- all.vars(as.formula(row$formula))
    missing <- setdiff(terms, colnames(analysis_df))

    status <- "run"
    reason <- ""
    n_samples <- NA_integer_
    design_rank <- NA_integer_
    design_ncol <- NA_integer_
    coefficient_present <- FALSE

    if (length(missing) > 0) {
      status <- "skip"
      reason <- paste("missing feature:", paste(missing, collapse = ","))
    } else {
      complete <- complete.cases(analysis_df[, terms, drop = FALSE])
      n_samples <- sum(complete)
      mm <- tryCatch(
        model.matrix(as.formula(row$formula), data = analysis_df[complete, , drop = FALSE]),
        error = function(e) e
      )
      if (inherits(mm, "error")) {
        status <- "skip"
        reason <- paste("model.matrix error:", conditionMessage(mm))
      } else {
        design_rank <- qr(mm)$rank
        design_ncol <- ncol(mm)
        coefficient_present <- row$coefficient %in% colnames(mm)
        if (design_rank < design_ncol) {
          status <- "skip"
          reason <- "non-full-rank design"
        } else if (!coefficient_present) {
          status <- "skip"
          reason <- paste("coefficient not present:", row$coefficient)
        }
      }
    }

    data.frame(
      model_name = row$model_name,
      status = status,
      reason = reason,
      n_samples = n_samples,
      design_rank = design_rank,
      design_ncol = design_ncol,
      coefficient_present = coefficient_present,
      stringsAsFactors = FALSE
    )
  }))
}

cfg <- yaml.load_file(config_file)
pheno <- read_tsv(file.path(project_root, cfg$metadata$phenotype_file))
fractions <- read_tsv(file.path(project_root, cfg$fractions$source))

sample_col <- cfg$metadata$sample_id_col
analysis_df <- merge(pheno, fractions, by = sample_col, all = FALSE, sort = FALSE)
analysis_df <- apply_feature_specs(analysis_df, cfg)
analysis_df <- apply_derived_features(analysis_df, cfg)

registry <- generate_main_models(cfg)
validation <- validate_models(registry, analysis_df)
registry_checked <- merge(registry, validation, by = "model_name", all.x = TRUE, sort = FALSE)
skipped <- registry_checked[registry_checked$status != "run", , drop = FALSE]

write_tsv(registry_checked, file.path(outdir, "generated_main_model_registry.tsv"))
write_tsv(skipped, file.path(outdir, "skipped_main_models.tsv"))

cat("Config: ", config_file, "\n", sep = "")
cat("Output: ", outdir, "\n", sep = "")
cat("Generated models: ", nrow(registry_checked), "\n", sep = "")
cat("Runnable models: ", sum(registry_checked$status == "run"), "\n", sep = "")
cat("Skipped models: ", nrow(skipped), "\n", sep = "")
print(registry_checked[, c("model_name", "status", "reason", "formula")], row.names = FALSE)
