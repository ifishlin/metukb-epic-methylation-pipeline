## Utilities for config-driven feature preparation and main-model generation.

read_analysis_config <- function(config_file) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("Package 'yaml' is required to read analysis_config.yml.", call. = FALSE)
  }
  yaml::yaml.load_file(config_file)
}

as_break <- function(x) {
  if (identical(x, "-Inf") || identical(x, "-inf")) return(-Inf)
  if (identical(x, "Inf") || identical(x, "inf")) return(Inf)
  as.numeric(x)
}

config_to_binary01 <- function(x) {
  if (is.factor(x)) x <- as.character(x)
  if (is.character(x)) {
    x <- trimws(tolower(x))
    return(ifelse(x %in% c("1", "yes", "y", "true", "positive", "pos"), 1L, 0L))
  }
  ifelse(is.na(x), NA_integer_, ifelse(as.numeric(x) == 1, 1L, 0L))
}

apply_config_feature_specs <- function(df, cfg) {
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

apply_config_derived_features <- function(df, cfg) {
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
      if (!identical(spec$operator, "<")) {
        stop(sprintf("Unsupported threshold operator for %s: %s", nm, spec$operator), call. = FALSE)
      }
      val <- ifelse(is.na(x), NA_character_, ifelse(x < spec$cutoff, labels[[1]], labels[[2]]))
      df[[nm]] <- factor(val, levels = unlist(spec$levels, use.names = FALSE))
    }

    if (identical(spec$type, "any_positive")) {
      sources <- unlist(spec$sources, use.names = FALSE)
      if (!all(sources %in% colnames(df))) next
      mat <- do.call(cbind, lapply(sources, function(src) config_to_binary01(df[[src]])))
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
        mat <- do.call(cbind, lapply(sources, function(src) config_to_binary01(df[[src]])))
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

generate_main_model_registry <- function(cfg) {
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
        question = sprintf("Config-generated %s model with %s", block$name, paste(selected, collapse = ", ")),
        stringsAsFactors = FALSE
      )
    }
  }

  do.call(rbind, rows)
}

validate_generated_models <- function(model_registry, analysis_df) {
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
