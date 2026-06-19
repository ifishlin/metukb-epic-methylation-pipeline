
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
## Run config-generated DMP candidate main models
## Extended version:
##   1. build derived phenotype features for age, WBC, and pathogen grouping
##   2. generate and run candidate main models for the group effect from config
##   3. keep the configured clean baseline model as the baseline alias
##   4. temporarily disable the previous sensitivity-model block
##   5. save generated candidate-model outputs and comparison tables
##   6. add downstream interpretation outputs for the baseline main model:
##      - annotated DMP tables
##      - top-hit gene summaries
##      - optional GO / KEGG enrichment (if missMethyl is available)
##      - optional region-level candidate summary from nearby top CpGs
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
  analysis_config_file = file.path(project_root, "config", "analysis_config.yml"),

  main_outdir        = dirs$dmp_main_dir,
  methylation_dir    = dirs$methylation_dir,

  pheno_sample_col = "sample_id",
  group_col        = "group",
  sex_col          = "sex",
  age_col          = "age_op",
  prosthetic_col   = "prosthetic_valve",
  wbc_col          = "wbc",
  streptococcus_col = "streptococcus",
  s_aureus_col = "s_aureus",
  coagulase_neg_staph_col = "coagulase_neg_staph",
  enterococcus_col = "enterococcus",

  fraction_cols    = c("CD4T", "CD8T", "NK", "Bcell"),

  group_levels      = c(2, 1),
  group_labels      = c("other", "endo"),
  sex_levels        = c("w", "m"),
  prosthetic_levels = c(0, 1),
  prosthetic_labels = c("no", "yes"),

  top_n_save       = 100,
  formal_coef_name = "groupendo",

  ## downstream interpretation settings
  top_hit_p_cutoff      = 1e-5,
  enrichment_fallback_top_n = 200,
  candidate_region_p    = 1e-5,
  candidate_region_gap  = 1000,
  candidate_region_min_cpg = 3,

  dmr_lambda = 1000,
  dmr_C = 2,
  dmr_min_cpgs = 2,
  dmr_genome = "hg38",
  dmr_epicv2_filter = "mean"
)

analysis_config <- read_analysis_config(params$analysis_config_file)
if (!isTRUE(analysis_config$main_models$generation$enabled)) {
  stop("main_models.generation.enabled must be true for this config-driven script.", call. = FALSE)
}
params$pheno_sample_col <- cfg_get(analysis_config, c("metadata", "sample_id_col"), params$pheno_sample_col)
params$group_col <- cfg_get(analysis_config, c("main_models", "generation", "exposure"), params$group_col)
params$sex_col <- cfg_get(analysis_config, c("features", "sex", "source_column"), params$sex_col)
params$age_col <- cfg_get(analysis_config, c("features", "age_op", "source_column"), params$age_col)
params$group_levels <- cfg_vec(analysis_config, c("features", "group", "levels"), params$group_levels)
params$group_labels <- cfg_vec(analysis_config, c("features", "group", "labels"), params$group_labels)
params$sex_levels <- cfg_vec(analysis_config, c("features", "sex", "levels"), params$sex_levels)
params$prosthetic_levels <- cfg_vec(analysis_config, c("features", "prosthetic_valve", "levels"), params$prosthetic_levels)
params$prosthetic_labels <- cfg_vec(analysis_config, c("features", "prosthetic_valve", "labels"), params$prosthetic_labels)
params$formal_coef_name <- analysis_config$main_models$generation$coefficient
params$fraction_cols <- unlist(analysis_config$fractions$covariates, use.names = FALSE)
params$top_n_save <- cfg_int(analysis_config, c("dmp", "top_n_save"), params$top_n_save)
params$top_hit_p_cutoff <- cfg_num(analysis_config, c("dmp", "top_hit_p_cutoff"), params$top_hit_p_cutoff)
params$enrichment_fallback_top_n <- cfg_int(analysis_config, c("dmp", "enrichment_fallback_top_n"), params$enrichment_fallback_top_n)
params$candidate_region_p <- cfg_num(analysis_config, c("candidate_regions", "p_cutoff"), params$candidate_region_p)
params$candidate_region_gap <- cfg_num(analysis_config, c("candidate_regions", "max_gap"), params$candidate_region_gap)
params$candidate_region_min_cpg <- cfg_int(analysis_config, c("candidate_regions", "min_cpg"), params$candidate_region_min_cpg)
params$dmr_lambda <- cfg_num(analysis_config, c("dmr", "lambda"), params$dmr_lambda)
params$dmr_C <- cfg_num(analysis_config, c("dmr", "C"), params$dmr_C)
params$dmr_min_cpgs <- cfg_int(analysis_config, c("dmr", "min_cpgs"), params$dmr_min_cpgs)
params$dmr_genome <- cfg_get(analysis_config, c("dmr", "genome"), params$dmr_genome)
params$dmr_epicv2_filter <- cfg_get(analysis_config, c("dmr", "epicv2_filter"), params$dmr_epicv2_filter)

dir.create(params$main_outdir, recursive = TRUE, showWarnings = FALSE)

main_dirs <- list(
  tables = file.path(params$main_outdir, "tables"),
  rds = file.path(params$main_outdir, "rds"),
  downstream = file.path(params$main_outdir, "downstream"),
  annotation = file.path(params$main_outdir, "downstream", "annotation"),
  gene_summary = file.path(params$main_outdir, "downstream", "gene_summary"),
  enrichment = file.path(params$main_outdir, "downstream", "enrichment"),
  region_candidates = file.path(params$main_outdir, "downstream", "region_candidates"),
  dmr = file.path(params$main_outdir, "downstream", "dmr"),
  candidate_models = file.path(params$main_outdir, "candidate_models"),
  candidate_comparison = file.path(params$main_outdir, "candidate_models", "comparison")
)

invisible(lapply(main_dirs, function(d) dir.create(d, recursive = TRUE, showWarnings = FALSE)))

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

safe_wilcox <- function(formula, data, exact = FALSE) {
  tryCatch(
    wilcox.test(formula, data = data, exact = exact),
    error = function(e) e
  )
}

safe_wilcox_p <- function(formula, data, exact = FALSE) {
  obj <- safe_wilcox(formula, data = data, exact = exact)
  if (inherits(obj, "error")) return(NA_real_)
  obj$p.value
}

safe_fisher_p <- function(group, feature) {
  tab <- table(group, feature, useNA = "no")
  if (length(dim(tab)) != 2L || any(dim(tab) < 2L)) return(NA_real_)
  tryCatch(fisher.test(tab)$p.value, error = function(e) NA_real_)
}

to_binary01 <- function(x) {
  x_chr <- trimws(as.character(x))
  x_num <- suppressWarnings(as.numeric(x_chr))
  out <- ifelse(!is.na(x_num), x_num == 1, tolower(x_chr) %in% c("1", "yes", "y", "true", "positive", "pos"))
  out[is.na(out)] <- FALSE
  as.integer(out)
}

make_group_count_table <- function(group, feature) {
  tab <- as.data.frame.matrix(table(group, feature, useNA = "ifany"))
  tab$group <- rownames(tab)
  tab <- tab[, c("group", setdiff(colnames(tab), "group")), drop = FALSE]
  rownames(tab) <- NULL
  tab
}

cramers_v <- function(group, feature) {
  tab <- table(group, feature, useNA = "no")
  if (length(dim(tab)) != 2L || any(dim(tab) < 2L)) return(NA_real_)
  chi <- suppressWarnings(chisq.test(tab, correct = FALSE))
  n <- sum(tab)
  k <- min(nrow(tab), ncol(tab))
  if (n == 0 || k <= 1) return(NA_real_)
  sqrt(as.numeric(chi$statistic) / (n * (k - 1)))
}

max_group_level_skew <- function(group, feature) {
  tab <- table(group, feature, useNA = "no")
  if (length(dim(tab)) != 2L || any(dim(tab) < 2L)) return(NA_real_)
  props <- prop.table(tab, margin = 2)
  max(props, na.rm = TRUE)
}

min_group_level_count <- function(group, feature) {
  tab <- table(group, feature, useNA = "no")
  if (length(dim(tab)) != 2L || any(dim(tab) < 2L)) return(NA_integer_)
  min(tab)
}

imbalance_concern <- function(p_value, min_cell, max_skew) {
  if ((!is.na(p_value) && p_value < 0.05) &&
      ((!is.na(max_skew) && max_skew >= 0.85) || (!is.na(min_cell) && min_cell <= 3L))) {
    return("high")
  }
  if ((!is.na(p_value) && p_value < 0.10) ||
      (!is.na(max_skew) && max_skew >= 0.80) ||
      (!is.na(min_cell) && min_cell <= 2L)) {
    return("moderate")
  }
  "low"
}

safe_condition_number <- function(mm) {
  if (ncol(mm) < 2L) return(NA_real_)
  kappa(mm, exact = TRUE)
}

safe_vif_table <- function(mm, model_name) {
  if ("(Intercept)" %in% colnames(mm)) {
    mm <- mm[, setdiff(colnames(mm), "(Intercept)"), drop = FALSE]
  }
  if (ncol(mm) < 2L) {
    return(data.frame(model = model_name, term = colnames(mm), vif = NA_real_, stringsAsFactors = FALSE))
  }
  rows <- lapply(colnames(mm), function(term) {
    y <- mm[, term]
    x <- mm[, setdiff(colnames(mm), term), drop = FALSE]
    fit <- tryCatch(lm.fit(cbind(1, x), y), error = function(e) NULL)
    if (is.null(fit)) {
      vif <- NA_real_
    } else {
      rss <- sum(fit$residuals^2)
      tss <- sum((y - mean(y))^2)
      r2 <- ifelse(tss == 0, NA_real_, 1 - rss / tss)
      vif <- ifelse(is.na(r2) || r2 >= 1, Inf, 1 / (1 - r2))
    }
    data.frame(model = model_name, term = term, vif = vif, stringsAsFactors = FALSE)
  })
  do.call(rbind, rows)
}

write_tsv <- function(x, file, row.names = FALSE, col.names = TRUE) {
  write.table(x, file = file, sep = "\t", quote = FALSE,
              row.names = row.names, col.names = col.names)
}

normalize_cpg_id <- function(x) {
  sub("_.*$", "", x)
}

safe_first_nonempty <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return(NA_character_)
  x[1]
}

collapse_gene_symbols <- function(x) {
  x <- as.character(x)
  x <- x[!is.na(x) & x != ""]
  if (length(x) == 0) return(NA_character_)
  unique(unlist(strsplit(x, ";", fixed = TRUE)))
}

get_epicv2_annotation <- function() {
  if (!requireNamespace("minfi", quietly = TRUE) ||
      !requireNamespace("IlluminaHumanMethylationEPICv2anno.20a1.hg38", quietly = TRUE)) {
    return(NULL)
  }

  suppressPackageStartupMessages({
    library(minfi)
    library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
  })

  ann <- getAnnotation(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
  ann_df <- as.data.frame(ann, stringsAsFactors = FALSE)
  ann_df$cpg_id <- rownames(ann_df)
  ann_df$cpg_prefix <- normalize_cpg_id(ann_df$cpg_id)

  keep_cols <- intersect(
    c("cpg_id", "cpg_prefix", "Name", "chr", "pos", "strand",
      "UCSC_RefGene_Name", "UCSC_RefGene_Group", "Relation_to_Island",
      "Islands_Name", "Enhancers", "Regulatory_Feature_Name",
      "Regulatory_Feature_Group", "DNase_Hypersensitivity_NAME",
      "Phantom", "HMM_Island"),
    colnames(ann_df)
  )

  ann_df <- ann_df[, keep_cols, drop = FALSE]
  ann_df <- ann_df[!duplicated(ann_df$cpg_prefix), , drop = FALSE]
  ann_df
}

annotate_dmp_table <- function(dmp_df, ann_df) {
  dmp_df$cpg_prefix <- normalize_cpg_id(dmp_df$cpg_id)
  merge(dmp_df, ann_df, by = "cpg_prefix", all.x = TRUE, sort = FALSE)
}

build_top_gene_summary <- function(annotated_df, hit_name = "top_hits") {
  gene_map <- lapply(annotated_df$UCSC_RefGene_Name, collapse_gene_symbols)
  gene_map <- unique(unlist(gene_map))
  gene_map <- gene_map[!is.na(gene_map) & gene_map != ""]

  if (length(gene_map) == 0) {
    return(data.frame(
      hit_set = hit_name,
      n_cpg = nrow(annotated_df),
      n_unique_genes = 0,
      top_genes = NA_character_,
      stringsAsFactors = FALSE
    ))
  }

  gene_tab <- sort(table(gene_map), decreasing = TRUE)
  data.frame(
    gene = names(gene_tab),
    n_cpg = as.integer(gene_tab),
    hit_set = hit_name,
    stringsAsFactors = FALSE
  )
}

run_missmethyl_enrichment <- function(sig_cpg, all_cpg, collection = c("GO", "KEGG")) {
  collection <- match.arg(collection)

  if (!requireNamespace("missMethyl", quietly = TRUE)) {
    stop("Package 'missMethyl' is not available.", call. = FALSE)
  }
  if (!requireNamespace("IlluminaHumanMethylationEPICanno.ilm10b4.hg19", quietly = TRUE)) {
    stop(
      paste0(
        "Package 'IlluminaHumanMethylationEPICanno.ilm10b4.hg19' is required for missMethyl::gometh(array.type = 'EPIC'). ",
        "Please install it with BiocManager::install('IlluminaHumanMethylationEPICanno.ilm10b4.hg19')."
      ),
      call. = FALSE
    )
  }
  suppressPackageStartupMessages(library(IlluminaHumanMethylationEPICanno.ilm10b4.hg19))

  sig_cpg <- unique(normalize_cpg_id(sig_cpg))
  all_cpg <- unique(normalize_cpg_id(all_cpg))
  sig_cpg <- intersect(sig_cpg, all_cpg)

  if (length(sig_cpg) == 0) {
    stop("No significant CpGs remain after prefix-normalization.", call. = FALSE)
  }

  if (collection == "GO") {
    missMethyl::gometh(sig.cpg = sig_cpg, all.cpg = all_cpg, array.type = "EPIC")
  } else {
    missMethyl::gometh(sig.cpg = sig_cpg, all.cpg = all_cpg, array.type = "EPIC", collection = "KEGG")
  }
}


run_missmethyl_with_fallback <- function(result_df, p_cutoff, fallback_top_n, collection = c("GO", "KEGG")) {
  collection <- match.arg(collection)

  result_df <- result_df[order(result_df$P.Value, decreasing = FALSE), , drop = FALSE]
  primary_sig <- result_df$cpg_id[result_df$P.Value < p_cutoff]
  fallback_sig <- head(result_df$cpg_id, fallback_top_n)

  primary_try <- tryCatch(
    run_missmethyl_enrichment(sig_cpg = primary_sig, all_cpg = result_df$cpg_id, collection = collection),
    error = function(e) e
  )

  if (!inherits(primary_try, "error")) {
    primary_df <- as.data.frame(primary_try, stringsAsFactors = FALSE)
    if (nrow(primary_df) > 0) {
      primary_df$analysis_mode <- "primary_p_lt_cutoff"
      return(list(df = primary_df, mode = "primary_p_lt_cutoff", note = paste0(collection, " enrichment used CpGs with P < ", p_cutoff, ".")))
    }
  }

  fallback_try <- tryCatch(
    run_missmethyl_enrichment(sig_cpg = fallback_sig, all_cpg = result_df$cpg_id, collection = collection),
    error = function(e) e
  )

  if (!inherits(fallback_try, "error")) {
    fallback_df <- as.data.frame(fallback_try, stringsAsFactors = FALSE)
    if (nrow(fallback_df) > 0) {
      fallback_df$analysis_mode <- paste0("exploratory_top", fallback_top_n)
      return(list(df = fallback_df, mode = paste0("exploratory_top", fallback_top_n), note = paste0(collection, " enrichment fallback used top ", fallback_top_n, " CpGs by P value because the primary set was empty/uninformative.")))
    }
  }

  primary_msg <- if (inherits(primary_try, "error")) conditionMessage(primary_try) else "primary result had zero rows"
  fallback_msg <- if (inherits(fallback_try, "error")) conditionMessage(fallback_try) else "fallback result had zero rows"
  stop(
    paste0(
      collection, " enrichment failed in both modes. Primary: ", primary_msg,
      "; Fallback: ", fallback_msg
    ),
    call. = FALSE
  )
}

build_candidate_regions <- function(annotated_df, p_cutoff = 1e-5, max_gap = 1000, min_cpg = 3) {
  x <- annotated_df[!is.na(annotated_df$chr) & !is.na(annotated_df$pos) & annotated_df$P.Value < p_cutoff, , drop = FALSE]
  if (nrow(x) == 0) return(data.frame())

  x <- x[order(x$chr, x$pos), , drop = FALSE]

  region_id <- integer(nrow(x))
  rid <- 1L
  region_id[1] <- rid

  if (nrow(x) > 1) {
    for (i in 2:nrow(x)) {
      same_chr <- identical(as.character(x$chr[i]), as.character(x$chr[i - 1]))
      close_enough <- isTRUE((x$pos[i] - x$pos[i - 1]) <= max_gap)
      if (!(same_chr && close_enough)) rid <- rid + 1L
      region_id[i] <- rid
    }
  }

  x$region_id <- region_id

  region_df <- do.call(
    rbind,
    lapply(split(x, x$region_id), function(df) {
      if (nrow(df) < min_cpg) return(NULL)
      genes <- unique(unlist(lapply(df$UCSC_RefGene_Name, collapse_gene_symbols)))
      genes <- genes[!is.na(genes) & genes != ""]
      data.frame(
        chr = safe_first_nonempty(df$chr),
        start = min(df$pos, na.rm = TRUE),
        end = max(df$pos, na.rm = TRUE),
        width = max(df$pos, na.rm = TRUE) - min(df$pos, na.rm = TRUE) + 1L,
        n_cpg = nrow(df),
        min_p = min(df$P.Value, na.rm = TRUE),
        mean_logFC = mean(df$logFC, na.rm = TRUE),
        mean_abs_logFC = mean(abs(df$logFC), na.rm = TRUE),
        genes = if (length(genes) == 0) NA_character_ else paste(genes, collapse = ";"),
        cpg_ids = paste(df$cpg_id, collapse = ";"),
        stringsAsFactors = FALSE
      )
    })
  )

  if (is.null(region_df)) region_df <- data.frame()
  region_df
}



run_formal_dmrcate <- function(m_mat2, design, coef_name, main_dirs, params) {
  if (!requireNamespace("DMRcate", quietly = TRUE)) {
    stop("Package 'DMRcate' is not available.", call. = FALSE)
  }
  if (!requireNamespace("GenomicRanges", quietly = TRUE) ||
      !requireNamespace("S4Vectors", quietly = TRUE)) {
    stop("Packages 'GenomicRanges' and 'S4Vectors' are required for DMR output processing.", call. = FALSE)
  }

  coef_idx <- match(coef_name, colnames(design))
  if (is.na(coef_idx)) {
    stop(sprintf("Coefficient '%s' not found in design matrix.", coef_name), call. = FALSE)
  }

  cpg_annot <- DMRcate::cpg.annotate(
    datatype = "array",
    object = m_mat2,
    what = "M",
    arraytype = "EPICv2",
    analysis.type = "differential",
    design = design,
    coef = coef_idx,
    epicv2Filter = params$dmr_epicv2_filter
  )

  dmr_res <- DMRcate::dmrcate(
    object = cpg_annot,
    lambda = params$dmr_lambda,
    C = params$dmr_C,
    min.cpgs = params$dmr_min_cpgs
  )

  dmr_ranges <- DMRcate::extractRanges(dmr_res, genome = params$dmr_genome)
  dmr_df <- as.data.frame(dmr_ranges)

  if (nrow(dmr_df) > 0) {
    ann_ranges <- methods::slot(cpg_annot, "ranges")
    hits <- GenomicRanges::findOverlaps(dmr_ranges, ann_ranges)
    hit_map <- split(names(ann_ranges)[S4Vectors::subjectHits(hits)], S4Vectors::queryHits(hits))
    dmr_df$cpg_ids <- ""
    dmr_df$cpg_ids[as.integer(names(hit_map))] <- vapply(hit_map, paste, collapse = ";", FUN.VALUE = character(1))
  }

  saveRDS(cpg_annot, file.path(main_dirs$dmr, "DMRcate_cpg_annotated_main.rds"))
  saveRDS(dmr_res, file.path(main_dirs$dmr, "DMRcate_dmrcate_main.rds"))
  saveRDS(dmr_ranges, file.path(main_dirs$dmr, "DMR_main_ranges.rds"))
  write_tsv(dmr_df, file.path(main_dirs$dmr, "DMR_main.tsv"))

  dmr_summary <- data.frame(
    metric = c("n_dmrs", "lambda", "C", "min_cpgs"),
    value = c(nrow(dmr_df), params$dmr_lambda, params$dmr_C, params$dmr_min_cpgs),
    stringsAsFactors = FALSE
  )
  write_tsv(dmr_summary, file.path(main_dirs$dmr, "DMR_main_summary.tsv"))

  list(cpg_annot = cpg_annot, dmr_res = dmr_res, dmr_ranges = dmr_ranges, dmr_df = dmr_df)
}

run_dmp_model <- function(model_name, formula_obj, analysis_df, m_mat2, outdir,
                          coef_name = "groupendo", top_n_save = 100) {
  design <- model.matrix(formula_obj, data = analysis_df)

  fit <- lmFit(m_mat2, design)
  fit <- eBayes(fit, robust = TRUE)

  if (!coef_name %in% colnames(coef(fit))) {
    stop(sprintf("Coefficient '%s' was not found for model '%s'.",
                 coef_name, model_name), call. = FALSE)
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

  list(
    model_name = model_name,
    formula = deparse(formula_obj),
    design = design,
    result = res,
    summary = summary_df
  )
}

calc_pair_metrics <- function(tab, model_a, model_b, top_n = 100) {
  logFC_a <- paste0("logFC_", model_a)
  logFC_b <- paste0("logFC_", model_b)
  p_a     <- paste0("P_", model_a)
  p_b     <- paste0("P_", model_b)
  rank_a  <- paste0("rank_", model_a)
  rank_b  <- paste0("rank_", model_b)

  data.frame(
    comparison = paste0(model_a, "_vs_", model_b),
    cor_logFC = suppressWarnings(cor(tab[[logFC_a]], tab[[logFC_b]], use = "pairwise.complete.obs")),
    same_sign = mean(sign(tab[[logFC_a]]) == sign(tab[[logFC_b]]), na.rm = TRUE),
    top100_overlap = length(intersect(tab$cpg_id[tab[[rank_a]] <= top_n], tab$cpg_id[tab[[rank_b]] <= top_n])),
    mean_P_b_gt_a = mean(tab[[p_b]] > tab[[p_a]], na.rm = TRUE),
    stringsAsFactors = FALSE
  )
}

run_main_downstream <- function(main_result, analysis_df, m_mat2, main_dirs, params) {
  status_rows <- list()

  dmr_obj <- tryCatch(
    run_formal_dmrcate(
      m_mat2 = m_mat2,
      design = main_result$design,
      coef_name = params$formal_coef_name,
      main_dirs = main_dirs,
      params = params
    ),
    error = function(e) e
  )

  if (!inherits(dmr_obj, "error")) {
    status_rows[[length(status_rows) + 1L]] <- data.frame(
      step = "dmrcate",
      status = "done",
      note = sprintf("Formal DMR analysis completed with DMRcate; %d DMRs were reported.",
                     nrow(dmr_obj$dmr_df)),
      stringsAsFactors = FALSE
    )
  } else {
    status_rows[[length(status_rows) + 1L]] <- data.frame(
      step = "dmrcate",
      status = "skipped",
      note = paste("Formal DMR analysis not generated:", conditionMessage(dmr_obj)),
      stringsAsFactors = FALSE
    )
  }

  ann_df <- tryCatch(
    get_epicv2_annotation(),
    error = function(e) e
  )

  if (inherits(ann_df, "error") || is.null(ann_df)) {
    status_rows[[length(status_rows) + 1L]] <- data.frame(
      step = "annotation",
      status = "skipped",
      note = "EPICv2 annotation packages were not available; annotated outputs were not generated.",
      stringsAsFactors = FALSE
    )
    ann_df <- NULL
  } else {
    main_annot <- annotate_dmp_table(main_result$result, ann_df)

    write_tsv(main_annot, file.path(main_dirs$annotation, "DMP_main_annotated.tsv"))

    top_hits <- main_annot[main_annot$P.Value < params$top_hit_p_cutoff, , drop = FALSE]
    write_tsv(top_hits, file.path(main_dirs$annotation, "DMP_main_top_hits_annotated.tsv"))

    top100_hits <- main_annot[seq_len(min(100, nrow(main_annot))), , drop = FALSE]
    write_tsv(top100_hits, file.path(main_dirs$annotation, "DMP_main_top100_annotated.tsv"))

    gene_top_hits <- build_top_gene_summary(top_hits, hit_name = "P_lt_1e_5")
    if (nrow(gene_top_hits) > 1 || !"n_unique_genes" %in% colnames(gene_top_hits)) {
      write_tsv(gene_top_hits, file.path(main_dirs$gene_summary, "gene_summary_top_hits.tsv"))
    }

    gene_top100 <- build_top_gene_summary(top100_hits, hit_name = "top100")
    if (nrow(gene_top100) > 1 || !"n_unique_genes" %in% colnames(gene_top100)) {
      write_tsv(gene_top100, file.path(main_dirs$gene_summary, "gene_summary_top100.tsv"))
    }

    region_tbl <- build_candidate_regions(
      annotated_df = main_annot,
      p_cutoff = params$candidate_region_p,
      max_gap = params$candidate_region_gap,
      min_cpg = params$candidate_region_min_cpg
    )
    if (nrow(region_tbl) > 0) {
      write_tsv(region_tbl, file.path(main_dirs$region_candidates, "candidate_regions_from_top_dmp.tsv"))
      status_rows[[length(status_rows) + 1L]] <- data.frame(
        step = "candidate_regions",
        status = "done",
        note = sprintf("Built %d nearby multi-CpG candidate regions from probes with P < %g.",
                       nrow(region_tbl), params$candidate_region_p),
        stringsAsFactors = FALSE
      )
    } else {
      status_rows[[length(status_rows) + 1L]] <- data.frame(
        step = "candidate_regions",
        status = "done",
        note = "No multi-CpG candidate regions met the current gap/min-CpG criteria.",
        stringsAsFactors = FALSE
      )
    }

    status_rows[[length(status_rows) + 1L]] <- data.frame(
      step = "annotation",
      status = "done",
      note = "Annotated main DMP table and saved top-hit / top100 gene summaries.",
      stringsAsFactors = FALSE
    )
  }

  ## GO enrichment is optional; KEGG enrichment is required
  enrich_go <- run_missmethyl_with_fallback(
    result_df = main_result$result,
    p_cutoff = params$top_hit_p_cutoff,
    fallback_top_n = params$enrichment_fallback_top_n,
    collection = "GO"
  )

  write_tsv(enrich_go$df, file.path(main_dirs$enrichment, "gometh_GO_main_top_hits.tsv"))
  status_rows[[length(status_rows) + 1L]] <- data.frame(
    step = "gometh_GO",
    status = "done",
    note = enrich_go$note,
    stringsAsFactors = FALSE
  )

  enrich_kegg <- run_missmethyl_with_fallback(
    result_df = main_result$result,
    p_cutoff = params$top_hit_p_cutoff,
    fallback_top_n = params$enrichment_fallback_top_n,
    collection = "KEGG"
  )

  write_tsv(enrich_kegg$df, file.path(main_dirs$enrichment, "gometh_KEGG_main_top_hits.tsv"))
  status_rows[[length(status_rows) + 1L]] <- data.frame(
    step = "gometh_KEGG",
    status = "done",
    note = enrich_kegg$note,
    stringsAsFactors = FALSE
  )

  status_df <- do.call(rbind, status_rows)
  write_tsv(status_df, file.path(main_dirs$downstream, "downstream_status.tsv"))

  writeLines(
    capture.output(sessionInfo()),
    con = file.path(main_dirs$downstream, "sessionInfo_downstream.txt")
  )

  invisible(status_df)
}

## =========================
## 3. Check inputs and read data
## =========================
stop_if_missing(params$mval_rds, "mval_rds")
stop_if_missing(params$phenotype_file, "phenotype_file")
stop_if_missing(params$fractions_file, "fractions_file")

cat("Reading M-value matrix...\n")
m_mat <- readRDS(params$mval_rds)
m_mat <- as.matrix(m_mat)

cat("Reading phenotype table...\n")
pheno <- read_table_auto(params$phenotype_file)

cat("Reading fractions table...\n")
fractions <- read_table_auto(params$fractions_file)

## =========================
## 4. Sanity checks and alignment
## =========================
assert_required_cols(
  pheno,
  c(params$pheno_sample_col, params$group_col, params$sex_col, params$age_col,
    params$prosthetic_col, params$wbc_col,
    params$streptococcus_col, params$s_aureus_col,
    params$coagulase_neg_staph_col, params$enterococcus_col),
  "phenotype file"
)

assert_required_cols(fractions, c(params$pheno_sample_col, params$fraction_cols), "fractions file")

assert_unique(colnames(m_mat), "sample IDs in M-value matrix")
assert_unique(pheno[[params$pheno_sample_col]], "sample IDs in phenotype file")
assert_unique(fractions[[params$pheno_sample_col]], "sample IDs in fractions file")

sample_tracking <- data.frame(
  sample_id = pheno[[params$pheno_sample_col]],
  in_pheno = TRUE,
  in_m_mat = pheno[[params$pheno_sample_col]] %in% colnames(m_mat),
  in_fractions = pheno[[params$pheno_sample_col]] %in% fractions[[params$pheno_sample_col]],
  stringsAsFactors = FALSE
)

aligned <- align_by_sample_ids(
  m_mat      = m_mat,
  pheno      = pheno,
  fractions  = fractions,
  sample_col = params$pheno_sample_col
)

m_mat     <- aligned$m_mat
pheno     <- aligned$pheno
fractions <- aligned$fractions

## =========================
## 5. Prepare analysis objects
## =========================
pheno$group <- factor(pheno[[params$group_col]],
                      levels = params$group_levels,
                      labels = params$group_labels)
pheno$sex <- factor(pheno[[params$sex_col]], levels = params$sex_levels)
pheno$age_op <- suppressWarnings(as.numeric(pheno[[params$age_col]]))
pheno$prosthetic_valve <- factor(pheno[[params$prosthetic_col]],
                                 levels = params$prosthetic_levels,
                                 labels = params$prosthetic_labels)
pheno$wbc <- suppressWarnings(as.numeric(pheno[[params$wbc_col]]))
pheno$log_wbc <- ifelse(is.finite(pheno$wbc) & pheno$wbc > 0, log(pheno$wbc), NA_real_)

## Derived phenotype features for clean candidate main models and QC summaries.
pheno$age_cat_70_80 <- ifelse(
  is.na(pheno$age_op),
  NA_character_,
  ifelse(pheno$age_op < 70, "<70", ifelse(pheno$age_op <= 80, "70-80", ">80"))
)
pheno$age_cat_70_80 <- factor(pheno$age_cat_70_80, levels = c("<70", "70-80", ">80"))

pheno$wbc_cat_10 <- ifelse(
  is.na(pheno$wbc),
  NA_character_,
  ifelse(pheno$wbc < 10, "<10", ">=10")
)
pheno$wbc_cat_10 <- factor(pheno$wbc_cat_10, levels = c("<10", ">=10"))

pheno$streptococcus_flag <- to_binary01(pheno[[params$streptococcus_col]])
pheno$s_aureus_flag <- to_binary01(pheno[[params$s_aureus_col]])
pheno$coagulase_neg_staph_flag <- to_binary01(pheno[[params$coagulase_neg_staph_col]])
pheno$enterococcus_flag <- to_binary01(pheno[[params$enterococcus_col]])

pheno$staphylococcus_related <- ifelse(
  pheno$s_aureus_flag == 1L | pheno$coagulase_neg_staph_flag == 1L,
  "yes",
  "no"
)
pheno$staphylococcus_related <- factor(pheno$staphylococcus_related, levels = c("no", "yes"))

pheno$non_staphylococcus_related <- ifelse(
  pheno$streptococcus_flag == 1L | pheno$enterococcus_flag == 1L,
  "yes",
  "no"
)
pheno$non_staphylococcus_related <- factor(pheno$non_staphylococcus_related, levels = c("no", "yes"))

pheno$pathogen_n_positive <- pheno$streptococcus_flag + pheno$s_aureus_flag +
  pheno$coagulase_neg_staph_flag + pheno$enterococcus_flag
pheno$pathogen_multi_positive <- pheno$pathogen_n_positive > 1L

## Single merged pathogen category for modeling.
## If staphylococcus-related pathogen is present, it takes priority because some samples
## have multiple pathogen flags. Samples without any of the four flags are kept as
## none_or_not_recorded rather than removed.
pheno$pathogen_merged_group <- ifelse(
  pheno$staphylococcus_related == "yes",
  "staphylococcus_related",
  ifelse(pheno$non_staphylococcus_related == "yes",
         "non_staphylococcus_related",
         "none_or_not_recorded")
)
pheno$pathogen_merged_group <- factor(
  pheno$pathogen_merged_group,
  levels = c("none_or_not_recorded", "non_staphylococcus_related", "staphylococcus_related")
)

pheno$bacteria_aggressive_group <- ifelse(
  pheno$streptococcus_flag == 1L | pheno$s_aureus_flag == 1L | pheno$enterococcus_flag == 1L,
  "aggressive",
  "none_or_mild"
)
pheno$bacteria_aggressive_group <- factor(
  pheno$bacteria_aggressive_group,
  levels = c("none_or_mild", "aggressive")
)

pheno$bacteria_any_group <- ifelse(
  pheno$streptococcus_flag == 1L | pheno$s_aureus_flag == 1L |
    pheno$coagulase_neg_staph_flag == 1L | pheno$enterococcus_flag == 1L,
  "any_bacteria",
  "no_bacteria"
)
pheno$bacteria_any_group <- factor(
  pheno$bacteria_any_group,
  levels = c("no_bacteria", "any_bacteria")
)

for (cc in params$fraction_cols) {
  fractions[[cc]] <- suppressWarnings(as.numeric(fractions[[cc]]))
}

analysis_df <- cbind(
  pheno,
  fractions[, params$fraction_cols, drop = FALSE]
)

required_for_models <- c(
  "group", "sex", "age_op",
  "age_cat_70_80", "wbc_cat_10", "staphylococcus_related", "pathogen_merged_group",
  "bacteria_aggressive_group", "bacteria_any_group",
  params$fraction_cols
)

keep <- complete.cases(analysis_df[, required_for_models, drop = FALSE])
sample_tracking$complete_case_for_candidate_main_models <- keep

analysis_df <- analysis_df[keep, , drop = FALSE]
m_mat2      <- m_mat[, keep, drop = FALSE]

stopifnot(identical(analysis_df[[params$pheno_sample_col]], colnames(m_mat2)))

write_tsv(sample_tracking, file.path(main_dirs$tables, "sample_tracking.tsv"))
write_tsv(analysis_df, file.path(main_dirs$tables, "analysis_df_used.tsv"))
saveRDS(m_mat2, file.path(main_dirs$rds, "m_mat2_used.rds"))
write_tsv(data.frame(sample_id = analysis_df[[params$pheno_sample_col]]),
          file.path(main_dirs$tables, "samples_used_in_main_DMP.tsv"))

fraction_long <- do.call(
  rbind,
  lapply(params$fraction_cols, function(cc) {
    data.frame(
      sample_id = analysis_df[[params$pheno_sample_col]],
      group = analysis_df$group,
      cell_type = cc,
      fraction = analysis_df[[cc]],
      stringsAsFactors = FALSE
    )
  })
)
write_tsv(fraction_long, file.path(main_dirs$tables, "fraction_long_for_plot.tsv"))

covariate_long_numeric <- do.call(
  rbind,
  lapply(c("age_op", "wbc", "log_wbc"), function(cc) {
    data.frame(
      sample_id = analysis_df[[params$pheno_sample_col]],
      group = analysis_df$group,
      variable = cc,
      value = analysis_df[[cc]],
      stringsAsFactors = FALSE
    )
  })
)
write_tsv(covariate_long_numeric, file.path(main_dirs$tables, "covariate_long_numeric_for_plot.tsv"))

covariate_long_binary <- do.call(
  rbind,
  lapply(c("sex", "prosthetic_valve"), function(cc) {
    data.frame(
      sample_id = analysis_df[[params$pheno_sample_col]],
      group = analysis_df$group,
      variable = cc,
      value = as.character(analysis_df[[cc]]),
      stringsAsFactors = FALSE
    )
  })
)
write_tsv(covariate_long_binary, file.path(main_dirs$tables, "covariate_long_binary_for_plot.tsv"))

covariate_long_categorical <- do.call(
  rbind,
  lapply(c("sex", "prosthetic_valve", "age_cat_70_80", "wbc_cat_10",
           "staphylococcus_related", "pathogen_merged_group",
           "bacteria_aggressive_group", "bacteria_any_group"), function(cc) {
    data.frame(
      sample_id = analysis_df[[params$pheno_sample_col]],
      group = analysis_df$group,
      variable = cc,
      value = as.character(analysis_df[[cc]]),
      stringsAsFactors = FALSE
    )
  })
)
write_tsv(covariate_long_categorical, file.path(main_dirs$tables, "covariate_long_categorical_for_plot.tsv"))

pathogen_flags_by_sample <- analysis_df[, c(
  params$pheno_sample_col, "group",
  "streptococcus_flag", "s_aureus_flag", "coagulase_neg_staph_flag", "enterococcus_flag",
  "staphylococcus_related", "non_staphylococcus_related",
  "pathogen_n_positive", "pathogen_multi_positive", "pathogen_merged_group",
  "bacteria_aggressive_group", "bacteria_any_group"
), drop = FALSE]
write_tsv(pathogen_flags_by_sample, file.path(main_dirs$tables, "pathogen_flags_by_sample.tsv"))

## =========================
## 6. Group-vs-covariate summaries
## =========================
covariate_tests <- rbind(
  data.frame(variable = "age_op", test = "wilcox", p_value = safe_wilcox_p(age_op ~ group, data = analysis_df), stringsAsFactors = FALSE),
  data.frame(variable = "wbc", test = "wilcox", p_value = safe_wilcox_p(wbc ~ group, data = analysis_df), stringsAsFactors = FALSE),
  data.frame(variable = "log_wbc", test = "wilcox", p_value = safe_wilcox_p(log_wbc ~ group, data = analysis_df), stringsAsFactors = FALSE),
  data.frame(variable = "CD4T", test = "wilcox", p_value = safe_wilcox_p(CD4T ~ group, data = analysis_df), stringsAsFactors = FALSE),
  data.frame(variable = "CD8T", test = "wilcox", p_value = safe_wilcox_p(CD8T ~ group, data = analysis_df), stringsAsFactors = FALSE),
  data.frame(variable = "NK", test = "wilcox", p_value = safe_wilcox_p(NK ~ group, data = analysis_df), stringsAsFactors = FALSE),
  data.frame(variable = "Bcell", test = "wilcox", p_value = safe_wilcox_p(Bcell ~ group, data = analysis_df), stringsAsFactors = FALSE)
)
write_tsv(covariate_tests, file.path(main_dirs$tables, "group_vs_covariate_tests.tsv"))

categorical_tests <- do.call(
  rbind,
  lapply(c("sex", "prosthetic_valve", "age_cat_70_80", "wbc_cat_10",
           "staphylococcus_related", "pathogen_merged_group",
           "bacteria_aggressive_group", "bacteria_any_group"), function(cc) {
    data.frame(
      variable = cc,
      test = "fisher_exact",
      p_value = safe_fisher_p(analysis_df$group, analysis_df[[cc]]),
      stringsAsFactors = FALSE
    )
  })
)
write_tsv(categorical_tests, file.path(main_dirs$tables, "group_vs_categorical_tests.tsv"))

sex_tab <- make_group_count_table(analysis_df$group, analysis_df$sex)
write_tsv(sex_tab, file.path(main_dirs$tables, "group_by_sex_counts.tsv"))

prosthetic_tab <- make_group_count_table(analysis_df$group, analysis_df$prosthetic_valve)
write_tsv(prosthetic_tab, file.path(main_dirs$tables, "group_by_prosthetic_counts.tsv"))

age_cat_tab <- make_group_count_table(analysis_df$group, analysis_df$age_cat_70_80)
write_tsv(age_cat_tab, file.path(main_dirs$tables, "group_by_age_cat_70_80_counts.tsv"))

wbc_cat_tab <- make_group_count_table(analysis_df$group, analysis_df$wbc_cat_10)
write_tsv(wbc_cat_tab, file.path(main_dirs$tables, "group_by_wbc_cat_10_counts.tsv"))

staphylococcus_tab <- make_group_count_table(analysis_df$group, analysis_df$staphylococcus_related)
write_tsv(staphylococcus_tab, file.path(main_dirs$tables, "group_by_staphylococcus_related_counts.tsv"))

pathogen_merged_tab <- make_group_count_table(analysis_df$group, analysis_df$pathogen_merged_group)
write_tsv(pathogen_merged_tab, file.path(main_dirs$tables, "group_by_pathogen_merged_group_counts.tsv"))

bacteria_aggressive_tab <- make_group_count_table(analysis_df$group, analysis_df$bacteria_aggressive_group)
write_tsv(bacteria_aggressive_tab, file.path(main_dirs$tables, "group_by_bacteria_aggressive_group_counts.tsv"))

bacteria_any_tab <- make_group_count_table(analysis_df$group, analysis_df$bacteria_any_group)
write_tsv(bacteria_any_tab, file.path(main_dirs$tables, "group_by_bacteria_any_group_counts.tsv"))

original_pathogen_long <- do.call(
  rbind,
  lapply(c("streptococcus", "s_aureus", "coagulase_neg_staph", "enterococcus"), function(pathogen_name) {
    flag_col <- paste0(pathogen_name, "_flag")
    data.frame(
      sample_id = analysis_df[[params$pheno_sample_col]],
      group = analysis_df$group,
      pathogen = pathogen_name,
      positive = analysis_df[[flag_col]],
      stringsAsFactors = FALSE
    )
  })
)
write_tsv(original_pathogen_long, file.path(main_dirs$tables, "original_pathogen_long.tsv"))

original_pathogen_counts <- aggregate(
  positive ~ group + pathogen,
  data = original_pathogen_long,
  FUN = function(x) sum(x == 1L, na.rm = TRUE)
)
names(original_pathogen_counts)[names(original_pathogen_counts) == "positive"] <- "n_positive"
write_tsv(original_pathogen_counts, file.path(main_dirs$tables, "group_by_original_pathogen_positive_counts.tsv"))

pathogen_category_summary <- data.frame(
  category = c("staphylococcus_related", "non_staphylococcus_related", "bacteria_aggressive_group", "bacteria_any_group", "none_or_not_recorded", "multi_positive_pathogen_flags"),
  definition = c(
    "s_aureus == 1 or coagulase_neg_staph == 1",
    "streptococcus == 1 or enterococcus == 1, only used as merged category when no staphylococcus-related flag is present",
    "aggressive if streptococcus == 1, s_aureus == 1, or enterococcus == 1; otherwise none_or_mild, including coagulase-negative staph only",
    "any_bacteria if any of streptococcus, s_aureus, coagulase_neg_staph, or enterococcus is positive; otherwise no_bacteria",
    "none of streptococcus, s_aureus, coagulase_neg_staph, enterococcus is positive",
    "more than one of the four pathogen flags is positive"
  ),
  n = c(
    sum(analysis_df$staphylococcus_related == "yes", na.rm = TRUE),
    sum(analysis_df$non_staphylococcus_related == "yes", na.rm = TRUE),
    sum(analysis_df$bacteria_aggressive_group == "aggressive", na.rm = TRUE),
    sum(analysis_df$bacteria_any_group == "any_bacteria", na.rm = TRUE),
    sum(analysis_df$pathogen_merged_group == "none_or_not_recorded", na.rm = TRUE),
    sum(analysis_df$pathogen_multi_positive, na.rm = TRUE)
  ),
  stringsAsFactors = FALSE
)
write_tsv(pathogen_category_summary, file.path(main_dirs$tables, "pathogen_category_summary.tsv"))

derived_feature_definitions <- data.frame(
  feature = c("age_cat_70_80", "wbc_cat_10", "staphylococcus_related", "pathogen_merged_group",
              "bacteria_aggressive_group", "bacteria_any_group"),
  definition = c(
    "age_op categorized as <70, 70-80, >80",
    "wbc categorized as <10 and >=10",
    "yes if s_aureus == 1 or coagulase_neg_staph == 1",
    "single pathogen category with staphylococcus priority: staphylococcus_related, else non_staphylococcus_related if streptococcus or enterococcus is present, else none_or_not_recorded",
    "aggressive if streptococcus == 1, s_aureus == 1, or enterococcus == 1; otherwise none_or_mild",
    "any_bacteria if any of streptococcus, s_aureus, coagulase_neg_staph, or enterococcus is positive; otherwise no_bacteria"
  ),
  model_role = c(
    "candidate main covariate replacing numeric age_op",
    "candidate main covariate added alongside categorical age",
    "candidate main covariate added alongside categorical age",
    "candidate main covariate added alongside categorical age",
    "Andreas-style candidate main covariate: aggressive bacteria versus no/mild bacteria",
    "Andreas-style candidate main covariate: any bacteria versus no bacteria"
  ),
  stringsAsFactors = FALSE
)
write_tsv(derived_feature_definitions, file.path(main_dirs$tables, "derived_feature_definitions.tsv"))

fraction_corr <- round(cor(analysis_df[, params$fraction_cols, drop = FALSE], use = "pairwise.complete.obs"), 3)
write_tsv(fraction_corr, file.path(main_dirs$tables, "fraction_correlation_matrix.tsv"),
          row.names = TRUE, col.names = NA)

## =========================
## 7. Config-generated candidate main model definitions
## =========================
candidate_model_registry <- generate_main_model_registry(analysis_config)
model_validation <- validate_generated_models(candidate_model_registry, analysis_df)
candidate_model_registry <- merge(
  candidate_model_registry,
  model_validation,
  by = "model_name",
  all.x = TRUE,
  sort = FALSE
)

skipped_model_registry <- candidate_model_registry[
  candidate_model_registry$status != "run",
  , drop = FALSE
]
candidate_model_registry_run <- candidate_model_registry[
  candidate_model_registry$status == "run",
  , drop = FALSE
]

if (nrow(candidate_model_registry_run) == 0) {
  stop("No config-generated main models are runnable.", call. = FALSE)
}

write_tsv(candidate_model_registry, file.path(main_dirs$tables, "candidate_main_model_registry.tsv"))
write_tsv(skipped_model_registry, file.path(main_dirs$tables, "skipped_main_models.tsv"))
write_tsv(candidate_model_registry, file.path(main_dirs$tables, "generated_main_model_registry.tsv"))

## Backward-compatible registry name used by older plotting/reporting code.
main_model_registry <- candidate_model_registry
write_tsv(main_model_registry, file.path(main_dirs$tables, "main_model_registry.tsv"))

categorical_balance_summary <- do.call(
  rbind,
  lapply(c("sex", "age_cat_70_80", "wbc_cat_10", "staphylococcus_related",
           "pathogen_merged_group", "bacteria_aggressive_group", "bacteria_any_group"), function(cc) {
    p_value <- categorical_tests$p_value[match(cc, categorical_tests$variable)]
    min_cell <- min_group_level_count(analysis_df$group, analysis_df[[cc]])
    max_skew <- max_group_level_skew(analysis_df$group, analysis_df[[cc]])
    affected <- candidate_model_registry_run$model_name[
      grepl(cc, candidate_model_registry_run$covariates, fixed = TRUE)
    ]
    data.frame(
      variable = cc,
      test = "fisher_exact",
      p_value = p_value,
      cramers_v = cramers_v(analysis_df$group, analysis_df[[cc]]),
      min_group_level_count = min_cell,
      max_single_group_fraction_within_level = max_skew,
      imbalance_concern = imbalance_concern(p_value, min_cell, max_skew),
      affected_clean_main_models = paste(affected, collapse = ";"),
      stringsAsFactors = FALSE
    )
  })
)
write_tsv(categorical_balance_summary, file.path(main_dirs$tables, "covariate_imbalance_summary_categorical.tsv"))

numeric_balance_summary <- do.call(
  rbind,
  lapply(c("age_op", "wbc", "log_wbc", params$fraction_cols), function(cc) {
    med <- tapply(analysis_df[[cc]], analysis_df$group, median, na.rm = TRUE)
    p_value <- covariate_tests$p_value[match(cc, covariate_tests$variable)]
    data.frame(
      variable = cc,
      test = "wilcox",
      p_value = p_value,
      median_other = unname(med["other"]),
      median_endo = unname(med["endo"]),
      absolute_median_difference = abs(unname(med["endo"]) - unname(med["other"])),
      imbalance_concern = ifelse(!is.na(p_value) && p_value < 0.05, "moderate", "low"),
      stringsAsFactors = FALSE
    )
  })
)
write_tsv(numeric_balance_summary, file.path(main_dirs$tables, "covariate_imbalance_summary_numeric.tsv"))

numeric_for_corr <- c("age_op", "wbc", "log_wbc", params$fraction_cols)
numeric_for_corr <- numeric_for_corr[numeric_for_corr %in% colnames(analysis_df)]
covariate_corr <- round(cor(analysis_df[, numeric_for_corr, drop = FALSE],
                            method = "spearman", use = "pairwise.complete.obs"), 3)
write_tsv(covariate_corr, file.path(main_dirs$tables, "covariate_spearman_correlation_matrix.tsv"),
          row.names = TRUE, col.names = NA)

wbc_cat_fraction_summary <- do.call(
  rbind,
  lapply(params$fraction_cols, function(cc) {
    med <- tapply(analysis_df[[cc]], analysis_df$wbc_cat_10, median, na.rm = TRUE)
    p_value <- safe_wilcox_p(analysis_df[[cc]] ~ analysis_df$wbc_cat_10)
    data.frame(
      variable = cc,
      comparison = "wbc_cat_10",
      p_value = p_value,
      median_wbc_lt10 = unname(med["<10"]),
      median_wbc_ge10 = unname(med[">=10"]),
      stringsAsFactors = FALSE
    )
  })
)
write_tsv(wbc_cat_fraction_summary, file.path(main_dirs$tables, "wbc_category_vs_fraction_summary.tsv"))

model_collinearity_rows <- list()
vif_rows <- list()
for (i in seq_len(nrow(candidate_model_registry_run))) {
  model_name <- candidate_model_registry_run$model_name[[i]]
  formula_obj <- as.formula(candidate_model_registry_run$formula[[i]])
  terms <- all.vars(formula_obj)
  complete <- complete.cases(analysis_df[, terms, drop = FALSE])
  mm <- model.matrix(formula_obj, data = analysis_df[complete, , drop = FALSE])
  vif_df <- safe_vif_table(mm, model_name)
  vif_rows[[length(vif_rows) + 1L]] <- vif_df
  model_collinearity_rows[[length(model_collinearity_rows) + 1L]] <- data.frame(
    model = model_name,
    n_samples = sum(complete),
    design_rank = qr(mm)$rank,
    design_ncol = ncol(mm),
    condition_number = safe_condition_number(mm),
    max_vif = suppressWarnings(max(vif_df$vif[is.finite(vif_df$vif)], na.rm = TRUE)),
    terms_vif_gt5 = paste(vif_df$term[is.finite(vif_df$vif) & vif_df$vif > 5], collapse = ";"),
    stringsAsFactors = FALSE
  )
}
model_collinearity_summary <- do.call(rbind, model_collinearity_rows)
model_collinearity_summary$max_vif[!is.finite(model_collinearity_summary$max_vif)] <- NA_real_
design_vif_by_model <- do.call(rbind, vif_rows)
write_tsv(model_collinearity_summary, file.path(main_dirs$tables, "model_collinearity_summary.tsv"))
write_tsv(design_vif_by_model, file.path(main_dirs$tables, "design_vif_by_model.tsv"))

preprocessing_summary_file <- file.path(params$methylation_dir, "preprocessing_summary.tsv")
beta_rds_file <- file.path(params$methylation_dir, "beta_mat_filtered_pid.rds")
probe_qc_summary <- data.frame(
  metric = c("m_value_na_count", "beta_na_count", "sex_chr_probe_count", "chrX_probe_count", "chrY_probe_count"),
  value = c(sum(is.na(m_mat)), NA_real_, NA_real_, NA_real_, NA_real_),
  source_file = c(params$mval_rds, beta_rds_file, "EPICv2 annotation", "EPICv2 annotation", "EPICv2 annotation"),
  stringsAsFactors = FALSE
)
if (file.exists(beta_rds_file)) {
  beta_mat_qc <- readRDS(beta_rds_file)
  probe_qc_summary$value[probe_qc_summary$metric == "beta_na_count"] <- sum(is.na(beta_mat_qc))
}
if (requireNamespace("IlluminaHumanMethylationEPICv2anno.20a1.hg38", quietly = TRUE)) {
  suppressPackageStartupMessages(library(IlluminaHumanMethylationEPICv2anno.20a1.hg38))
  ann <- minfi::getAnnotation(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
  ann <- ann[rownames(m_mat), , drop = FALSE]
  chr_x <- sum(ann$chr == "chrX", na.rm = TRUE)
  chr_y <- sum(ann$chr == "chrY", na.rm = TRUE)
  probe_qc_summary$value[probe_qc_summary$metric == "sex_chr_probe_count"] <- chr_x + chr_y
  probe_qc_summary$value[probe_qc_summary$metric == "chrX_probe_count"] <- chr_x
  probe_qc_summary$value[probe_qc_summary$metric == "chrY_probe_count"] <- chr_y
}
if (file.exists(preprocessing_summary_file)) {
  preprocessing_summary <- read_table_auto(preprocessing_summary_file)
  preprocessing_summary$source_file <- preprocessing_summary_file
  write_tsv(preprocessing_summary, file.path(main_dirs$tables, "probe_cpg_preprocessing_summary.tsv"))
}
write_tsv(probe_qc_summary, file.path(main_dirs$tables, "probe_cpg_final_matrix_qc_summary.tsv"))

candidate_main_models <- setNames(
  lapply(candidate_model_registry_run$formula, function(x) as.formula(x)),
  candidate_model_registry_run$model_name
)

baseline_model_name <- candidate_model_registry_run$model_name[
  match(analysis_config$main_models$generation$baseline_role, candidate_model_registry_run$role)
]
if (is.na(baseline_model_name)) {
  baseline_model_name <- candidate_model_registry_run$model_name[[1]]
}

## =========================
## 8. Run candidate main models
## =========================
cat("Running candidate main models...\n")
candidate_result_list <- lapply(names(candidate_main_models), function(model_name) {
  cat("Running ", model_name, "...\n", sep = "")
  outdir <- file.path(main_dirs$candidate_models, model_name)
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  run_dmp_model(
    model_name = model_name,
    formula_obj = candidate_main_models[[model_name]],
    analysis_df = analysis_df,
    m_mat2 = m_mat2,
    outdir = outdir,
    coef_name = params$formal_coef_name,
    top_n_save = params$top_n_save
  )
})
names(candidate_result_list) <- names(candidate_main_models)

baseline_result <- candidate_result_list[[baseline_model_name]]

## Keep backward-compatible baseline aliases in the main output folder.
baseline_alias_summary <- baseline_result$summary
baseline_alias_summary$model <- "main"
write_tsv(baseline_result$result, file.path(params$main_outdir, "DMP_main.tsv"))
write_tsv(baseline_alias_summary, file.path(params$main_outdir, "DMP_main_summary.tsv"))
write_tsv(baseline_result$design,
          file.path(params$main_outdir, "design_matrix_main.tsv"),
          row.names = TRUE, col.names = NA)

top_n_alias <- min(params$top_n_save, nrow(baseline_result$result))
top_alias_ids <- baseline_result$result$cpg_id[seq_len(top_n_alias)]
saveRDS(m_mat2[top_alias_ids, , drop = FALSE],
        file.path(params$main_outdir, sprintf("m_mat2_top%d_main.rds", params$top_n_save)))
write_tsv(data.frame(cpg_id = top_alias_ids),
          file.path(params$main_outdir, sprintf("top%d_cpg_ids_main.tsv", params$top_n_save)))

## =========================
## 8b. Run downstream interpretation for the baseline main model
## =========================
cat("Running downstream interpretation for the clean baseline main model...\n")
downstream_status <- run_main_downstream(
  main_result = baseline_result,
  analysis_df = analysis_df,
  m_mat2 = m_mat2,
  main_dirs = main_dirs,
  params = params
)

## =========================
## 9. Build candidate main model comparison tables
## =========================
comparison_full <- data.frame(
  cpg_id = unique(unlist(lapply(candidate_result_list, function(obj) obj$result$cpg_id))),
  stringsAsFactors = FALSE
)

for (obj in candidate_result_list) {
  res <- obj$result
  model_name <- obj$model_name
  tmp <- data.frame(cpg_id = res$cpg_id, stringsAsFactors = FALSE)
  tmp[[paste0("logFC_", model_name)]] <- res$logFC
  tmp[[paste0("P_", model_name)]] <- res$P.Value
  tmp[[paste0("adj_", model_name)]] <- res$adj.P.Val
  tmp[[paste0("rank_", model_name)]] <- seq_len(nrow(res))
  comparison_full <- merge(comparison_full, tmp, by = "cpg_id", all.x = TRUE, sort = FALSE)
}

candidate_pairwise_summary <- do.call(
  rbind,
  lapply(setdiff(names(candidate_result_list), baseline_model_name), function(model_name) {
    calc_pair_metrics(comparison_full, baseline_model_name, model_name, top_n = params$top_n_save)
  })
)

candidate_summary_long <- do.call(rbind, lapply(candidate_result_list, function(obj) obj$summary))

candidate_summary_wide <- reshape(
  candidate_summary_long,
  idvar = "model",
  timevar = "metric",
  direction = "wide"
)
colnames(candidate_summary_wide) <- sub("^value\\.", "", colnames(candidate_summary_wide))

write_tsv(comparison_full, file.path(main_dirs$candidate_comparison, "DMP_candidate_main_comparison_full.tsv"))
write_tsv(candidate_pairwise_summary, file.path(main_dirs$candidate_comparison, "DMP_candidate_main_pairwise_summary.tsv"))
write_tsv(candidate_summary_long, file.path(main_dirs$candidate_comparison, "DMP_candidate_main_summary_long.tsv"))
write_tsv(candidate_summary_wide, file.path(main_dirs$candidate_comparison, "DMP_candidate_main_summary_wide.tsv"))

plot_manifest <- data.frame(
  file = c(
    file.path("tables", "sample_tracking.tsv"),
    file.path("tables", "analysis_df_used.tsv"),
    file.path("rds", "m_mat2_used.rds"),
    file.path("tables", "fraction_long_for_plot.tsv"),
    file.path("tables", "covariate_long_numeric_for_plot.tsv"),
    file.path("tables", "covariate_long_binary_for_plot.tsv"),
    file.path("tables", "covariate_long_categorical_for_plot.tsv"),
    file.path("tables", "group_vs_covariate_tests.tsv"),
    file.path("tables", "group_vs_categorical_tests.tsv"),
    file.path("tables", "group_by_sex_counts.tsv"),
    file.path("tables", "group_by_prosthetic_counts.tsv"),
    file.path("tables", "group_by_age_cat_70_80_counts.tsv"),
    file.path("tables", "group_by_wbc_cat_10_counts.tsv"),
    file.path("tables", "group_by_staphylococcus_related_counts.tsv"),
    file.path("tables", "group_by_pathogen_merged_group_counts.tsv"),
    file.path("tables", "group_by_bacteria_aggressive_group_counts.tsv"),
    file.path("tables", "group_by_bacteria_any_group_counts.tsv"),
    file.path("tables", "derived_feature_definitions.tsv"),
    file.path("tables", "candidate_main_model_registry.tsv"),
    file.path("tables", "pathogen_flags_by_sample.tsv"),
    file.path("tables", "original_pathogen_long.tsv"),
    file.path("tables", "group_by_original_pathogen_positive_counts.tsv"),
    file.path("tables", "pathogen_category_summary.tsv"),
    file.path("tables", "fraction_correlation_matrix.tsv"),
    file.path("tables", "covariate_imbalance_summary_categorical.tsv"),
    file.path("tables", "covariate_imbalance_summary_numeric.tsv"),
    file.path("tables", "covariate_spearman_correlation_matrix.tsv"),
    file.path("tables", "wbc_category_vs_fraction_summary.tsv"),
    file.path("tables", "model_collinearity_summary.tsv"),
    file.path("tables", "design_vif_by_model.tsv"),
    file.path("tables", "probe_cpg_preprocessing_summary.tsv"),
    file.path("tables", "probe_cpg_final_matrix_qc_summary.tsv"),
    "DMP_main.tsv",
    "DMP_main_summary.tsv",
    file.path("candidate_models", "comparison", "DMP_candidate_main_comparison_full.tsv"),
    file.path("candidate_models", "comparison", "DMP_candidate_main_pairwise_summary.tsv"),
    file.path("candidate_models", "comparison", "DMP_candidate_main_summary_long.tsv"),
    file.path("candidate_models", "comparison", "DMP_candidate_main_summary_wide.tsv"),
    file.path("downstream", "downstream_status.tsv"),
    file.path("downstream", "annotation", "DMP_main_annotated.tsv"),
    file.path("downstream", "annotation", "DMP_main_top_hits_annotated.tsv"),
    file.path("downstream", "gene_summary", "gene_summary_top_hits.tsv"),
    file.path("downstream", "region_candidates", "candidate_regions_from_top_dmp.tsv"),
    file.path("downstream", "dmr", "DMR_main.tsv"),
    file.path("downstream", "dmr", "DMR_main_summary.tsv"),
    file.path("downstream", "enrichment", "gometh_GO_main_top_hits.tsv"),
    file.path("downstream", "enrichment", "gometh_KEGG_main_top_hits.tsv")
  ),
  use_for = c(
    "sample inclusion summary",
    "main analysis annotation",
    "heatmaps and top CpG boxplots",
    "fraction violin plots",
    "numeric covariate plots",
    "binary covariate plots",
    "categorical covariate plots",
    "numeric covariate balance labels",
    "categorical covariate balance labels",
    "sex composition plot",
    "prosthetic composition plot",
    "age category composition plot",
    "WBC category composition plot",
    "staphylococcus-related composition plot",
    "merged pathogen group composition plot",
    "aggressive bacteria composition plot",
    "any bacteria composition plot",
    "derived feature definitions",
    "candidate main model definitions",
    "pathogen flags and merged categories by sample",
    "original pathogen flags in long format",
    "original pathogen positive counts by group",
    "pathogen category summary",
    "fraction correlation heatmap",
    "categorical covariate imbalance summary",
    "numeric covariate imbalance summary",
    "numeric covariate collinearity correlation matrix",
    "WBC category versus PBMC fraction summary",
    "clean main model collinearity summary",
    "clean main model VIF diagnostics",
    "probe/CpG preprocessing count summary",
    "final matrix missingness and sex chromosome probe summary",
    "clean baseline main DMP table alias",
    "clean baseline main summary alias",
    "full per-CpG comparison across candidate main models",
    "candidate main model pairwise comparison against baseline",
    "candidate main model summary in long format",
    "candidate main model summary in wide format",
    "downstream run status for baseline main model",
    "annotated baseline main DMP table",
    "annotated top-hit table",
    "top-hit gene summary",
    "multi-CpG candidate region table",
    "formal DMR table",
    "formal DMR summary",
    "GO enrichment table",
    "KEGG enrichment table"
  ),
  stringsAsFactors = FALSE
)

plot_manifest$exists <- file.exists(file.path(params$main_outdir, plot_manifest$file))
optional_missing_outputs <- plot_manifest[!plot_manifest$exists, , drop = FALSE]
if (nrow(optional_missing_outputs) > 0) {
  write_tsv(
    optional_missing_outputs,
    file.path(main_dirs$tables, "optional_missing_outputs.tsv")
  )
}
plot_manifest <- plot_manifest[plot_manifest$exists, c("file", "use_for"), drop = FALSE]
write_tsv(plot_manifest, file.path(params$main_outdir, "plot_manifest.tsv"))

writeLines(
  capture.output(sessionInfo()),
  con = file.path(params$main_outdir, "sessionInfo_main.txt")
)

cat("Done. Candidate main DMP outputs written to: ", main_dirs$candidate_models, "\n", sep = "")
cat("Done. Baseline main aliases written to: ", params$main_outdir, "\n", sep = "")
cat("Downstream baseline main-model outputs written to: ", main_dirs$downstream, "\n", sep = "")
