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
## Clean EPICv2 preprocessing script
## Purpose:
##   generate m_mat_filtered_pid.csv and beta_mat_filtered_pid.csv
## =========================================================
## Inputs
##   1. IDAT directory readable by read.metharray.sheet()
##   2. Probe-level bead QC file from build_probe_bead_mapping_and_qc.R
##   3. Sample mapping file for Sentrix/position -> final sample name
## Outputs
##   1. m_mat_filtered_pid.csv / .rds
##   2. beta_mat_filtered_pid.csv / .rds
##   3. sample_qc_detectionP.tsv
##   4. probe_qc_detectionP.tsv
##   5. filtered_low_bead_probes.tsv
##   6. final_retained_probes.tsv
##   7. preprocessing_summary.tsv
##   8. targets_filtered.rds
## =========================================================

## =========================
## Install packages (run once)
## =========================
# if (!requireNamespace("BiocManager", quietly = TRUE))
#   install.packages("BiocManager")
#
# if (!requireNamespace("minfi", quietly = TRUE))
#   BiocManager::install("minfi")
#
# if (!requireNamespace("IlluminaHumanMethylationEPICv2manifest", quietly = TRUE))
#   BiocManager::install("IlluminaHumanMethylationEPICv2manifest")
#
# if (!requireNamespace("IlluminaHumanMethylationEPICv2anno.20a1.hg38", quietly = TRUE))
#   BiocManager::install("IlluminaHumanMethylationEPICv2anno.20a1.hg38")
#
# if (!requireNamespace("limma", quietly = TRUE))
#   BiocManager::install("limma")
#
# if (!requireNamespace("sva", quietly = TRUE))
#   BiocManager::install("sva")
#
# if (!requireNamespace("FlowSorted.Blood.EPIC", quietly = TRUE))
#   BiocManager::install("FlowSorted.Blood.EPIC")
#
# if (!requireNamespace("sesame", quietly = TRUE))
#   BiocManager::install("sesame")
#
# if (!requireNamespace("EpiDISH", quietly = TRUE))
#   BiocManager::install("EpiDISH")

suppressPackageStartupMessages({
  library(minfi)
  library(IlluminaHumanMethylationEPICv2manifest)
  library(IlluminaHumanMethylationEPICv2anno.20a1.hg38)
})

## =========================
## 0. User settings
## =========================
params <- list(
  idat_dir = dirs$raw_idat_dir,
  bead_qc_file = files$probe_bead_qc_file,
  sample_map_file = files$sample_map_file,
  output_dir = dirs$methylation_dir,

  sample_detP_fail_prop = 0.01,
  probe_detP_cutoff     = 0.05,
  probe_fail_prop       = 0.05,

  filter_low_bead_probes = TRUE,
  probe_bead_frac_cutoff = 0.05,

  remove_non_cg     = TRUE,
  remove_snp_probes = TRUE,
  maf_cutoff        = 0.05,
  remove_sex_chr    = FALSE
)

analysis_config <- read_analysis_config(file.path(project_root, "config", "analysis_config.yml"))
params$sample_detP_fail_prop <- cfg_get(analysis_config, c("preprocessing_qc", "sample_detP_fail_prop"), params$sample_detP_fail_prop)
params$probe_detP_cutoff <- cfg_get(analysis_config, c("preprocessing_qc", "probe_detP_cutoff"), params$probe_detP_cutoff)
params$probe_fail_prop <- cfg_get(analysis_config, c("preprocessing_qc", "probe_fail_prop"), params$probe_fail_prop)
params$filter_low_bead_probes <- cfg_get(analysis_config, c("preprocessing_qc", "filter_low_bead_probes"), params$filter_low_bead_probes)
params$probe_bead_frac_cutoff <- cfg_get(analysis_config, c("preprocessing_qc", "probe_bead_frac_cutoff"), params$probe_bead_frac_cutoff)
params$remove_non_cg <- cfg_get(analysis_config, c("preprocessing_qc", "remove_non_cg"), params$remove_non_cg)
params$remove_snp_probes <- cfg_get(analysis_config, c("preprocessing_qc", "remove_snp_probes"), params$remove_snp_probes)
params$maf_cutoff <- cfg_get(analysis_config, c("preprocessing_qc", "maf_cutoff"), params$maf_cutoff)
params$remove_sex_chr <- cfg_get(analysis_config, c("preprocessing_qc", "remove_sex_chr"), params$remove_sex_chr)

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

require_cols <- function(df, cols, label) {
  miss <- setdiff(cols, colnames(df))
  if (length(miss) > 0) {
    stop(sprintf("%s is missing required columns: %s", label, paste(miss, collapse = ", ")),
         call. = FALSE)
  }
}

read_sample_map <- function(file) {
  ext <- tolower(tools::file_ext(file))
  sep <- if (ext == "csv") "," else "\t"
  sample_map <- read.table(
    file,
    header = TRUE,
    sep = sep,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  required_cols <- c("raw_sample_id", "sample_id", "sentrix_id", "sentrix_position")
  if (!all(required_cols %in% colnames(sample_map))) {
    sample_map <- read.table(
      file,
      header = FALSE,
      sep = "",
      stringsAsFactors = FALSE,
      check.names = FALSE
    )
    if (ncol(sample_map) < 4) {
      stop("sample_map_file must have at least 4 columns.", call. = FALSE)
    }
    colnames(sample_map)[1:4] <- required_cols
  }

  require_cols(sample_map, required_cols, "sample_map_file")
  sample_map$sentrix_key <- paste0(sample_map$sentrix_id, "_", sample_map$sentrix_position)

  if (anyDuplicated(sample_map$sample_id)) {
    dup <- unique(sample_map$sample_id[duplicated(sample_map$sample_id)])
    stop(sprintf("sample_map_file has duplicated sample_id values: %s", paste(dup, collapse = ", ")),
         call. = FALSE)
  }
  if (anyDuplicated(sample_map$sentrix_key)) {
    dup <- unique(sample_map$sentrix_key[duplicated(sample_map$sentrix_key)])
    stop(sprintf("sample_map_file has duplicated Sentrix keys: %s", paste(dup, collapse = ", ")),
         call. = FALSE)
  }

  sample_map
}

## =========================
## 2. Check inputs
## =========================
stop_if_missing(params$sample_map_file, "sample_map_file")
if (isTRUE(params$filter_low_bead_probes)) {
  stop_if_missing(params$bead_qc_file, "bead_qc_file")
}

## =========================
## 3. Read IDATs
## =========================
base_dir <- params$idat_dir
targets  <- read.metharray.sheet(base_dir)
RGset    <- read.metharray.exp(targets = targets, extended = TRUE)

message("Loaded ", ncol(RGset), " samples from IDATs.")

## =========================
## 4. Sample-level QC by detection P
## =========================
detP <- detectionP(RGset)
sample_fail_prop_all <- colMeans(detP > params$probe_detP_cutoff, na.rm = TRUE)
keep_samples <- sample_fail_prop_all <= params$sample_detP_fail_prop

sample_qc_table <- data.frame(
  sample = colnames(detP),
  sample_fail_prop = sample_fail_prop_all,
  keep_sample = keep_samples,
  stringsAsFactors = FALSE
)

write.table(
  sample_qc_table,
  file = file.path(params$output_dir, "sample_qc_detectionP.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

RGset   <- RGset[, keep_samples]
detP    <- detP[, keep_samples, drop = FALSE]
targets <- targets[keep_samples, , drop = FALSE]

## =========================
## Optional sample-level QC plots
## =========================
# qc <- getQC(preprocessRaw(RGset))
# plotQC(qc)

## =========================
## Optional sex check
## =========================
# predictedSex <- getSex(mapToGenome(preprocessNoob(RGset)))
# head(predictedSex)

## =========================
## 5. Preprocessing
## =========================
Mset <- preprocessNoob(RGset)

## =========================
## 6. Probe-level QC by detection P
## =========================
common_probes <- intersect(featureNames(Mset), rownames(detP))
Mset_filt <- Mset[common_probes, ]
detP_sub  <- detP[common_probes, , drop = FALSE]

probe_fail_prop <- rowMeans(detP_sub > params$probe_detP_cutoff, na.rm = TRUE)
keep_probes_detP <- probe_fail_prop <= params$probe_fail_prop

probe_qc_table <- data.frame(
  probe_id = names(probe_fail_prop),
  fail_prop = probe_fail_prop,
  keep_probe = keep_probes_detP,
  stringsAsFactors = FALSE
)

write.table(
  probe_qc_table,
  file = file.path(params$output_dir, "probe_qc_detectionP.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

Mset_filt <- Mset_filt[keep_probes_detP, ]

## =========================
## 7. Probe-level QC by bead count
## =========================
filtered_low_bead_probes <- character(0)

if (isTRUE(params$filter_low_bead_probes)) {
  probe_bead_qc <- read.delim(
    params$bead_qc_file,
    sep = "\t",
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  require_cols(probe_bead_qc, c("probe_id", "frac_samples_lt3"), "bead_qc_file")

  filtered_low_bead_probes <- probe_bead_qc$probe_id[
    !is.na(probe_bead_qc$frac_samples_lt3) &
      probe_bead_qc$frac_samples_lt3 > params$probe_bead_frac_cutoff
  ]

  keep_probes_bead <- !(featureNames(Mset_filt) %in% filtered_low_bead_probes)
  Mset_filt <- Mset_filt[keep_probes_bead, ]
}

write.table(
  data.frame(probe_id = filtered_low_bead_probes),
  file = file.path(params$output_dir, "filtered_low_bead_probes.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

## =========================
## 8. Keep only CpG probes
## =========================
if (isTRUE(params$remove_non_cg)) {
  is_cg <- grepl("^cg", featureNames(Mset_filt))
  Mset_filt <- Mset_filt[is_cg, ]
}

## =========================
## 9. Map to genome
## =========================
GMset_filt <- mapToGenome(Mset_filt)

## =========================
## 10. Remove SNP-overlapping probes
## =========================
if (isTRUE(params$remove_snp_probes)) {
  GMset_filt <- dropLociWithSnps(GMset_filt, maf = params$maf_cutoff)
}

## =========================
## Optional cross-hybridizing probes
## =========================
# crosshyb_probes <- readRDS("crosshyb_probes_EPICv2.rds")
# keep_crosshyb <- !(featureNames(GMset_filt) %in% crosshyb_probes)
# GMset_filt <- GMset_filt[keep_crosshyb, ]

## =========================
## 11. Optionally remove sex chromosome probes
## =========================
if (isTRUE(params$remove_sex_chr)) {
  ann <- getAnnotation(GMset_filt)
  keep_auto <- ann$chr %in% paste0("chr", 1:22)
  GMset_filt <- GMset_filt[keep_auto, ]
}

## =========================
## 12. Extract beta and M matrices
## =========================
beta_mat <- getBeta(GMset_filt)
m_mat    <- getM(GMset_filt)

## =========================
## 13. Rename columns to final sample names
## =========================
mapping <- read_sample_map(params$sample_map_file)

old_colnames <- colnames(m_mat)
new_colnames <- mapping$sample_id[match(old_colnames, mapping$sentrix_key)]

if (anyNA(new_colnames)) {
  bad <- old_colnames[is.na(new_colnames)]
  stop(sprintf("Could not map these sample names: %s", paste(bad, collapse = ", ")),
       call. = FALSE)
}

if (anyDuplicated(new_colnames)) {
  dup <- unique(new_colnames[duplicated(new_colnames)])
  stop(sprintf("Mapped sample names are not unique: %s", paste(dup, collapse = ", ")),
       call. = FALSE)
}

colnames(m_mat) <- new_colnames
colnames(beta_mat) <- new_colnames

## =========================
## 14. Save outputs
## =========================
saveRDS(m_mat, file.path(params$output_dir, "m_mat_filtered_pid.rds"))
saveRDS(beta_mat, file.path(params$output_dir, "beta_mat_filtered_pid.rds"))

write.csv(m_mat, file.path(params$output_dir, "m_mat_filtered_pid.csv"))
write.csv(beta_mat, file.path(params$output_dir, "beta_mat_filtered_pid.csv"))

saveRDS(targets, file.path(params$output_dir, "targets_filtered.rds"))

write.table(
  data.frame(probe_id = rownames(m_mat)),
  file = file.path(params$output_dir, "final_retained_probes.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

summary_table <- data.frame(
  step = c(
    "initial_samples",
    "samples_after_detectionP",
    "initial_probes_after_preprocessNoob_overlap",
    "probes_after_detectionP",
    "probes_after_bead_filter",
    "probes_after_cg_filter_and_genome_mapping",
    "final_probes_in_m_mat"
  ),
  n = c(
    length(sample_fail_prop_all),
    ncol(RGset),
    length(common_probes),
    sum(keep_probes_detP),
    nrow(Mset_filt),
    nrow(GMset_filt),
    nrow(m_mat)
  ),
  stringsAsFactors = FALSE
)

write.table(
  summary_table,
  file = file.path(params$output_dir, "preprocessing_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

## =========================
## Optional batch correction
## =========================
## Christina used ComBat to adjust for chip / chip row
## Decide this after PCA / SVD inspection
# library(sva)
# batch <- targets$Chip
# mod   <- model.matrix(~ Group + Age + Sex, data = targets)
# beta_mat_combat <- ComBat(dat = beta_mat, batch = batch, mod = mod)

## =========================
## Optional PCA / SVD
## =========================
# pca <- prcomp(t(beta_mat), center = TRUE, scale. = FALSE)
# plot(pca$x[,1], pca$x[,2])

# library(ChAMP)
# champ.SVD(beta = beta_mat, pd = targets)

## =========================
## Optional cell fraction estimation
## =========================
## FlowSorted.Blood.EPIC + sesame
# library(FlowSorted.Blood.EPIC)
# library(sesame)
#
# MSet2  <- preprocessNoob(RGset)
# Betas2 <- getBeta(MSet2)
# Betas2 <- sesame::betasCollapseToPfx(Betas2)
#
# IDOLOptimizedCpGsBloodv2 <- IDOLOptimizedCpGs[IDOLOptimizedCpGs %in% rownames(Betas2)]
#
# propEPIC <- projectCellType_CP(
#   Betas2[IDOLOptimizedCpGsBloodv2, ],
#   IDOLOptimizedCpGs.compTable[IDOLOptimizedCpGsBloodv2, c("CD8T", "CD4T", "NK", "Bcell", "Mono", "Neu")],
#   contrastWBC = NULL,
#   nonnegative = TRUE,
#   lessThanOne = FALSE
# )
#
# head(propEPIC)

## EpiDISH
# library(EpiDISH)
# library(sesame)
#
# MSet3  <- preprocessNoob(RGset)
# Betas3 <- getBeta(MSet3)
# Betas3 <- sesame::betasCollapseToPfx(Betas3)
#
# data(cent12CT.m)
# common_cpg <- intersect(rownames(Betas3), rownames(cent12CT.m))
#
# res_rpc <- epidish(
#   beta.m = Betas3[common_cpg, ],
#   ref.m  = cent12CT.m[common_cpg, ],
#   method = "RPC"
# )
#
# prop_rpc <- res_rpc$estF
# head(prop_rpc)

message("Done.")
message("Output files created:")
message("  ", file.path(params$output_dir, "m_mat_filtered_pid.csv"))
message("  ", file.path(params$output_dir, "beta_mat_filtered_pid.csv"))
message("Final dimensions: ", nrow(m_mat), " probes x ", ncol(m_mat), " samples")
