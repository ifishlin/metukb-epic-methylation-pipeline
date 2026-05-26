#!/usr/bin/env Rscript

## =========================================================
## Project-level paths config
## Edit project_root once, then let all scripts source this file
## =========================================================

project_root <- normalizePath(
  "/Volumes/Fish/EPIC/513_METUKB_project",
  winslash = "/",
  mustWork = FALSE
)

## -----------------------------
## Directory layout
## -----------------------------
dirs <- list(
  raw_idat_dir          = file.path(project_root, "01_raw", "idat"),
  metadata_dir          = file.path(project_root, "01_raw", "metadata"),
  reference_dir         = file.path(project_root, "02_reference"),
  bead_qc_dir           = file.path(project_root, "03_derived", "bead_qc"),
  methylation_dir       = file.path(project_root, "03_derived", "methylation"),
  fractions_dir         = file.path(project_root, "03_derived", "fractions"),

  results_dir           = file.path(project_root, "04_results"),
  pca_qc_dir            = file.path(project_root, "04_results", "pca_qc"),
  figures_dir           = file.path(project_root, "04_results", "dmp", "figures"),

  dmp_main_dir          = file.path(project_root, "04_results", "dmp", "data", "main"),
  dmp_sensitivity_dir   = file.path(project_root, "04_results", "dmp", "data", "sensitivity"),
  dmp_exploratory_dir   = file.path(project_root, "04_results", "dmp", "data", "exploratory"),

  dmp_main_fig_dir      = file.path(project_root, "04_results", "dmp" ,"figures", "main"),
  dmp_sensitivity_fig_dir = file.path(project_root, "04_results", "dmp", "figures", "sensitivity"),
  dmp_exploratory_fig_dir = file.path(project_root, "04_results", "dmp", "figures", "dexploratory")
)

invisible(lapply(dirs, function(d) dir.create(d, recursive = TRUE, showWarnings = FALSE)))

## -----------------------------
## Common files
## -----------------------------
files <- list(
  phenotype_file       = file.path(dirs$metadata_dir, "phenotype.tsv"),
  sample_map_file      = {
    standard_sample_map <- file.path(dirs$metadata_dir, "SeqID_patient_map.tsv")
    fallback_sample_map <- file.path(dirs$metadata_dir, "SeqID_patient_map.csv")
    if (file.exists(standard_sample_map)) standard_sample_map else fallback_sample_map
  },
  pbmc_reference_file  = file.path(dirs$reference_dir, "pbmc_5cell_reference_from_GSE35069.rds"),

  probe_bead_qc_file   = file.path(dirs$bead_qc_dir, "qc_summary_low_bead_by_probe.tsv"),

  mval_file            = file.path(dirs$methylation_dir, "m_mat_filtered_pid.csv"),
  mval_rds             = file.path(dirs$methylation_dir, "m_mat_filtered_pid.rds"),
  beta_file            = file.path(dirs$methylation_dir, "beta_mat_filtered_pid.rds"),
  beta_csv             = file.path(dirs$methylation_dir, "beta_mat_filtered_pid.csv"),
  targets_filtered_rds = file.path(dirs$methylation_dir, "targets_filtered.rds"),

  fractions_file       = file.path(dirs$fractions_dir, "fractions.tsv"),
  fractions_rds        = file.path(dirs$fractions_dir, "fractions.rds")
)

message("Using project_root: ", project_root)
