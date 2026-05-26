# METUKB EPIC Methylation Project

This project runs an EPIC methylation analysis pipeline from raw IDAT/metadata files to QC outputs, PBMC reference fractions, DMP results, sensitivity analyses, exploratory models, and final plots.

## Folder Layout

```text
01_raw/        Raw input files and metadata
02_reference/  Reference data, GEO cache, and selected PBMC reference files
03_derived/    Intermediate processed data
04_results/    Analysis tables, figures, and final outputs
R/             R scripts, runner scripts, and pipeline logs
```

## Main Inputs

- `01_raw/metadata/phenotype.tsv`
- `01_raw/metadata/SeqID_patient_map.tsv`
- `01_raw/idat/` if raw IDAT files are available locally

`SeqID_patient_map.tsv` standard columns:

```text
raw_sample_id    sample_id    sentrix_id    sentrix_position
```

The `sample_id` column must match `phenotype.tsv`.

## Main Pipeline

Run from the project root:

```bash
bash R/run_pipeline_resume_v14.sh
```

By default, the runner skips steps whose expected output files already exist.
To force every step to run again:

```bash
bash R/run_pipeline_resume_v14.sh --no-resume
```

Pipeline logs are written to:

```text
R/logs_pipeline/
```

## Script Order

```text
00_project_paths_config_v5.R
01_build_probe_bead_qc_proj_v4.R
02_prepare_m_m_and_beta_proj_v4.R
02b_pca_qc_proj_v2.R
03_build_pbmc_reference_proj_v8.R
04_build_fractions_proj_v5.R
04a_plot_pre04_qc_reference_fractions_v2.R
05_run_dmp_main_and_sensitivity_v11.R
06_plot_dmp_main_v12.R
07_run_dmp_exploratory_v2.R
08_plot_dmp_exploratory.R
```

## Key Outputs

- QC and methylation matrices: `03_derived/`
- PCA QC plots and tables: `04_results/pca_qc/`
- Main DMP tables: `04_results/dmp/data/main/`
- Sensitivity DMP tables: `04_results/dmp/data/sensitivity/`
- Exploratory model tables: `04_results/dmp/data/exploratory/`
- Final figures: `04_results/dmp/figures/`

## Notes

- Edit the project path only in `R/00_project_paths_config_v5.R`.
- Older superseded scripts are kept in `R/archive/`.
- Use `run_pipeline_resume_v14.sh` as the current main runner.
