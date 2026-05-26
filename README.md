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
bash R/run_pipeline_resume_v15.sh
```

By default, the runner skips steps whose expected output files already exist.
To force every step to run again:

```bash
bash R/run_pipeline_resume_v15.sh --no-resume
```

Pipeline logs are written to:

```text
R/logs_pipeline/
```

## Script Order

```text
00_project_config.R
01_build_probe_bead_qc.R
02_prepare_methylation_matrices.R
03_run_pca_qc.R
04_build_pbmc_reference.R
05_estimate_pbmc_fractions.R
06_plot_pre_dmp_qc_reference_fractions.R
07_run_dmp_main_models.R
08_plot_dmp_main_models.R
09_run_dmp_exploratory_models.R
10_plot_dmp_exploratory_models.R
```

## Key Outputs

- QC and methylation matrices: `03_derived/`
- PCA QC plots and tables: `04_results/pca_qc/`
- Selected PBMC reference table: `02_reference/pbmc_5cell_reference_from_GSE35069.rds`
- PBMC fraction estimates: `03_derived/fractions/fractions.tsv`
- Main DMP tables: `04_results/dmp/data/main/`
- Sensitivity DMP tables: `04_results/dmp/data/sensitivity/`
- Exploratory model tables: `04_results/dmp/data/exploratory/`
- Final figures: `04_results/dmp/figures/`

## PBMC Reference And Fractions

The PBMC reference is built by `R/04_build_pbmc_reference.R` from `GSE35069`.
The script compares candidate references using two marker pools and three marker counts:

```text
all_cpgs_top50, all_cpgs_top100, all_cpgs_top200
autosome_only_top50, autosome_only_top100, autosome_only_top200
```

The workflow default is `autosome_only`. Within that mode, candidates are filtered for
target overlap (`n_common_cpg >= 400`) and ranked by low boundary fraction rate, low
reference cell-type correlation, high fraction variability, and high target CpG overlap.
The current selected reference is `autosome_only_top50`.

Cell fractions are then estimated by `R/05_estimate_pbmc_fractions.R` using
`EpiDISH::epidish(method = "RPC")` and the selected default reference. In other words,
the pipeline compares multiple reference candidates, but it does not currently compare
multiple deconvolution methods.

## Notes

- Edit the project path only in `R/00_project_config.R`.
- Older superseded scripts are kept in `R/archive/`.
- Use `run_pipeline_resume_v15.sh` as the current main runner.
