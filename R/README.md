# EPIC PBMC Methylation Pipeline

R scripts for the METUKB EPIC methylation analysis pipeline.

## Current Runner

From the project root:

```bash
bash R/run_pipeline_resume_v14.sh
```

From this `R/` directory:

```bash
bash run_pipeline_resume_v14.sh
```

The runner skips completed steps when expected outputs already exist. Use `--no-resume` to force all steps to rerun.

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

Data and results are kept outside this code repository.

Older superseded scripts are kept in `archive/`.

Note: this repository was also used to test Codex review setup.
