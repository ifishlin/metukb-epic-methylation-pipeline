# EPIC PBMC Methylation Pipeline

R scripts for the METUKB EPIC methylation analysis pipeline.

## Current Runner

From the project root:

```bash
bash R/run_pipeline_resume_v15.sh
```

From this `R/` directory:

```bash
bash run_pipeline_resume_v15.sh
```

The runner skips completed steps when expected outputs already exist. Use `--no-resume` to force all steps to rerun.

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

Data and results are kept outside this code repository.

Older superseded scripts are kept in `archive/`.

## PBMC Reference

`04_build_pbmc_reference.R` builds the PBMC reference from `GSE35069`.
It compares `all_cpgs` and `autosome_only` candidate references at top 50, 100,
and 200 markers per direction. The workflow default is `autosome_only`, and the
current selected candidate is `autosome_only_top50`.

`05_estimate_pbmc_fractions.R` estimates fractions with the selected reference
using `EpiDISH::epidish(method = "RPC")`. The pipeline compares reference
candidates, not multiple deconvolution methods.

## Support Scripts

Non-step R files are kept out of the top-level script order:

- `lib/utils_model_generation.R`: shared helpers for config-driven feature and model generation.
- `tools/generate_main_model_registry_from_config.R`: manual preview tool for checking expanded main models from `config/analysis_config.yml`.

Note: this repository was also used to test Codex review setup.
