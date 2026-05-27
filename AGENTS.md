# AGENTS.md

Project-specific instructions for Codex or other coding agents working in this repository.

## Communication

- Reply to the user in Traditional Chinese unless they explicitly ask otherwise.
- Keep explanations concise, but include enough detail to make pipeline decisions traceable.
- The user prefers discussing workflow and assumptions before large structural changes.

## Repository

- Project root: `/Volumes/Fish/EPIC/513_METUKB_project`
- Current main branch for modular/config-driven work: `config-driven-main-models`
- Current pipeline runner: `R/run_pipeline_resume_v15.sh`
- Do not modify `R/archive/` unless explicitly asked; it stores superseded historical scripts.
- Do not commit raw data, derived methylation matrices, result tables, figures, logs, or cache files.

## Pipeline Script Naming

Top-level pipeline R scripts in `R/` should stay sequential and version-free:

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

Non-step R files should live outside the top-level script order:

- `R/lib/`: shared helper functions.
- `R/tools/`: manual inspection or preview scripts.

## Inputs

- Main phenotype input: `01_raw/metadata/phenotype.tsv`
- Sample map input: `01_raw/metadata/SeqID_patient_map.tsv`
- Standard sample map columns:

```text
raw_sample_id    sample_id    sentrix_id    sentrix_position
```

- `sample_id` must match `phenotype.tsv`.
- Prefer TSV for standardized metadata tables.

## Config-Driven Models

- Main model generation is controlled by `config/analysis_config.yml`.
- Helper functions live in `R/lib/utils_model_generation.R`.
- Preview expanded main models with:

```bash
Rscript R/tools/generate_main_model_registry_from_config.R
```

- The DMP main model step should use config-expanded formulas rather than hardcoded formula lists.
- Cell fraction covariates configured in `analysis_config.yml` should be included when `include_fraction_covariates: true`.

## PBMC Reference

- PBMC reference is built by `R/04_build_pbmc_reference.R` from `GSE35069`.
- The pipeline compares multiple reference candidates:

```text
all_cpgs_top50, all_cpgs_top100, all_cpgs_top200
autosome_only_top50, autosome_only_top100, autosome_only_top200
```

- Current default reference mode is `autosome_only`.
- Current selected candidate is `autosome_only_top50`.
- Fraction estimation uses `EpiDISH::epidish(method = "RPC")`.
- The pipeline compares reference candidates, not multiple deconvolution methods.

## Verification

Before reporting a pipeline change as done, run the smallest relevant checks:

```bash
bash -n R/run_pipeline_resume_v15.sh
Rscript R/tools/generate_main_model_registry_from_config.R --outdir /tmp/model_generation_preview_check
bash R/run_pipeline_resume_v15.sh
```

For R edits, also parse changed scripts when practical:

```bash
Rscript -e 'parse(file="R/<script>.R")'
```

## Local Private Notes

- Machine-specific access details must not be committed to this repository.
- Local private notes may be available at `/Users/fish/.codex/local_notes/`.
- If HPC access is needed, check local private notes first, then confirm before running remote commands.

## Git

- The user is comfortable with Codex running `git add`, `git commit`, and `git push` when asked.
- Still check `git status --short` before staging.
- Use concise commit messages.
- Avoid destructive git commands unless explicitly requested.
- If permission is required for `git push`, ask through the tool approval flow.
