# Main Model Cleanup Decision

## Purpose

This branch is intended to turn the broader model-testing branch into a cleaner QC-controlled analysis branch.

The goal is not to hide previous exploration, but to make the default main analysis easier to explain to Andreas / Christina / Benedikt.

## Clean Main Models

The default main model registry now generates only three clean main models:

```text
core_age_cat_70_80
plus_wbc_age_cat_70_80_wbc_cat_10
plus_wbc_aggressive_bacteria_age_cat_70_80_wbc_cat_10_bacteria_aggressive_group
```

Rationale:

1. `core_age_cat_70_80`
   - Clean baseline model.
   - Uses the clinically interpretable age category.

2. `plus_wbc_age_cat_70_80_wbc_cat_10`
   - Adds WBC category, which was explicitly suggested by Andreas.
   - Current QC does not show strong group imbalance for WBC category.

3. `plus_wbc_aggressive_bacteria_age_cat_70_80_wbc_cat_10_bacteria_aggressive_group`
   - Adds the clinically interpretable aggressive bacteria grouping.
   - This is less problematic than `any_bacteria` or `pathogen_merged_group` in the current group-imbalance QC.

## Models Not Run By Default

The following model types are no longer part of the default main model set:

- continuous-age versions (`age_op`)
- `pathogen_merged_group` models
- `bacteria_any_group` model
- combined WBC + pathogen merged models

These are documented as sensitivity candidates in `config/analysis_config.yml`, but are not run as default main models.

## Original Pathogen Features

Before the Andreas-style bacteria encodings were added, the project used pathogen features that were more staph-centered.

### `staphylococcus_related`

Definition:

```text
yes = s_aureus == 1 or coagulase_neg_staph == 1
no = neither s_aureus nor coagulase_neg_staph is positive
```

Interpretation:

```text
Staphylococcus-related bacteria vs not staphylococcus-related bacteria
```

This is a staph-centered feature. It does not directly encode aggressive vs mild/no bacteria.

### `pathogen_merged_group`

Definition:

```text
none_or_not_recorded
= none of streptococcus, s_aureus, coagulase_neg_staph, or enterococcus is positive

non_staphylococcus_related
= streptococcus == 1 or enterococcus == 1

staphylococcus_related
= s_aureus == 1 or coagulase_neg_staph == 1
```

If a sample has both staphylococcus-related and non-staphylococcus-related flags, the merged feature gives priority to `staphylococcus_related`.

Interpretation:

```text
No recorded positive among these four bacteria
vs
non-staphylococcus-related bacteria (Streptococcus or Enterococcus)
vs
staphylococcus-related bacteria (S. aureus or coagulase-negative staph)
```

Important clarification:

```text
non_staphylococcus_related does not mean "no Streptococcus".
It means the sample is positive for a non-staphylococcus-related bacterium, namely Streptococcus or Enterococcus.
```

In short:

```text
Original project encoding: pathogen type / staph-centered grouping
Andreas-style encoding: clinical presence or aggressiveness grouping
```

## Original Pathogen Feature Imbalance

The two original project-designed pathogen features do not behave the same way in group-balance QC.

### `staphylococcus_related`

This feature does not show strong overlap with `group`.

```text
other: 9 yes / 10 no
endo: 6 yes / 13 no
Fisher exact p = 0.508
imbalance concern = low
```

Interpretation:

```text
staphylococcus_related itself is not the main group-overlap problem.
```

### `pathogen_merged_group`

This feature does show clear overlap with `group`.

```text
none_or_not_recorded:
other = 1
endo = 9

Fisher exact p = 0.0139
imbalance concern = high
```

Interpretation:

```text
pathogen_merged_group is difficult to use as a clean main-model covariate,
because it overlaps with the main exposure group and may absorb part of the group effect.
```

Current clean-branch decision:

```text
staphylococcus_related: kept for QC/context, not used in default clean main models
pathogen_merged_group: kept for QC/context, not used in default clean main models
```

## QC Package Added

This branch adds/keeps outputs that directly answer Andreas's QC questions:

```text
04_results/dmp/data/main/tables/covariate_imbalance_summary_categorical.tsv
04_results/dmp/data/main/tables/covariate_imbalance_summary_numeric.tsv
04_results/dmp/data/main/tables/covariate_spearman_correlation_matrix.tsv
04_results/dmp/data/main/tables/wbc_category_vs_fraction_summary.tsv
04_results/dmp/data/main/tables/model_collinearity_summary.tsv
04_results/dmp/data/main/tables/design_vif_by_model.tsv
04_results/dmp/data/main/tables/probe_cpg_preprocessing_summary.tsv
04_results/dmp/data/main/tables/probe_cpg_final_matrix_qc_summary.tsv
```

Key plots:

```text
04_results/dmp/figures/main/02_covariates/06_covariate_spearman_correlation_heatmap.pdf
04_results/dmp/figures/main/02_covariates/07_categorical_covariate_imbalance_summary.pdf
04_results/dmp/figures/main/02_covariates/08_wbc_category_vs_fraction_summary.pdf
04_results/dmp/figures/main/02_covariates/09_clean_main_model_max_vif.pdf
```

## Current Clean Model Result

All three clean main models currently have:

```text
FDR < 0.05 DMPs = 0
```

Current DMP summary:

```text
core_age_cat_70_80: 38 probes with P < 1e-5
plus_wbc_age_cat_70_80_wbc_cat_10: 42 probes with P < 1e-5
plus_wbc_aggressive_bacteria_age_cat_70_80_wbc_cat_10_bacteria_aggressive_group: 37 probes with P < 1e-5
```

## Interpretation

The cleaned model set reduces the risk that the analysis looks like repeated model shopping.

The main remaining message is that the group effect is weak across clean models, not that the result is driven by obvious sample QC failure, probe QC failure, or severe model collinearity.

The next optional step, not yet implemented as default, is a formal sample sensitivity analysis comparing full data versus excluding the main suspicious samples (`60`, `61`, `69`).
