# DMP Model Notes

## 2026-06-19 Main model observation

Current config-driven main models all test the same primary coefficient:
`groupendo`, i.e. endocarditis versus other samples, using limma on M-values.

Across all 10 candidate main models:

- Sample size: 38
- CpGs tested: 909,129
- FDR < 0.05 CpGs: 0 in every model
- Suggestive CpGs with P < 1e-5: 13 to 42, depending on covariate coding

Model-level counts:

| Model | Added covariate structure | FDR < 0.05 CpGs | P < 1e-5 CpGs |
|---|---|---:|---:|
| `core_age_op` | sex + numeric age + PBMC fractions | 0 | 40 |
| `core_age_cat_70_80` | sex + age category + PBMC fractions | 0 | 38 |
| `plus_wbc_age_op_wbc_cat_10` | core + WBC category | 0 | 41 |
| `plus_wbc_age_cat_70_80_wbc_cat_10` | core + age category + WBC category | 0 | 42 |
| `plus_pathogen_age_op_pathogen_merged_group` | core + pathogen group | 0 | 13 |
| `plus_pathogen_age_cat_70_80_pathogen_merged_group` | core + age category + pathogen group | 0 | 18 |
| `plus_wbc_pathogen_age_op_wbc_cat_10_pathogen_merged_group` | core + WBC category + pathogen group | 0 | 14 |
| `plus_wbc_pathogen_age_cat_70_80_wbc_cat_10_pathogen_merged_group` | core + age category + WBC category + pathogen group | 0 | 18 |
| `plus_wbc_aggressive_bacteria_age_cat_70_80_wbc_cat_10_bacteria_aggressive_group` | age category + WBC category + aggressive bacteria group | 0 | 37 |
| `plus_wbc_any_bacteria_age_cat_70_80_wbc_cat_10_bacteria_any_group` | age category + WBC category + any bacteria group | 0 | 21 |

Important pattern:

Adding the original `pathogen_merged_group` reduces the number of suggestive CpGs
from around 40 to around 13-18. This suggests that pathogen composition may
overlap with or partly explain the endocarditis-versus-other group signal.

The new Andreas-style bacteria groupings behave differently:

- `bacteria_aggressive_group` leaves 37 CpGs with P < 1e-5, close to the core
  age/WBC models.
- `bacteria_any_group` leaves 21 CpGs with P < 1e-5, between the core models and
  the original pathogen-merged models.

This suggests that the exact bacteria coding matters. The broad `any bacteria`
group absorbs more of the group signal than the clinically focused
`aggressive bacteria` group, but neither model produces FDR-significant DMPs.

Interpretation:

The current main group effect is weak at genome-wide FDR level. The most useful
next step is not simply to add more covariates, but to check whether the group
signal is being diluted or absorbed by pathogen coding, sample outliers, or
potentially suboptimal bacteria grouping.

Possible next checks:

- Review top-CpG heatmaps for models with and without pathogen adjustment.
- Check whether a few samples drive the suggestive group signal.
- Discuss clinically meaningful bacteria grouping, e.g. aggressive bacteria
  versus no/mild bacteria, or Staph-related versus others.
- Compare group-pathogen overlap before deciding which pathogen variable should
  enter the main model.

## 2026-06-19 Exploratory model observation

The exploratory models do not test the main endocarditis-versus-other group
effect. Instead, each model replaces the main exposure with one selected
clinical or microbiological feature and asks whether that feature is associated
with methylation.

Each exploratory model is still adjusted for basic covariates, usually:

`selected_feature + sex + age_op + CD4T + CD8T + NK + Bcell`

Exceptions:

- The `sex` model adjusts for age and PBMC fractions, but does not duplicate sex.
- The `age_op` model adjusts for sex and PBMC fractions, but does not duplicate age.

Exploratory model-level counts:

| Feature | Status | FDR < 0.05 CpGs | P < 1e-5 CpGs | Interpretation |
|---|---|---:|---:|---|
| `sex` | run | 14,738 | 10,049 | Very strong methylation signal, expected. |
| `age_op` | run | 500 | 215 | Clear age-associated methylation signal. |
| `wbc` | run | 33 | 70 | Some WBC-associated methylation signal. |
| `prosthetic_valve` | run | 0 | 24 | No FDR-significant CpGs; suggestive only. |
| `log_wbc` | run | 0 | 11 | Weaker than raw WBC in this run. |
| `streptococcus` | run | 0 | 5 | Weak signal. |
| `s_aureus` | run | 0 | 3 | Weak signal. |
| `coagulase_neg_staph` | run | 0 | 6 | Weak signal. |
| `enterococcus` | run | 0 | 5 | Weak signal. |
| `mortality_10wk` | skipped_sparse_binary | NA | NA | Skipped because at least one level had fewer than 3 samples. |

Interpretation:

The methylation data can detect known or plausible biological signals such as
sex, age, and to a smaller extent WBC. Therefore, the weak main group effect is
not simply because the whole dataset has no signal. A more likely explanation is
that the endocarditis-versus-other contrast is heterogeneous, partly explained by
pathogen composition, diluted by sample structure, or affected by outliers or
annotation issues.
