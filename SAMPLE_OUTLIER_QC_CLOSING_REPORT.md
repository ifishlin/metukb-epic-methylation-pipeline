# Sample Outlier QC - 結案報告內容

## 結論

一開始挑 `C34`, `60`, `61`, `63`, `69`，不是因為已經判定它們壞掉，而是因為它們在 PCA 上看起來比較偏，所以先當作 candidate outlier 來查。

我們後來做了三層檢查：sample-sample M-value correlation heatmap、Beta/M-value density/boxplot、以及 array QC。

目前結論是：不建議直接把這五個 sample 當作 technical outlier 刪除。

資料上，`60`, `69`, `61` 的 mean methylation correlation 確實最低，分別是 `0.9671`, `0.9683`, `0.9697`，所以它們算是比較值得注意；但 `C34 = 0.9793`、`63 = 0.9738`，沒有明顯壞。

更重要的是 array QC 都過：這五個 sample 的 `keep_sample = TRUE`，detection p fail proportion 大約只有 `0.0008-0.0021`，bead QC flags 也都是 `FALSE`。

所以比較合理的說法是：這五個點是 PCA/correlation 提出的 suspicious samples，但目前 density/boxplot 和 array QC 沒有支持它們是明確實驗品質失敗。建議下一步做 sensitivity analysis，例如比較保留全部樣本 vs 排除 `60`, `61`, `69` 後的 main model 結果。

## 支持這個論點需要用的圖和表

1. PCA plots
   - 用來說明為什麼一開始懷疑 `C34`, `60`, `61`, `63`, `69`。
   - 位置：`04_results/pca_qc/figures/`

2. `01_sample_sample_mvalue_correlation_heatmap.pdf`
   - 用來看這五個 sample 跟其他樣本整體 methylation pattern 是否偏低。
   - 位置：`04_results/dmp/figures/sample_outlier_qc/`

3. `02_mean_mvalue_correlation_by_sample.pdf`
   - 最直觀顯示 `60`, `69`, `61` 的 correlation 最低，但不是整體崩壞。
   - 位置：`04_results/dmp/figures/sample_outlier_qc/`

4. `03_beta_density_by_sample.pdf` 和 `04_mvalue_density_by_sample.pdf`
   - 用來看整體 methylation 分布形狀有沒有怪。
   - 位置：`04_results/dmp/figures/sample_outlier_qc/`

5. `05_beta_distribution_boxplot_by_sample.pdf` 和 `06_mvalue_distribution_boxplot_by_sample.pdf`
   - 用來看每個 sample 的分布是否偏移、太寬或太窄。
   - 位置：`04_results/dmp/figures/sample_outlier_qc/`

6. `suspected_sample_qc_summary.tsv`
   - 給 Andreas 的主表，裡面有 correlation、methylation distribution summary、detection p、bead QC。
   - 位置：`04_results/dmp/data/sample_outlier_qc/tables/`

7. `sample_correlation_summary_ranked.tsv`
   - 用來支持 `60`, `69`, `61` 是 correlation 最低的幾個 sample。
   - 位置：`04_results/dmp/data/sample_outlier_qc/tables/`

報告中建議主放 PCA、mean correlation barplot、Beta/M-value density，以及 `suspected_sample_qc_summary.tsv`。完整 supplementary 可以再附 correlation heatmap、boxplot、以及 ranked correlation table。

## Probe/CpG-level QC - 結案報告內容

Probe/CpG-level QC 目前已經有做，而且主要 filtering 都發生在 DMP analysis 之前。

目前 preprocessing summary 顯示：

```text
initial probes after preprocessNoob overlap: 936,990
probes after detectionP filter:             930,709
probes after bead filter:                   922,518
final probes in M-value matrix:             909,129
```

資料位置：

- `03_derived/methylation/preprocessing_summary.tsv`

目前已經處理的項目如下。

1. Low-quality probes / detection P
   - 有做。
   - 規則是：如果一個 probe 在超過 `5%` samples 裡 detection P > `0.05`，就被濾掉。
   - cutoff 來自 `config/analysis_config.yml`：
     - `probe_detP_cutoff: 0.05`
     - `probe_fail_prop: 0.05`
   - 資料位置：
     - `03_derived/methylation/probe_qc_detectionP.tsv`

2. Low bead probes
   - 有做。
   - 規則是：如果一個 probe 在超過 `5%` samples 裡 bead count < 3，這個 probe 就被濾掉。
   - cutoff 來自 `config/analysis_config.yml`：
     - `filter_low_bead_probes: true`
     - `probe_bead_frac_cutoff: 0.05`
   - 資料位置：
     - `03_derived/methylation/filtered_low_bead_probes.tsv`
     - `03_derived/bead_qc/qc_summary_low_bead_by_probe.tsv`
     - `03_derived/bead_qc/qc_summary_bead_count_probe_level.tsv`

3. Missing values
   - 最後用在 DMP 的 matrix 沒有 missing values。
   - `m_mat_filtered_pid.rds`: `0 NA`
   - `beta_mat_filtered_pid.rds`: `0 NA`
   - 資料位置：
     - `03_derived/methylation/m_mat_filtered_pid.rds`
     - `03_derived/methylation/beta_mat_filtered_pid.rds`

4. Non-CpG probes and SNP-overlapping probes
   - 有做。
   - 目前設定是只保留 `cg` probes，並用 `dropLociWithSnps(maf = 0.05)` 移除 SNP-overlapping probes。
   - cutoff 來自 `config/analysis_config.yml`：
     - `remove_non_cg: true`
     - `remove_snp_probes: true`
     - `maf_cutoff: 0.05`
   - 最後保留的 probe list：
     - `03_derived/methylation/final_retained_probes.tsv`

5. XY probes
   - 這點需要特別註明：目前沒有移除 XY probes。
   - config 裡是：
     - `remove_sex_chr: false`
   - 目前最後保留 probes 裡還有：
     - `chrX = 23,156`
     - `chrY = 171`
     - total sex chromosome probes = `23,327`
   - 這不一定是錯，但報告裡要講清楚：目前 main DMP model 使用的是包含 XY probes 的 filtered CpG set。

給 Andreas 的簡短結論可以寫成：

Probe-level QC has already been applied before DMP testing. We filtered probes by detection P, low bead count, non-CpG status, and SNP overlap, and the final M-value/Beta matrices contain no missing values. The main point to note is that sex chromosome probes were intentionally retained in the current configuration (`remove_sex_chr: false`), so the final DMP input still includes 23,327 chrX/chrY probes.

## Covariate/sample imbalance QC - 結案報告內容

這一段 QC 的目的，是確認 main model 裡的 covariates 會不會和 primary exposure `group` 高度重疊。如果某個 feature 幾乎只出現在 endocarditis 或 other group，模型就很難分清楚 methylation signal 到底是來自 `group`，還是來自那個 covariate。

目前檢查結果是：比較明顯和 `group` 重疊的是 bacteria/pathogen 相關 feature，不是 sex、WBC category、age。

主要結果如下。

1. `bacteria_any_group`
   - `other`: 18/19 是 `any_bacteria`
   - `endo`: 10/19 是 `any_bacteria`
   - Fisher exact test p = `0.0078`
   - 這是目前最明顯的 imbalance。尤其 `no_bacteria` 幾乎都在 endocarditis group：`other = 1`, `endo = 9`。

2. `pathogen_merged_group`
   - `none_or_not_recorded`: `other = 1`, `endo = 9`
   - Fisher exact test p = `0.0139`
   - 這也和 `group` 明顯重疊，所以把它放進 model 後，可能會吸收掉一部分 group signal。

3. `bacteria_aggressive_group`
   - `other`: 14 aggressive / 5 none_or_mild
   - `endo`: 8 aggressive / 11 none_or_mild
   - Fisher exact test p = `0.099`
   - 這個沒有達到明顯顯著，但方向上仍有 imbalance；相對來說比 `any_bacteria` 好解釋一些。

相對沒有明顯 group imbalance 的 feature：

- `sex`: Fisher p = `0.447`
- `age_cat_70_80`: Fisher p = `0.188`
- `wbc_cat_10`: Fisher p = `0.693`
- `age_op`: Wilcoxon p = `0.682`
- `wbc`: Wilcoxon p = `0.977`
- PBMC fractions:
  - `CD4T`: p = `0.137`
  - `CD8T`: p = `0.130`
  - `NK`: p = `0.189`
  - `Bcell`: p = `0.502`

因此，主要需要註明 sample imbalance 的 main models 是：

```text
plus_pathogen_age_op_pathogen_merged_group
plus_pathogen_age_cat_70_80_pathogen_merged_group
plus_wbc_pathogen_age_op_wbc_cat_10_pathogen_merged_group
plus_wbc_pathogen_age_cat_70_80_wbc_cat_10_pathogen_merged_group
plus_wbc_aggressive_bacteria_age_cat_70_80_wbc_cat_10_bacteria_aggressive_group
plus_wbc_any_bacteria_age_cat_70_80_wbc_cat_10_bacteria_any_group
```

資料位置：

- `04_results/dmp/data/main/tables/group_vs_categorical_tests.tsv`
- `04_results/dmp/data/main/tables/group_vs_covariate_tests.tsv`
- `04_results/dmp/data/main/tables/group_by_pathogen_merged_group_counts.tsv`
- `04_results/dmp/data/main/tables/group_by_bacteria_any_group_counts.tsv`
- `04_results/dmp/data/main/tables/group_by_bacteria_aggressive_group_counts.tsv`
- `04_results/dmp/data/main/tables/group_by_age_cat_70_80_counts.tsv`
- `04_results/dmp/data/main/tables/group_by_wbc_cat_10_counts.tsv`
- `04_results/dmp/data/main/tables/group_by_sex_counts.tsv`

給 Andreas 的簡短結論可以寫成：

The main covariate imbalance is driven by bacteria/pathogen-related variables. In particular, `bacteria_any_group` and `pathogen_merged_group` are strongly associated with `group`, meaning these models may be difficult to interpret because the bacteria covariate can absorb part of the group effect. Sex, age, WBC category, WBC count, and PBMC fractions do not show the same level of imbalance.

## Main model reduction - 待討論建議

基於目前的 covariate imbalance 和 collinearity 檢查，建議不要把所有 bacteria/pathogen 編碼都當成同等重要的 main models 展示。比較好的做法是把 main story 收斂成少數幾個 model，其他放到 sensitivity/supplementary。

建議保留作 main candidate 的 models：

1. `core_age_cat_70_80`
   - 最乾淨，可以當 baseline model。

2. `plus_wbc_age_cat_70_80_wbc_cat_10`
   - 加入 Andreas 提到的 WBC category，臨床上合理，也沒有明顯和 group 高度重疊。

3. `plus_wbc_aggressive_bacteria_age_cat_70_80_wbc_cat_10_bacteria_aggressive_group`
   - bacteria 分組比較有臨床意義，而且比 `any_bacteria` 沒有那麼嚴重和 group 重疊。

建議降級成 sensitivity/supplementary 的 models：

1. `plus_wbc_any_bacteria_age_cat_70_80_wbc_cat_10_bacteria_any_group`
   - 因為 `any_bacteria` 和 group overlap 很明顯，解釋上會比較困難。

2. 所有包含 `pathogen_merged_group` 的 models
   - 因為 `pathogen_merged_group` 和 group overlap 明顯，而且和 bacteria coding 有部分重複。

3. `age_op` 版本 models
   - 可以保留作 sensitivity，但 main text 不需要同時展示 continuous age 和 categorical age 兩套結果。

目前先不改 pipeline，只記錄這個分析判斷。後續可以和 Andreas / Christina / Benedikt 討論後，再決定是否正式把 main model set 收斂成 3 個主要 models。

## Model output QC - 結案報告內容

這一段 QC 的目的，是確認 main model 的結果是否看起來合理，例如 p-value distribution、QQ plot、volcano plot、DMP 數量與方向是否有明顯異常，以及結果是否可能被少數樣本或某個 subgroup 驅動。

目前已經有的 output QC：

1. Volcano plots
   - 每個 main/candidate model 都有。
   - 用來看 effect size 和 statistical significance 是否有不合理的極端點。
   - 位置：
     - `04_results/dmp/figures/main/05_candidate_models/03_volcano_*.pdf`

2. P-value histograms
   - 每個 main/candidate model 都有。
   - 用來看 p-value distribution 是否有明顯 inflation 或奇怪形狀。
   - 位置：
     - `04_results/dmp/figures/main/05_candidate_models/04_pvalue_histogram_*.pdf`

3. QQ plots
   - 每個 main/candidate model 都有。
   - 用來看整體 test statistic 是否有 inflation。
   - 位置：
     - `04_results/dmp/figures/main/05_candidate_models/05_QQplot_*.pdf`

4. Top50 heatmaps
   - 每個 main/candidate model 都有。
   - 用來看 top CpGs 是否主要由少數樣本或某個 subgroup 拉動。
   - 位置：
     - `04_results/dmp/figures/main/05_candidate_models/06_top50_heatmap_*.pdf`

5. Top CpG boxplots
   - 目前 main model 有 top CpG boxplots。
   - 用來看 top CpGs 在 group 間的分布是否合理，是否被少數極端 sample 拉動。
   - 位置：
     - `04_results/dmp/figures/main/03_main_model/05_main_topCpG_boxplots.pdf`

6. DMP count summary
   - 所有 current main/candidate models 目前都是 `FDR < 0.05 = 0`。
   - 位置：
     - `04_results/dmp/data/main/candidate_models/comparison/DMP_candidate_main_summary_wide.tsv`

目前解讀：

Model output QC 目前沒有看到「大量 DMP」或明顯 p-value inflation 的危險訊號。相反地，main models 的 signal 整體偏弱；這和 sample QC / probe QC 的結果一致，目前沒有明顯證據支持結果是由 technical artifact 造成大量 false positives。

但 Andreas 提到的「少數 outlier samples 可能影響 model」這件事，目前還沒有用 formal sensitivity analysis 完整回答。比較合理的下一步是跑一組 sensitivity models，例如：

```text
full data
vs
exclude 60, 61, 69
```

然後比較：

- DMP 數量是否改變
- top CpG ranking 是否穩定
- logFC 方向是否一致
- p-value distribution / QQ plot 是否改善或惡化

給 Andreas 的簡短結論可以寫成：

The current model output QC already includes volcano plots, p-value histograms, QQ plots, top-CpG heatmaps, top-CpG boxplots, and DMP count summaries. These outputs do not suggest strong p-value inflation or an artifact-driven excess of DMPs; rather, the main signal appears weak across models. However, to directly address whether a few samples may drive or weaken the models, we should add a formal sensitivity analysis comparing the full dataset with models excluding the main suspicious samples, especially `60`, `61`, and `69`.
