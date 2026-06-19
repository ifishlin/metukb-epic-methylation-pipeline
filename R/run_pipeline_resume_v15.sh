#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CONFIG="${SCRIPT_DIR}/00_project_config.R"
LOG_DIR="${SCRIPT_DIR}/logs_pipeline"
RESUME=1
RSCRIPT_BIN="${RSCRIPT_BIN:-Rscript}"

usage() {
  cat <<'USAGE'
Usage:
  bash run_pipeline_resume_v15.sh [--no-resume] [--log-dir PATH] [--help]

Options:
  --no-resume      Re-run every step even if expected output files already exist.
  --log-dir PATH   Directory for per-step log files.
  --help           Show this help message.
USAGE
}

while [[ $# -gt 0 ]]; do
  case "$1" in
    --no-resume)
      RESUME=0
      shift
      ;;
    --log-dir)
      if [[ $# -lt 2 ]]; then
        echo "ERROR: --log-dir requires a path." >&2
        exit 1
      fi
      LOG_DIR="$2"
      shift 2
      ;;
    --help|-h)
      usage
      exit 0
      ;;
    *)
      echo "ERROR: Unknown option: $1" >&2
      usage >&2
      exit 1
      ;;
  esac
done

mkdir -p "${LOG_DIR}"

fail() {
  echo "ERROR: $*" >&2
  exit 1
}

info() {
  echo "$*"
}

rpath() {
  local expr="$1"
  "${RSCRIPT_BIN}" -e "suppressMessages(source('${CONFIG}')); cat(${expr})"
}

check_command() {
  command -v "$1" >/dev/null 2>&1 || fail "Required command not found: $1"
}

check_file() {
  local file="$1"
  [[ -f "${file}" ]] || fail "Expected output not found: ${file}"
}

all_outputs_exist() {
  local f
  for f in "$@"; do
    if [[ ! -f "${f}" ]]; then
      return 1
    fi
  done
  return 0
}

print_outputs() {
  local f
  for f in "$@"; do
    echo "  - ${f}"
  done
}

run_step() {
  local step_label="$1"
  local script="$2"
  shift 2
  local outputs=("$@")
  local log_file="${LOG_DIR}/${step_label}.log"

  [[ -f "${SCRIPT_DIR}/${script}" ]] || fail "Script not found: ${SCRIPT_DIR}/${script}"

  echo ""
  echo "=================================================="
  echo "Step: ${step_label}"
  echo "Script: ${script}"
  echo "Log: ${log_file}"
  echo "=================================================="
  echo "Required outputs:"
  print_outputs "${outputs[@]}"

  if [[ "${RESUME}" -eq 1 ]] && all_outputs_exist "${outputs[@]}"; then
    echo "SKIP: all required outputs already exist."
    return 0
  fi

  if ! "${RSCRIPT_BIN}" "${SCRIPT_DIR}/${script}" >"${log_file}" 2>&1; then
    echo "ERROR: ${script} failed. Last 60 log lines:" >&2
    tail -n 60 "${log_file}" >&2 || true
    exit 1
  fi

  local f
  for f in "${outputs[@]}"; do
    check_file "${f}"
    echo "OK: ${f}"
  done

  echo "Finished ${script}"
}

check_command "${RSCRIPT_BIN}"
[[ -f "${CONFIG}" ]] || fail "Config file not found: ${CONFIG}"

info "Pipeline started"
info "Script directory: ${SCRIPT_DIR}"
info "Config file: ${CONFIG}"
info "Log directory: ${LOG_DIR}"
info "Resume mode: ${RESUME}"

# -----------------------------
# Resolve expected outputs from config
# -----------------------------
STEP01_OUT1="$(rpath 'file.path(dirs$bead_qc_dir, "probe_bead_mapping_probe_level_small.tsv")')"
STEP01_OUT2="$(rpath 'file.path(dirs$bead_qc_dir, "qc_summary_bead_count_probe_level.tsv")')"
STEP01_OUT3="$(rpath 'files$probe_bead_qc_file')"

STEP02_OUT1="$(rpath 'files$mval_rds')"
STEP02_OUT2="$(rpath 'files$beta_file')"
STEP02_OUT3="$(rpath 'files$targets_filtered_rds')"
STEP02_OUT4="$(rpath 'file.path(dirs$methylation_dir, "preprocessing_summary.tsv")')"

STEP02B_OUT1="$(rpath 'file.path(dirs$pca_qc_dir, "tables", "pca_scores_all_probes.tsv")')"
STEP02B_OUT2="$(rpath 'file.path(dirs$pca_qc_dir, "tables", "pca_variance_top5pct_variable.tsv")')"
STEP02B_OUT3="$(rpath 'file.path(dirs$pca_qc_dir, "figures", "all_probes", "00_overview_all_probes.pdf")')"
STEP02B_OUT4="$(rpath 'file.path(dirs$pca_qc_dir, "figures", "top5pct_variable", "00_overview_top5pct_variable.pdf")')"
STEP02B_OUT5="$(rpath 'file.path(dirs$pca_qc_dir, "figures", "all_probes", "02_all_probes_PC1_PC2_by_bacteria_aggressive_group.pdf")')"
STEP02B_OUT6="$(rpath 'file.path(dirs$pca_qc_dir, "figures", "all_probes", "02_all_probes_PC1_PC2_by_bacteria_any_group.pdf")')"
STEP02B_OUT7="$(rpath 'file.path(dirs$pca_qc_dir, "figures", "top5pct_variable", "02_top5pct_variable_PC1_PC2_by_bacteria_aggressive_group.pdf")')"
STEP02B_OUT8="$(rpath 'file.path(dirs$pca_qc_dir, "figures", "top5pct_variable", "02_top5pct_variable_PC1_PC2_by_bacteria_any_group.pdf")')"

STEP03_OUT1="$(rpath 'files$pbmc_reference_file')"
STEP03_OUT2="$(rpath 'file.path(dirs$reference_dir, "pbmc_5cell_reference_selected_info.tsv")')"
STEP03_OUT3="$(rpath 'file.path(dirs$reference_dir, "pbmc_5cell_reference_candidates_summary.tsv")')"
STEP03_OUT4="$(rpath 'file.path(dirs$reference_dir, "pbmc_5cell_reference_selected_cor_matrix.tsv")')"

STEP04_OUT1="$(rpath 'files$fractions_file')"
STEP04_OUT2="$(rpath 'files$fractions_rds')"
STEP04_OUT3="$(rpath 'file.path(dirs$fractions_dir, "fraction_summary.tsv")')"

STEP04A_OUT1="$(rpath 'file.path(dirs$figures_dir, "pre04_qc_reference_fractions", "01_bead_qc", "01_sample_low_bead_fraction.pdf")')"
STEP04A_OUT2="$(rpath 'file.path(dirs$figures_dir, "pre04_qc_reference_fractions", "02_preprocessing", "01_preprocessing_flow.pdf")')"
STEP04A_OUT3="$(rpath 'file.path(dirs$figures_dir, "pre04_qc_reference_fractions", "03_reference", "01_reference_celltype_counts.pdf")')"
STEP04A_OUT4="$(rpath 'file.path(dirs$figures_dir, "pre04_qc_reference_fractions", "03_reference", "04_selected_reference_correlation_heatmap.pdf")')"
STEP04A_OUT5="$(rpath 'file.path(dirs$figures_dir, "pre04_qc_reference_fractions", "04_fractions", "01_fractions_stacked_by_sample.pdf")')"
STEP04A_OUT6="$(rpath 'file.path(dirs$figures_dir, "pre04_qc_reference_fractions", "plot_manifest_pre04.tsv")')"

STEP05_OUT1="$(rpath 'file.path(dirs$dmp_main_dir, "DMP_main.tsv")')"
STEP05_OUT2="$(rpath 'file.path(dirs$dmp_main_dir, "DMP_main_summary.tsv")')"
STEP05_OUT3="$(rpath 'file.path(dirs$dmp_main_dir, "plot_manifest.tsv")')"
STEP05_OUT4="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "candidate_main_model_registry.tsv")')"
STEP05_OUT5="$(rpath 'file.path(dirs$dmp_main_dir, "candidate_models", "comparison", "DMP_candidate_main_comparison_full.tsv")')"
STEP05_OUT6="$(rpath 'file.path(dirs$dmp_main_dir, "candidate_models", "comparison", "DMP_candidate_main_pairwise_summary.tsv")')"
STEP05_OUT7="$(rpath 'file.path(dirs$dmp_main_dir, "candidate_models", "comparison", "DMP_candidate_main_summary_long.tsv")')"
STEP05_OUT8="$(rpath 'file.path(dirs$dmp_main_dir, "candidate_models", "comparison", "DMP_candidate_main_summary_wide.tsv")')"
STEP05_OUT9="$(rpath 'file.path(dirs$dmp_main_dir, "downstream", "downstream_status.tsv")')"
STEP05_OUT10="$(rpath 'file.path(dirs$dmp_main_dir, "downstream", "enrichment", "gometh_GO_main_top_hits.tsv")')"
STEP05_OUT11="$(rpath 'file.path(dirs$dmp_main_dir, "downstream", "enrichment", "gometh_KEGG_main_top_hits.tsv")')"
STEP05_OUT12="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "derived_feature_definitions.tsv")')"
STEP05_OUT13="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "group_by_age_cat_70_80_counts.tsv")')"
STEP05_OUT14="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "group_by_wbc_cat_10_counts.tsv")')"
STEP05_OUT15="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "group_by_staphylococcus_related_counts.tsv")')"
STEP05_OUT16="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "group_by_pathogen_merged_group_counts.tsv")')"
STEP05_OUT17="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "group_by_bacteria_aggressive_group_counts.tsv")')"
STEP05_OUT18="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "group_by_bacteria_any_group_counts.tsv")')"
STEP05_OUT19="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "pathogen_flags_by_sample.tsv")')"
STEP05_OUT20="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "original_pathogen_long.tsv")')"
STEP05_OUT21="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "group_by_original_pathogen_positive_counts.tsv")')"
STEP05_OUT22="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "pathogen_category_summary.tsv")')"
STEP05_OUT23="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "generated_main_model_registry.tsv")')"
STEP05_OUT24="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "skipped_main_models.tsv")')"
STEP05_OUT25="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "covariate_imbalance_summary_categorical.tsv")')"
STEP05_OUT26="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "covariate_imbalance_summary_numeric.tsv")')"
STEP05_OUT27="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "covariate_spearman_correlation_matrix.tsv")')"
STEP05_OUT28="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "wbc_category_vs_fraction_summary.tsv")')"
STEP05_OUT29="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "model_collinearity_summary.tsv")')"
STEP05_OUT30="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "design_vif_by_model.tsv")')"
STEP05_OUT31="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "probe_cpg_preprocessing_summary.tsv")')"
STEP05_OUT32="$(rpath 'file.path(dirs$dmp_main_dir, "tables", "probe_cpg_final_matrix_qc_summary.tsv")')"
STEP05_CAND1="$(rpath 'file.path(dirs$dmp_main_dir, "candidate_models", "core_age_cat_70_80", "DMP_core_age_cat_70_80.tsv")')"
STEP05_CAND2="$(rpath 'file.path(dirs$dmp_main_dir, "candidate_models", "plus_wbc_age_cat_70_80_wbc_cat_10", "DMP_plus_wbc_age_cat_70_80_wbc_cat_10.tsv")')"
STEP05_CAND3="$(rpath 'file.path(dirs$dmp_main_dir, "candidate_models", "plus_wbc_aggressive_bacteria_age_cat_70_80_wbc_cat_10_bacteria_aggressive_group", "DMP_plus_wbc_aggressive_bacteria_age_cat_70_80_wbc_cat_10_bacteria_aggressive_group.tsv")')"

STEP06_OUT1="$(rpath 'file.path(dirs$dmp_main_fig_dir, "03_main_model", "01_main_volcano.pdf")')"
STEP06_OUT2="$(rpath 'file.path(dirs$dmp_main_fig_dir, "03_main_model", "04_main_top50_heatmap.pdf")')"
STEP06_OUT3="$(rpath 'file.path(dirs$dmp_main_fig_dir, "04_downstream", "04_gometh_GO_top_terms.pdf")')"
STEP06_OUT4="$(rpath 'file.path(dirs$dmp_main_fig_dir, "04_downstream", "05_gometh_KEGG_top_terms.pdf")')"
STEP06_OUT5="$(rpath 'file.path(dirs$dmp_main_fig_dir, "02_covariates", "06_covariate_spearman_correlation_heatmap.pdf")')"
STEP06_OUT6="$(rpath 'file.path(dirs$dmp_main_fig_dir, "02_covariates", "07_categorical_covariate_imbalance_summary.pdf")')"
STEP06_OUT7="$(rpath 'file.path(dirs$dmp_main_fig_dir, "02_covariates", "08_wbc_category_vs_fraction_summary.pdf")')"
STEP06_OUT8="$(rpath 'file.path(dirs$dmp_main_fig_dir, "02_covariates", "09_clean_main_model_max_vif.pdf")')"
STEP06_OUT9="$(rpath 'file.path(dirs$dmp_main_fig_dir, "02_covariates", "12_age_cat_70_80_composition_by_group.pdf")')"
STEP06_OUT10="$(rpath 'file.path(dirs$dmp_main_fig_dir, "02_covariates", "13_wbc_cat_10_composition_by_group.pdf")')"
STEP06_OUT11="$(rpath 'file.path(dirs$dmp_main_fig_dir, "02_covariates", "16_bacteria_aggressive_group_composition_by_group.pdf")')"
STEP06_OUT12="$(rpath 'file.path(dirs$dmp_main_fig_dir, "02_covariates", "18_derived_phenotype_counts_by_group.pdf")')"
STEP06_OUT13="$(rpath 'file.path(dirs$dmp_main_fig_dir, "02_covariates", "20_original_pathogen_positive_counts_by_group.pdf")')"
STEP06_OUT14="$(rpath 'file.path(dirs$dmp_main_fig_dir, "02_covariates", "21_pathogen_flags_by_sample_heatmap.pdf")')"
STEP06_OUT15="$(rpath 'file.path(dirs$dmp_main_fig_dir, "plot_manifest_covariates.tsv")')"
STEP06_OUT16="$(rpath 'file.path(dirs$dmp_main_fig_dir, "01_overview", "03_candidate_main_model_summary.pdf")')"
STEP06_OUT17="$(rpath 'file.path(dirs$dmp_main_fig_dir, "05_candidate_models", "01_candidate_pairwise_summary.pdf")')"
STEP06_OUT18="$(rpath 'file.path(dirs$dmp_main_fig_dir, "05_candidate_models", "02_logFC_core_age_cat_70_80_vs_plus_wbc_age_cat_70_80_wbc_cat_10.pdf")')"
STEP06_OUT19="$(rpath 'file.path(dirs$dmp_main_fig_dir, "05_candidate_models", "03_volcano_core_age_cat_70_80.pdf")')"
STEP06_OUT20="$(rpath 'file.path(dirs$dmp_main_fig_dir, "05_candidate_models", "03_volcano_plus_wbc_age_cat_70_80_wbc_cat_10.pdf")')"
STEP06_OUT21="$(rpath 'file.path(dirs$dmp_main_fig_dir, "05_candidate_models", "03_volcano_plus_wbc_aggressive_bacteria_age_cat_70_80_wbc_cat_10_bacteria_aggressive_group.pdf")')"
STEP06_OUT22="$(rpath 'file.path(dirs$dmp_main_fig_dir, "05_candidate_models", "05_QQplot_core_age_cat_70_80.pdf")')"
STEP06_OUT23="$(rpath 'file.path(dirs$dmp_main_fig_dir, "05_candidate_models", "06_top50_heatmap_plus_wbc_aggressive_bacteria_age_cat_70_80_wbc_cat_10_bacteria_aggressive_group.pdf")')"
STEP06_OUT24="$(rpath 'file.path(dirs$dmp_main_fig_dir, "plot_manifest_candidate_models.tsv")')"

STEP07_OUT1="$(rpath 'file.path(dirs$dmp_exploratory_dir, "exploratory_model_registry.tsv")')"
STEP07_OUT2="$(rpath 'file.path(dirs$dmp_exploratory_dir, "sessionInfo_exploratory.txt")')"
STEP07_OUT3="$(rpath 'file.path(dirs$dmp_exploratory_dir, "wbc", "DMP_wbc.tsv")')"
STEP07_OUT4="$(rpath 'file.path(dirs$dmp_exploratory_dir, "log_wbc", "DMP_log_wbc.tsv")')"

STEP08_OUT1="$(rpath 'file.path(dirs$dmp_exploratory_fig_dir, "01_overview", "01_exploratory_model_summary.pdf")')"
STEP08_OUT2="$(rpath 'file.path(dirs$dmp_exploratory_fig_dir, "plot_manifest_exploratory.tsv")')"

# -----------------------------
# Run pipeline
# -----------------------------
run_step "01_build_probe_bead_qc" \
  "01_build_probe_bead_qc.R" \
  "${STEP01_OUT1}" "${STEP01_OUT2}" "${STEP01_OUT3}"

run_step "02_prepare_methylation_matrices" \
  "02_prepare_methylation_matrices.R" \
  "${STEP02_OUT1}" "${STEP02_OUT2}" "${STEP02_OUT3}" "${STEP02_OUT4}"

run_step "03_run_pca_qc" \
  "03_run_pca_qc.R" \
  "${STEP02B_OUT1}" "${STEP02B_OUT2}" "${STEP02B_OUT3}" "${STEP02B_OUT4}" "${STEP02B_OUT5}" "${STEP02B_OUT6}" "${STEP02B_OUT7}" "${STEP02B_OUT8}"

run_step "04_build_pbmc_reference" \
  "04_build_pbmc_reference.R" \
  "${STEP03_OUT1}" "${STEP03_OUT2}" "${STEP03_OUT3}" "${STEP03_OUT4}"

run_step "05_estimate_pbmc_fractions" \
  "05_estimate_pbmc_fractions.R" \
  "${STEP04_OUT1}" "${STEP04_OUT2}" "${STEP04_OUT3}"

run_step "06_plot_pre_dmp_qc_reference_fractions" \
  "06_plot_pre_dmp_qc_reference_fractions.R" \
  "${STEP04A_OUT1}" "${STEP04A_OUT2}" "${STEP04A_OUT3}" "${STEP04A_OUT4}" "${STEP04A_OUT5}" "${STEP04A_OUT6}"

run_step "07_run_dmp_main_models" \
  "07_run_dmp_main_models.R" \
  "${STEP05_OUT1}" "${STEP05_OUT2}" "${STEP05_OUT3}" "${STEP05_OUT4}" "${STEP05_OUT5}" "${STEP05_OUT6}" "${STEP05_OUT7}" "${STEP05_OUT8}" "${STEP05_OUT9}" "${STEP05_OUT10}" "${STEP05_OUT11}" \
  "${STEP05_OUT12}" "${STEP05_OUT13}" "${STEP05_OUT14}" "${STEP05_OUT15}" "${STEP05_OUT16}" "${STEP05_OUT17}" "${STEP05_OUT18}" "${STEP05_OUT19}" "${STEP05_OUT20}" "${STEP05_OUT21}" "${STEP05_OUT22}" "${STEP05_OUT23}" "${STEP05_OUT24}" \
  "${STEP05_OUT25}" "${STEP05_OUT26}" "${STEP05_OUT27}" "${STEP05_OUT28}" "${STEP05_OUT29}" "${STEP05_OUT30}" "${STEP05_OUT31}" "${STEP05_OUT32}" \
  "${STEP05_CAND1}" "${STEP05_CAND2}" "${STEP05_CAND3}"

run_step "08_plot_dmp_main_models" \
  "08_plot_dmp_main_models.R" \
  "${STEP06_OUT1}" "${STEP06_OUT2}" "${STEP06_OUT3}" "${STEP06_OUT4}" "${STEP06_OUT5}" "${STEP06_OUT6}" \
  "${STEP06_OUT7}" "${STEP06_OUT8}" "${STEP06_OUT9}" "${STEP06_OUT10}" "${STEP06_OUT11}" "${STEP06_OUT12}" "${STEP06_OUT13}" \
  "${STEP06_OUT14}" "${STEP06_OUT15}" "${STEP06_OUT16}" "${STEP06_OUT17}" "${STEP06_OUT18}" "${STEP06_OUT19}" "${STEP06_OUT20}" "${STEP06_OUT21}" "${STEP06_OUT22}" "${STEP06_OUT23}" "${STEP06_OUT24}"

run_step "09_run_dmp_exploratory_models" \
  "09_run_dmp_exploratory_models.R" \
  "${STEP07_OUT1}" "${STEP07_OUT2}" "${STEP07_OUT3}" "${STEP07_OUT4}"

run_step "10_plot_dmp_exploratory_models" \
  "10_plot_dmp_exploratory_models.R" \
  "${STEP08_OUT1}" "${STEP08_OUT2}"

echo ""
echo "All steps finished successfully."
echo "Logs are in: ${LOG_DIR}"
