#!/usr/bin/env Rscript

## Preview helper for config-driven main-model generation.
## This script is not called by the pipeline runner.

suppressPackageStartupMessages({
  library(data.table)
})

get_script_dir <- function() {
  args <- commandArgs(trailingOnly = FALSE)
  file_arg <- "--file="
  path <- sub(file_arg, "", args[grep(file_arg, args)])
  if (length(path) > 0) {
    return(normalizePath(dirname(path[1]), winslash = "/", mustWork = FALSE))
  }
  normalizePath(getwd(), winslash = "/", mustWork = FALSE)
}

script_dir <- get_script_dir()
project_root <- normalizePath(file.path(script_dir, "..", ".."), winslash = "/", mustWork = FALSE)

source(file.path(project_root, "R", "lib", "utils_config.R"))
source(file.path(project_root, "R", "lib", "utils_model_generation.R"))

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(flag, default = NULL) {
  hit <- match(flag, args)
  if (is.na(hit) || hit == length(args)) return(default)
  args[[hit + 1]]
}

config_file <- get_arg("--config", file.path(project_root, "config", "analysis_config.yml"))
outdir <- get_arg("--outdir", file.path(project_root, "03_derived", "model_generation_preview"))

read_tsv <- function(file) {
  fread(file, sep = "\t", header = TRUE, data.table = FALSE)
}

write_tsv <- function(x, file) {
  dir.create(dirname(file), recursive = TRUE, showWarnings = FALSE)
  write.table(x, file = file, sep = "\t", quote = FALSE, row.names = FALSE)
}

cfg <- read_analysis_config(config_file)
pheno <- read_tsv(file.path(project_root, cfg$metadata$phenotype_file))
fractions <- read_tsv(file.path(project_root, cfg$fractions$source))

sample_col <- cfg$metadata$sample_id_col
analysis_df <- merge(pheno, fractions, by = sample_col, all = FALSE, sort = FALSE)
analysis_df <- apply_config_feature_specs(analysis_df, cfg)
analysis_df <- apply_config_derived_features(analysis_df, cfg)

registry <- generate_main_model_registry(cfg)
validation <- validate_generated_models(registry, analysis_df)
registry_checked <- merge(registry, validation, by = "model_name", all.x = TRUE, sort = FALSE)
skipped <- registry_checked[registry_checked$status != "run", , drop = FALSE]

write_tsv(registry_checked, file.path(outdir, "generated_main_model_registry.tsv"))
write_tsv(skipped, file.path(outdir, "skipped_main_models.tsv"))

cat("Config: ", config_file, "\n", sep = "")
cat("Output: ", outdir, "\n", sep = "")
cat("Generated models: ", nrow(registry_checked), "\n", sep = "")
cat("Runnable models: ", sum(registry_checked$status == "run"), "\n", sep = "")
cat("Skipped models: ", nrow(skipped), "\n", sep = "")
print(registry_checked[, c("model_name", "status", "reason", "formula")], row.names = FALSE)
