## Shared helpers for reading nested analysis configuration.

#' Read the project analysis config.
#'
#' Loads `config/analysis_config.yml` as a nested R list. The helper keeps YAML
#' package checks in one place so pipeline scripts fail with a clear message.
#'
#' @param config_file Path to the YAML configuration file.
#' @return A nested list parsed from YAML.
read_analysis_config <- function(config_file) {
  if (!requireNamespace("yaml", quietly = TRUE)) {
    stop("Package 'yaml' is required to read analysis_config.yml.", call. = FALSE)
  }
  yaml::yaml.load_file(config_file)
}

#' Get a nested config value with a fallback.
#'
#' Walks a config list by key path and returns `default` when any level is
#' missing. This lets scripts keep backward-compatible defaults while gradually
#' moving parameters into `analysis_config.yml`.
#'
#' @param cfg Nested config list.
#' @param path Character vector of keys, for example `c("dmp", "top_n_save")`.
#' @param default Value returned when the path is absent.
#' @return The config value at `path`, or `default`.
cfg_get <- function(cfg, path, default = NULL) {
  cur <- cfg
  for (key in path) {
    if (is.null(cur) || is.null(cur[[key]])) return(default)
    cur <- cur[[key]]
  }
  cur
}

#' Get a nested config value as a plain vector.
#'
#' Retrieves a config value with `cfg_get()` and flattens YAML lists to an
#' unnamed vector. Use for fields such as covariate names, levels, labels, and
#' candidate marker counts.
#'
#' @param cfg Nested config list.
#' @param path Character vector of keys.
#' @param default Fallback value when the path is absent.
#' @return An unnamed vector, or `NULL` when the value is absent and no default is provided.
cfg_vec <- function(cfg, path, default = NULL) {
  val <- cfg_get(cfg, path, default)
  if (is.null(val)) return(NULL)
  unlist(val, use.names = FALSE)
}
