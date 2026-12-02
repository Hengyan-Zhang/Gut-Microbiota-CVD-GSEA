# Shared configuration, path, logging, and module-loading helpers.

suppressPackageStartupMessages({
  library(yaml)
})

parse_cli_args <- function(args = commandArgs(trailingOnly = TRUE)) {
  parsed <- list(mode = "smoke", force = FALSE)
  i <- 1L
  while (i <= length(args)) {
    arg <- args[[i]]
    if (arg %in% c("--mode", "-m")) {
      if (i == length(args)) stop("Missing value after ", arg)
      parsed$mode <- args[[i + 1L]]
      i <- i + 2L
    } else if (startsWith(arg, "--mode=")) {
      parsed$mode <- sub("^--mode=", "", arg)
      i <- i + 1L
    } else if (arg == "--force") {
      parsed$force <- TRUE
      i <- i + 1L
    } else {
      stop("Unknown command-line argument: ", arg)
    }
  }
  if (!parsed$mode %in% c("smoke", "full")) {
    stop("--mode must be one of: smoke, full")
  }
  parsed
}

load_project_config <- function(config_dir = "config") {
  datasets <- yaml::read_yaml(file.path(config_dir, "datasets.yaml"))
  params <- yaml::read_yaml(file.path(config_dir, "params.yaml"))
  stopifnot(
    !is.null(datasets$reference_annotation),
    !is.null(datasets$microbiota_gwas),
    !is.null(datasets$disease_gwas),
    !is.null(datasets$synthetic_smoke),
    !is.null(params$modes)
  )
  list(datasets = datasets, params = params)
}

get_mode_config <- function(params, mode) {
  mode_cfg <- params$modes[[mode]]
  if (is.null(mode_cfg)) stop("Unsupported mode: ", mode)
  mode_cfg
}

source_core_modules <- function(r_dir = "R") {
  files <- sort(list.files(
    r_dir,
    pattern = "^[0-9]{2}_.*\\.R$",
    full.names = TRUE
  ))
  for (file in files) sys.source(file, envir = globalenv())
  invisible(files)
}

synthetic_disease_config <- function(datasets, data_root) {
  trait <- datasets$synthetic_smoke$disease_trait
  trait$local_file <- file.path(data_root, trait$local_file)
  trait
}

get_disease_configs <- function(datasets, mode, mode_cfg) {
  if (mode == "smoke") {
    return(list(synthetic_disease_config(
      datasets,
      mode_cfg$data_root
    )))
  }

  allowed_roles <- if (isTRUE(mode_cfg$include_sensitivity_traits)) {
    c("primary", "sensitivity")
  } else {
    "primary"
  }
  Filter(
    function(x) x$role %in% allowed_roles,
    datasets$disease_gwas
  )
}

ensure_pipeline_dirs <- function(mode_cfg) {
  dirs <- c(
    mode_cfg$processed_dir,
    file.path(mode_cfg$output_dir, "tables"),
    file.path(mode_cfg$output_dir, "figures"),
    file.path(mode_cfg$output_dir, "logs")
  )
  for (dir in dirs) dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  invisible(dirs)
}

pipeline_log <- function(..., level = "INFO") {
  cat(
    paste0(
    sprintf(
      "[%s] [%s] %s",
      format(Sys.time(), "%Y-%m-%d %H:%M:%S"),
      level,
      paste0(...)
    ),
    "\n"
    )
  )
  flush.console()
}

processed_path <- function(mode_cfg, filename) {
  file.path(mode_cfg$processed_dir, filename)
}

table_path <- function(mode_cfg, filename) {
  file.path(mode_cfg$output_dir, "tables", filename)
}

figure_path <- function(mode_cfg, filename) {
  file.path(mode_cfg$output_dir, "figures", filename)
}

read_truth_metrics <- function(data_root) {
  path <- file.path(data_root, "truth_metrics.tsv")
  if (!file.exists(path)) return(data.table::data.table())
  data.table::fread(path, showProgress = FALSE)
}
