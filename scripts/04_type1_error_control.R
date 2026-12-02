# ==============================================================================
# Stage 04: Apply within-trait, study-wide, and permutation FDR control
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

source("scripts/utils.R")
source_core_modules()
args <- parse_cli_args()
config <- load_project_config()
mode_cfg <- get_mode_config(config$params, args$mode)
ensure_pipeline_dirs(mode_cfg)

results_by_track <- readRDS(processed_path(mode_cfg, "gsea_results.rds"))
type1_cfg <- config$params$type1_error

controlled <- lapply(names(results_by_track), function(track_name) {
  out <- apply_type1_error_control(
    gsea_list = results_by_track[[track_name]],
    alpha = type1_cfg$alpha,
    fdr_cutoff = type1_cfg$fdr_threshold,
    fdr_suggestive = type1_cfg$fdr_suggestive
  )
  out[, track_label := track_name]
  out
})
names(controlled) <- names(results_by_track)
results_dt <- rbindlist(controlled, use.names = TRUE, fill = TRUE)
saveRDS(controlled, processed_path(mode_cfg, "controlled_results.rds"))
data.table::fwrite(
  results_dt,
  table_path(mode_cfg, "gsea_results_controlled.tsv"),
  sep = "\t",
  quote = FALSE
)
data.table::fwrite(
  results_dt,
  table_path(mode_cfg, "gsea_results_full.tsv"),
  sep = "\t",
  quote = FALSE
)

qq_plot <- plot_qq_calibration(
  results_dt,
  output_path = figure_path(mode_cfg, "fig2_qq_calibration.pdf")
)

calibration <- results_dt[, .(
  n_tests = .N,
  lambda = compute_inflation_lambda(p_emp),
  nominal_hits = sum(sig_nominal, na.rm = TRUE),
  bh_within_hits = sum(sig_fdr_within, na.rm = TRUE),
  bh_studywide_hits = sum(sig_fdr_studywide, na.rm = TRUE),
  permutation_studywide_hits = sum(sig_perm_studywide, na.rm = TRUE)
), by = track_label]
data.table::fwrite(
  calibration,
  table_path(mode_cfg, "null_calibration.tsv"),
  sep = "\t",
  quote = FALSE
)

pipeline_log(
  "Multiple-testing control complete: ",
  nrow(results_dt),
  " trait x taxon x track tests."
)
