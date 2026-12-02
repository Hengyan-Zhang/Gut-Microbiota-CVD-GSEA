#!/usr/bin/env Rscript
# ==============================================================================
# End-to-end orchestration with mandatory Phase 3 smoke-gate assertions
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

source("scripts/utils.R")
args <- parse_cli_args()
config <- load_project_config()
mode_cfg <- get_mode_config(config$params, args$mode)
ensure_pipeline_dirs(mode_cfg)

log_path <- file.path(mode_cfg$output_dir, "logs", "run_all.log")
log_connection <- file(log_path, open = "wt")
sink(log_connection, split = TRUE, type = "output")
on.exit({
  sink(type = "output")
  close(log_connection)
}, add = TRUE)

stage_scripts <- c(
  "scripts/00_download_data.R",
  "scripts/01_qc_and_harmonize_gwas.R",
  "scripts/02_build_microbiota_sets.R",
  "scripts/03_run_microbiota_gsea.R",
  "scripts/04_type1_error_control.R",
  "scripts/05_run_go_kegg_enrichment.R",
  "scripts/06_benchmark_vs_thesis.R"
)

pipeline_log("Starting pipeline mode=", args$mode)
stage_times <- numeric(length(stage_scripts))
names(stage_times) <- basename(stage_scripts)
for (i in seq_along(stage_scripts)) {
  stage <- stage_scripts[[i]]
  pipeline_log("BEGIN ", stage)
  start_time <- proc.time()[["elapsed"]]
  sys.source(stage, envir = new.env(parent = globalenv()))
  stage_times[[i]] <- proc.time()[["elapsed"]] - start_time
  pipeline_log(
    "END ", stage,
    " (", sprintf("%.2f", stage_times[[i]]), " s)"
  )
}

required_files <- c(
  table_path(mode_cfg, "gwas_qc_summary.tsv"),
  processed_path(mode_cfg, "microbiota_sets_trackB.gmt"),
  table_path(mode_cfg, "gene_set_audit.tsv"),
  table_path(mode_cfg, "nested_taxon_duplicates.tsv"),
  table_path(mode_cfg, "gsea_results_controlled.tsv"),
  table_path(mode_cfg, "gsea_results_full.tsv"),
  table_path(mode_cfg, "gene_coverage_audit.tsv"),
  table_path(mode_cfg, "go_kegg_enrichment.tsv"),
  table_path(mode_cfg, "locus_collapse_audit.tsv"),
  table_path(mode_cfg, "independent_gsea_crosscheck.tsv"),
  table_path(mode_cfg, "significant_gseaplot_manifest.tsv"),
  table_path(mode_cfg, "trackA_vs_trackB_comparison.tsv"),
  table_path(mode_cfg, "phase3_verification.tsv"),
  figure_path(mode_cfg, "fig1_gsea_heatmap_trackA_vs_trackB.pdf"),
  figure_path(mode_cfg, "fig2_qq_calibration.pdf"),
  figure_path(mode_cfg, "fig3_go_kegg_dotplot.pdf")
)
missing_files <- required_files[!file.exists(required_files)]
if (length(missing_files) > 0L) {
  stop("Pipeline did not create required outputs: ", paste(missing_files, collapse = ", "))
}

if (args$mode == "smoke") {
  metrics <- data.table::fread(
    table_path(mode_cfg, "phase3_verification.tsv"),
    showProgress = FALSE
  )
  metric_value <- function(key) {
    value <- metrics[metric == key, value]
    if (length(value) == 0L) return(NA_real_)
    suppressWarnings(as.numeric(value[[1L]]))
  }

  planted_fdr <- metric_value("planted_signal_fdr_bh_studywide")
  planted_rank <- metric_value("planted_signal_rank")
  trap_ratio <- metric_value("trap_nes_inflation_ratio_A_over_B")
  trap_p <- metric_value("trap_trackB_p_emp")

  if (!is.finite(planted_fdr) ||
      planted_fdr >= config$params$type1_error$fdr_threshold) {
    stop("Phase 3 gate failed: planted signal did not pass study-wide BH FDR < 0.05.")
  }
  if (!is.finite(planted_rank) || planted_rank != 1) {
    stop("Phase 3 gate failed: planted signal did not rank first.")
  }
  if (!is.finite(trap_ratio) || trap_ratio < 1.10) {
    stop("Phase 3 gate failed: Track A trap NES was not inflated by at least 10%.")
  }
  if (!is.finite(trap_p) || trap_p < config$params$type1_error$alpha) {
    stop("Phase 3 gate failed: Track B duplicate trap remained significant.")
  }

  pipeline_log(
    "PHASE 3 GATE PASS: ",
    "planted FDR = ", sprintf("%.6g", planted_fdr),
    ", planted rank = ", as.integer(planted_rank),
    ", trap NES A/B = ", sprintf("%.3f", trap_ratio),
    ", Track B trap p = ", sprintf("%.6g", trap_p),
    "."
  )
}

timing <- data.table(
  stage = names(stage_times),
  elapsed_seconds = as.numeric(stage_times)
)
data.table::fwrite(
  timing,
  table_path(mode_cfg, "runtime_by_stage.tsv"),
  sep = "\t",
  quote = FALSE
)
pipeline_log("Pipeline complete. Log: ", log_path)
