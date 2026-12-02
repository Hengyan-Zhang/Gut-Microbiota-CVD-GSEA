# ==============================================================================
# Stage 01: Read, QC, and harmonize disease GWAS summary statistics
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

source("scripts/utils.R")
source_core_modules()
args <- parse_cli_args()
config <- load_project_config()
mode_cfg <- get_mode_config(config$params, args$mode)
ensure_pipeline_dirs(mode_cfg)

trait_configs <- get_disease_configs(
  config$datasets,
  args$mode,
  mode_cfg
)
pipeline_log("QC stage processing ", length(trait_configs), " trait(s).")

qc_list <- list()
trait_manifest <- list()
for (trait_cfg in trait_configs) {
  pipeline_log("Reading and QC-filtering trait: ", trait_cfg$trait_id)
  result <- read_disease_gwas(
    trait_cfg = trait_cfg,
    qc_cfg = config$params$gwas_qc,
    autosomes_only = config$params$project$autosomes_only,
    n_threads = config$params$project$n_workers
  )
  qc_list[[trait_cfg$trait_id]] <- result$qc
  output_file <- processed_path(
    mode_cfg,
    paste0("gwas_", trait_cfg$trait_id, ".rds")
  )
  analysis_data <- result$data[, .(rsid, chr, pos, z_robust, p)]
  saveRDS(
    list(data = analysis_data, qc = result$qc),
    output_file
  )
  trait_manifest[[trait_cfg$trait_id]] <- data.table(
    trait_id = trait_cfg$trait_id,
    trait_label = trait_cfg$trait_label,
    role = trait_cfg$role,
    format = trait_cfg$format,
    processed_file = output_file,
    n_snps = nrow(analysis_data)
  )
  rm(result, analysis_data)
  invisible(gc())
}

qc_summary <- rbindlist(qc_list, use.names = TRUE, fill = TRUE)
trait_manifest_dt <- rbindlist(
  trait_manifest,
  use.names = TRUE,
  fill = TRUE
)
saveRDS(
  trait_manifest_dt,
  processed_path(mode_cfg, "trait_manifest.rds")
)
data.table::fwrite(
  qc_summary,
  table_path(mode_cfg, "gwas_qc_summary.tsv"),
  sep = "\t",
  quote = FALSE
)
data.table::fwrite(
  trait_manifest_dt,
  table_path(mode_cfg, "gwas_trait_manifest.tsv"),
  sep = "\t",
  quote = FALSE
)
pipeline_log(
  "QC complete: ",
  sum(qc_summary$n_snps_final),
  " analyzable SNP rows across ",
  nrow(qc_summary),
  " trait(s)."
)
