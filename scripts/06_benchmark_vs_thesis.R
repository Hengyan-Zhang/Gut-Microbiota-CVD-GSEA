# ==============================================================================
# Stage 06: Track A/B audit, synthetic truth check, and thesis benchmark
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

controlled <- readRDS(processed_path(mode_cfg, "controlled_results.rds"))
gene_scores <- readRDS(processed_path(mode_cfg, "gene_scores.rds"))
gene_set_objects <- readRDS(processed_path(mode_cfg, "gene_sets.rds"))
results_dt <- rbindlist(controlled, use.names = TRUE, fill = TRUE)
truth <- read_truth_metrics(mode_cfg$data_root)
truth_value <- function(metric_key) {
  if (nrow(truth) == 0L || !metric_key %in% truth$key) return(NA_character_)
  truth[key == metric_key, value][[1L]]
}

track_a <- results_dt[track_label == "trackA_legacy"]
track_b <- results_dt[track_label == "trackB_dedup_circular"]
comparison <- merge(
  track_a[, .(
    trait_id, microbe,
    nes_trackA = nes,
    p_emp_trackA = p_emp,
    fdr_bh_trackA = fdr_bh_studywide
  )],
  track_b[, .(
    trait_id, microbe,
    nes_trackB = nes,
    p_emp_trackB = p_emp,
    fdr_bh_trackB = fdr_bh_studywide
  )],
  by = c("trait_id", "microbe"),
  all = TRUE
)
comparison[, nes_ratio_A_over_B := nes_trackA / nes_trackB]
data.table::fwrite(
  comparison,
  table_path(mode_cfg, "trackA_vs_trackB_comparison.tsv"),
  sep = "\t",
  quote = FALSE
)

signal_taxon <- truth_value("signal_taxon")
trap_taxon <- truth_value("trap_taxon")
trap_row <- comparison[microbe == trap_taxon]
signal_row <- track_b[microbe == signal_taxon]
ranked_track_b <- track_b[, .(
  microbe,
  p_emp,
  empirical_rank = frank(p_emp, ties.method = "min")
)]
signal_rank <- ranked_track_b[microbe == signal_taxon, empirical_rank]
trap_inflation <- if (nrow(trap_row) > 0L) trap_row$nes_ratio_A_over_B[[1L]] else NA_real_
trap_b_p <- if (nrow(trap_row) > 0L) trap_row$p_emp_trackB[[1L]] else NA_real_

phase3_metrics <- data.table(
  metric = c(
    "planted_signal_taxon",
    "planted_signal_fdr_bh_studywide",
    "planted_signal_p_emp",
    "planted_signal_rank",
    "trap_taxon",
    "trap_nes_trackA",
    "trap_nes_trackB",
    "trap_nes_inflation_ratio_A_over_B",
    "trap_trackB_p_emp",
    "trap_trackB_controlled",
    "n_trackA_significant",
    "n_trackB_significant"
  ),
  value = c(
    signal_taxon,
    if (nrow(signal_row) > 0L) signal_row$fdr_bh_studywide[[1L]] else NA_real_,
    if (nrow(signal_row) > 0L) signal_row$p_emp[[1L]] else NA_real_,
    if (length(signal_rank) > 0L) signal_rank[[1L]] else NA_integer_,
    trap_taxon,
    if (nrow(trap_row) > 0L) trap_row$nes_trackA[[1L]] else NA_real_,
    if (nrow(trap_row) > 0L) trap_row$nes_trackB[[1L]] else NA_real_,
    trap_inflation,
    trap_b_p,
    is.finite(trap_b_p) && trap_b_p >= config$params$type1_error$alpha,
    sum(track_a$sig_fdr_studywide %in% TRUE),
    sum(track_b$sig_fdr_studywide %in% TRUE)
  )
)
data.table::fwrite(
  phase3_metrics,
  table_path(mode_cfg, "phase3_verification.tsv"),
  sep = "\t",
  quote = FALSE
)

reference_dir <- "data/legacy_reference"
table2_path <- file.path(reference_dir, "thesis_table2_results.csv")
table3_path <- file.path(reference_dir, "thesis_table3_genes.csv")
benchmark_parts <- list()

if (file.exists(table2_path)) {
  thesis_gsea <- data.table::fread(table2_path, showProgress = FALSE)
  data.table::setnames(thesis_gsea, "microbe_clean", "microbe")
  thesis_gsea[, microbe := trimws(as.character(microbe))]
  thesis_gsea <- thesis_gsea[, .(
    thesis_nes = max(nes_thesis, na.rm = TRUE),
    thesis_p = min(p_thesis_num, na.rm = TRUE),
    thesis_disease_cn = disease_cn[[1L]]
  ), by = .(trait_id, microbe)]
  benchmark_parts[["gsea"]] <- merge(
    merge(
      thesis_gsea,
      track_a[, .(
        trait_id, microbe,
        trackA_NES = nes,
        trackA_p_emp = p_emp,
        trackA_fdr_bh = fdr_bh_studywide,
        trackA_fdr_perm = fdr_perm_studywide
      )],
      by = c("trait_id", "microbe"),
      all.x = TRUE
    ),
    track_b[, .(
      trait_id, microbe,
      trackB_NES = nes,
      trackB_p_emp = p_emp,
      trackB_fdr_bh = fdr_bh_studywide,
      trackB_fdr_perm = fdr_perm_studywide
    )],
    by = c("trait_id", "microbe"),
    all.x = TRUE
  )
  benchmark_parts$gsea[, `:=`(
    benchmark_type = "thesis_table2_gsea",
    recovered_trackA_nominal =
      is.finite(trackA_p_emp) & trackA_p_emp < config$params$type1_error$alpha,
    recovered_trackB_studywide =
      is.finite(trackB_fdr_bh) &
        trackB_fdr_bh < config$params$type1_error$fdr_threshold,
    recovered_trackB_permutation =
      is.finite(trackB_fdr_perm) &
        trackB_fdr_perm < config$params$type1_error$fdr_threshold
  )]
}

if (file.exists(table3_path)) {
  thesis_genes <- data.table::fread(table3_path, showProgress = FALSE)
  data.table::setnames(thesis_genes, "microbe_clean", "microbe")
  benchmark_parts[["genes"]] <- rbindlist(lapply(
    seq_len(nrow(thesis_genes)),
    function(i) {
      microbe <- trimws(thesis_genes$microbe[[i]])
      archived <- unique(strsplit(thesis_genes$genes_thesis[[i]], ";", fixed = TRUE)[[1L]])
      rebuilt_sets <- gene_set_objects$trackB_primary$trackB_gene_sets
      rebuilt <- if (microbe %in% names(rebuilt_sets)) {
        unique(as.character(rebuilt_sets[[microbe]]))
      } else {
        character()
      }
      overlap <- intersect(archived, rebuilt)
      data.table(
        benchmark_type = "thesis_table3_gene_membership",
        trait_id = NA_character_,
        microbe = microbe,
        thesis_genes = paste(archived, collapse = ";"),
        trackB_genes = paste(rebuilt, collapse = ";"),
        n_thesis_genes = length(archived),
        n_trackB_genes = length(rebuilt),
        n_overlap = length(overlap),
        gene_jaccard = if (length(union(archived, rebuilt)) > 0L) {
          length(overlap) / length(union(archived, rebuilt))
        } else {
          NA_real_
        }
      )
    }
  ), use.names = TRUE, fill = TRUE)
}

benchmark <- if (length(benchmark_parts) > 0L) {
  rbindlist(benchmark_parts, use.names = TRUE, fill = TRUE)
} else {
  data.table(
    benchmark_type = "unavailable",
    mode = args$mode,
    message = "Thesis reference tables are not present."
  )
}
benchmark[, mode := args$mode]
data.table::fwrite(
  benchmark,
  table_path(mode_cfg, "benchmark_vs_thesis.tsv"),
  sep = "\t",
  quote = FALSE
)

# Independent cross-validation against clusterProfiler's fgsea backend.
track_b_sets <- gene_set_objects$trackB_primary$trackB_gene_sets
term2gene <- rbindlist(lapply(names(track_b_sets), function(taxon) {
  data.table(
    term = taxon,
    gene = unique(as.character(track_b_sets[[taxon]]))
  )
}), use.names = TRUE, fill = TRUE)
term2name <- unique(term2gene[, .(term = term, name = term)])

cp_results <- list()
crosscheck_rows <- list()
trait_ids <- unique(controlled$trackB_dedup_circular$trait_id)
for (trait_id in trait_ids) {
  gene_dt <- gene_scores$protein_coding$simes_z[[trait_id]]
  keep <- is.finite(gene_dt[["score"]])
  ranked <- data.table(
    gene_name = gene_dt[["gene_name"]][keep],
    score = gene_dt[["score"]][keep]
  )
  ranked <- ranked[order(-ranked[["score"]], ranked[["gene_name"]])]
  ranked <- ranked[!duplicated(ranked[["gene_name"]])]
  gene_list <- stats::setNames(ranked$score, ranked$gene_name)
  set.seed(as.integer(config$params$project$seed))
  cp_obj <- tryCatch(
    clusterProfiler::GSEA(
      geneList = gene_list,
      exponent = config$params$gsea$weight_p,
      minGSSize = config$params$gene_set_construction$min_gene_set_size,
      maxGSSize = config$params$gene_set_construction$max_gene_set_size,
      eps = 0,
      pvalueCutoff = 1,
      pAdjustMethod = config$params$type1_error$bh_method,
      TERM2GENE = as.data.frame(term2gene),
      TERM2NAME = as.data.frame(term2name),
      verbose = FALSE,
      seed = FALSE,
      scoreType = "pos"
    ),
    error = function(e) e
  )
  if (inherits(cp_obj, "error")) {
    crosscheck_rows[[trait_id]] <- data.table(
      trait_id = trait_id,
      microbe = NA_character_,
      crosscheck_status = paste("error:", conditionMessage(cp_obj)),
      clusterProfiler_NES = NA_real_,
      clusterProfiler_enrichmentScore = NA_real_,
      clusterProfiler_pvalue = NA_real_,
      clusterProfiler_p_adjust = NA_real_,
      clusterProfiler_setSize = NA_integer_,
      clusterProfiler_eps = 0
    )
    next
  }
  cp_results[[trait_id]] <- cp_obj
  cp_table <- as.data.table(as.data.frame(cp_obj))
  if (nrow(cp_table) == 0L) next
  cp_table[, trait_id := trait_id]
  crosscheck_rows[[trait_id]] <- cp_table[, .(
    trait_id,
    microbe = ID,
    clusterProfiler_NES = NES,
    clusterProfiler_enrichmentScore = enrichmentScore,
    clusterProfiler_pvalue = pvalue,
    clusterProfiler_p_adjust = p.adjust,
    clusterProfiler_setSize = setSize,
    crosscheck_status = "success",
    clusterProfiler_eps = 0
  )]
}
crosscheck_cp <- rbindlist(
  crosscheck_rows,
  use.names = TRUE,
  fill = TRUE
)
if (nrow(crosscheck_cp) == 0L) {
  crosscheck_cp <- data.table(
    trait_id = character(), microbe = character(),
    clusterProfiler_NES = numeric(), clusterProfiler_enrichmentScore = numeric(),
    clusterProfiler_pvalue = numeric(), clusterProfiler_p_adjust = numeric(),
    clusterProfiler_setSize = integer(), crosscheck_status = character(),
    clusterProfiler_eps = numeric()
  )
}
our_primary <- track_b[, .(
  trait_id, microbe, our_ES = es, our_NES = nes,
  our_p_emp = p_emp, our_fdr_bh = fdr_bh_studywide
)]
crosscheck <- merge(
  our_primary,
  crosscheck_cp,
  by = c("trait_id", "microbe"),
  all = TRUE
)
crosscheck[, `:=`(
  NES_difference = our_NES - clusterProfiler_NES,
  nominal_significant_both =
    our_p_emp < config$params$type1_error$alpha &
      clusterProfiler_pvalue < config$params$type1_error$alpha
)]
data.table::fwrite(
  crosscheck,
  table_path(mode_cfg, "independent_gsea_crosscheck.tsv"),
  sep = "\t",
  quote = FALSE
)

significant_entries <- track_b[sig_fdr_studywide %in% TRUE]
significant_entries[, gseaplot_path := NA_character_]
if (nrow(significant_entries) > 0L) {
  for (i in seq_len(nrow(significant_entries))) {
    trait_id <- significant_entries$trait_id[[i]]
    taxon <- significant_entries$microbe[[i]]
    cp_obj <- cp_results[[trait_id]]
    if (is.null(cp_obj) || !taxon %in% as.data.frame(cp_obj)$ID) next
    safe_name <- gsub("[^A-Za-z0-9._-]+", "_", paste(trait_id, taxon, sep = "__"))
    output_file <- figure_path(
      mode_cfg,
      paste0("gseaplot2_", safe_name, ".pdf")
    )
    plot <- enrichplot::gseaplot2(
      cp_obj,
      geneSetID = taxon,
      title = paste(trait_id, taxon, sep = " | ")
    )
    ggsave(output_file, plot = plot, width = 8, height = 6, dpi = 300)
    significant_entries$gseaplot_path[[i]] <- output_file
  }
}
data.table::fwrite(
  significant_entries,
  table_path(mode_cfg, "significant_gseaplot_manifest.tsv"),
  sep = "\t",
  quote = FALSE
)

heatmap_dt <- comparison[
  microbe %in% unique(c(
    track_a[, head(microbe[order(p_emp)], 10L)],
    track_b[, head(microbe[order(p_emp)], 10L)]
  ))
]
heatmap_detail <- melt(
  heatmap_dt,
  id.vars = c("trait_id", "microbe"),
  measure.vars = c("nes_trackA", "nes_trackB"),
  variable.name = "track",
  value.name = "nes"
)
heatmap_detail[, track_label := factor(
  track,
  levels = c("nes_trackA", "nes_trackB"),
  labels = c("Track A (legacy)", "Track B (deduplicated)")
)]
heatmap_plot <- ggplot(
  heatmap_detail,
  aes(x = track_label, y = microbe, fill = nes)
) +
  geom_tile(color = "white", linewidth = 0.5) +
  geom_text(aes(label = sprintf("%.2f", nes)), size = 2.8) +
  scale_fill_gradient2(
    low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 1
  ) +
  labs(
    title = "Microbiota-CVD GSEA: Track A vs Track B",
    subtitle = "Values are normalized enrichment scores (NES)",
    x = NULL,
    y = "Microbiota taxon",
    fill = "NES"
  ) +
  theme_bw(base_size = 11) +
  theme(
    panel.grid = element_blank(),
    axis.text.x = element_text(angle = 20, hjust = 1)
  )
ggsave(
  figure_path(mode_cfg, "fig1_gsea_heatmap_trackA_vs_trackB.pdf"),
  heatmap_plot,
  width = 7,
  height = 6,
  dpi = 300
)

pipeline_log(
  "Benchmark complete: trap NES ratio A/B = ",
  sprintf("%.3f", trap_inflation),
  "; Track B trap p = ",
  sprintf("%.4g", trap_b_p),
  "."
)
