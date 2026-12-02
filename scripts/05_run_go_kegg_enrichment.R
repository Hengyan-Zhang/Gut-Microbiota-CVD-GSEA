# ==============================================================================
# Stage 05: Run GO/KEGG ORA and locus-collapse sensitivity analysis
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
set_objects <- readRDS(processed_path(mode_cfg, "gene_sets.rds"))
primary_track <- "trackB_dedup_circular"
if (!primary_track %in% names(controlled)) {
  primary_track <- names(controlled)[[1L]]
}

primary_results <- controlled[[primary_track]]
significant_taxa <- primary_results[
  sig_fdr_studywide %in% TRUE,
  unique(microbe)
]
dedup_sets <- set_objects$trackB_primary$trackB_gene_sets
focus_taxa <- intersect(
  config$params$functional_enrichment$focus_taxa,
  names(dedup_sets)
)
ora_sets <- dedup_sets[
  intersect(unique(c(significant_taxa, focus_taxa)), names(dedup_sets))
]

pipeline_log(
  "ORA input: ",
  length(ora_sets),
  " study-wide significant taxon set(s) from ",
  primary_track,
  "; focus taxa = ",
  paste(focus_taxa, collapse = ", "),
  "."
)

full_ora <- run_ora_annotation(
  gene_sets = ora_sets,
  gene_annotation = set_objects$gene_annotation$protein_coding,
  enrichment_cfg = config$params$functional_enrichment,
  output_dir = NULL,
  run_kegg = identical(args$mode, "full")
)
full_ora$enrichment[, dedup_state := "full_gene_set"]

collapsed_focus_sets <- list()
collapse_summary_rows <- list()
for (taxon in focus_taxa) {
  genes <- unique(as.character(dedup_sets[[taxon]]))
  annotation_subset <- set_objects$gene_annotation$protein_coding[
    gene_name %in% genes
  ]
  if (!"chr" %in% names(annotation_subset) && "seqnames" %in% names(annotation_subset)) {
    data.table::setnames(annotation_subset, "seqnames", "chr")
  }
  collapsed <- collapse_loci_by_window(
    annotation_subset,
    window_bp = config$params$functional_enrichment$locus_collapse_window_bp,
    score_col = NULL
  )
  collapsed_genes <- unique(collapsed$gene_name)
  collapsed_focus_sets[[taxon]] <- collapsed_genes
  collapse_summary_rows[[taxon]] <- data.table(
    taxon = taxon,
    n_full_genes = length(genes),
    n_locus_collapsed_genes = length(collapsed_genes),
    n_removed = length(genes) - length(collapsed_genes),
    collapse_window_bp =
      config$params$functional_enrichment$locus_collapse_window_bp
  )
}
collapsed_ora <- run_ora_annotation(
  gene_sets = collapsed_focus_sets,
  gene_annotation = set_objects$gene_annotation$protein_coding,
  enrichment_cfg = config$params$functional_enrichment,
  output_dir = NULL,
  run_kegg = identical(args$mode, "full")
)
collapsed_ora$enrichment[, dedup_state := "locus_collapsed_500kb"]

combined_enrichment <- rbindlist(
  list(full_ora$enrichment, collapsed_ora$enrichment),
  use.names = TRUE,
  fill = TRUE
)
data.table::fwrite(
  combined_enrichment,
  table_path(mode_cfg, "go_kegg_enrichment.tsv"),
  sep = "\t",
  quote = FALSE
)
data.table::fwrite(
  if (length(collapse_summary_rows) > 0L) {
    rbindlist(collapse_summary_rows, use.names = TRUE, fill = TRUE)
  } else {
    data.table(
      taxon = character(), n_full_genes = integer(),
      n_locus_collapsed_genes = integer(), n_removed = integer(),
      collapse_window_bp = numeric()
    )
  },
  table_path(mode_cfg, "locus_collapse_summary.tsv"),
  sep = "\t",
  quote = FALSE
)
locus_audit <- rbindlist(
  list(full_ora$locus_collapse_audit, collapsed_ora$locus_collapse_audit),
  use.names = TRUE,
  fill = TRUE
)
if (ncol(locus_audit) == 0L) {
  locus_audit <- data.table(
    taxon = character(), status = character(), message = character()
  )
}
data.table::fwrite(
  locus_audit,
  table_path(mode_cfg, "locus_collapse_audit.tsv"),
  sep = "\t",
  quote = FALSE
)
ora_result <- list(
  enrichment = combined_enrichment,
  full_gene_set = full_ora,
  locus_collapsed = collapsed_ora,
  errors = c(full_ora$errors, collapsed_ora$errors)
)
saveRDS(
  ora_result,
  processed_path(mode_cfg, "ora_enrichment.rds")
)

enrichment_plot_dt <- combined_enrichment[
  is.finite(p.adjust) & p.adjust <= config$params$functional_enrichment$qvalue_cutoff
]
if (nrow(enrichment_plot_dt) > 0L) {
  enrichment_plot_dt[, neglog10_q := -log10(pmax(p.adjust, 1e-300))]
  enrichment_plot_dt[, term_label := sprintf("%s (%s)", Description, taxon)]
  top_terms <- enrichment_plot_dt[
    order(-neglog10_q),
    head(.SD, 20L)
  ]
  ora_plot <- ggplot(
    top_terms,
    aes(x = neglog10_q, y = reorder(term_label, neglog10_q))
  ) +
    geom_point(aes(size = Count, color = source), alpha = 0.85) +
    scale_color_manual(values = c(GO = "#1F4E79", KEGG = "#B22222")) +
    labs(
      title = "Automated GO/KEGG Enrichment",
      subtitle = "BH-adjusted q-value cutoff from config/params.yaml",
      x = expression(-log[10](italic(q))),
      y = NULL,
      size = "Genes"
    ) +
    theme_bw(base_size = 11) +
    theme(panel.grid.minor = element_blank())
} else {
  ora_plot <- ggplot() +
    annotate(
      "text", x = 0, y = 0,
      label = "No terms passed the configured GO/KEGG q-value cutoff"
    ) +
    theme_void(base_size = 12)
}
ggsave(
  figure_path(mode_cfg, "fig3_go_kegg_dotplot.pdf"),
  ora_plot,
  width = 9,
  height = 6,
  dpi = 300
)

pipeline_log(
  "ORA complete: ",
  nrow(ora_result$enrichment),
  " result rows; ",
  length(ora_result$errors),
  " KEGG retrieval warning(s)."
)
