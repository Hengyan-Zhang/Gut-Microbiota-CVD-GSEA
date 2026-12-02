# ==============================================================================
# Stage 03: Aggregate disease SNPs and run Track A/B GSEA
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

trait_manifest <- readRDS(processed_path(mode_cfg, "trait_manifest.rds"))
set_objects <- readRDS(processed_path(mode_cfg, "gene_sets.rds"))
track_configs <- config$params$gsea$tracks

track_scope <- vapply(
  names(track_configs),
  function(track_name) {
    if (startsWith(track_name, "trackA")) "all_biotypes" else "protein_coding"
  },
  character(1L)
)
scope_methods <- split(names(track_configs), track_scope)
scope_methods <- lapply(scope_methods, function(track_names) {
  unique(vapply(
    track_configs[track_names],
    `[[`,
    character(1L),
    "gene_score_method"
  ))
})

genes_gr_all <- genes_to_granges(
  set_objects$gene_annotation$all_biotypes
)

map_disease_to_gene_bodies <- function(disease_dt, genes_gr) {
  mapped <- map_snps_to_genes(
    snp_dt = disease_dt[, .(rsid, chr, pos)],
    genes_gr = genes_gr,
    window_bp = 0L
  )$raw_pairs
  if (nrow(mapped) == 0L) {
    return(data.table(
      gene_name = character(), gene_biotype = character(),
      chr = character(), start = integer(), end = integer(),
      z = numeric(), p = numeric()
    ))
  }

  gene_lookup <- set_objects$gene_annotation$all_biotypes[
    , .(gene_id, start, end)
  ]
  mapped[gene_lookup, on = "gene_id", `:=`(
    start = i.start,
    end = i.end
  )]
  mapped[disease_dt, on = "rsid", `:=`(
    z = i.z_robust,
    p = i.p
  )]
  mapped[
    is.finite(z) & is.finite(p) & p > 0 & p <= 1,
    .(gene_name, gene_biotype, chr, start, end, z, p)
  ]
}

# Aggregate one phenotype at a time. The full SNP-level table is released
# before any worker receives data; workers only ever receive gene-level scores.
gene_scores_store <- list()
for (scope in names(scope_methods)) {
  gene_scores_store[[scope]] <- list()
}

for (i in seq_len(nrow(trait_manifest))) {
  trait_id <- trait_manifest$trait_id[[i]]
  trait_path <- trait_manifest$processed_file[[i]]
  pipeline_log(
    "Aggregating trait ", i, "/", nrow(trait_manifest), ": ", trait_id
  )
  trait_object <- readRDS(trait_path)
  disease_dt <- trait_object$data
  pipeline_log(
    "Loaded ", nrow(disease_dt), " SNP rows for ", trait_id,
    "; mapping to gene bodies once, then releasing SNP memory."
  )

  mapped_all <- map_disease_to_gene_bodies(disease_dt, genes_gr_all)
  for (scope in names(scope_methods)) {
    mapped_scope <- if (identical(scope, "protein_coding")) {
      mapped_all[
        gene_biotype %in% config$datasets$reference_annotation$keep_biotypes_trackB
      ]
    } else {
      mapped_all
    }
    for (method in scope_methods[[scope]]) {
      pipeline_log(
        "  gene aggregation: scope=", scope, ", method=", method
      )
      gene_scores_store[[scope]][[method]][[trait_id]] <-
        aggregate_snps_to_genes(mapped_scope, method = method)
      invisible(gc())
    }
    rm(mapped_scope)
    invisible(gc())
  }

  rm(trait_object, disease_dt, mapped_all)
  invisible(gc())
  pipeline_log(
    "Released SNP-level memory for ", trait_id,
    "; retained only gene-level tables."
  )
}

coverage_rows <- list()
coverage_specs <- list(
  list(
    track_scope = "Track A",
    gene_sets = set_objects$trackA_legacy$trackA_gene_sets,
    score_table = gene_scores_store$all_biotypes$max_z,
    score_method = "max_z"
  ),
  list(
    track_scope = "Track B",
    gene_sets = set_objects$trackB_primary$trackB_gene_sets,
    score_table = gene_scores_store$protein_coding$simes_z,
    score_method = "simes_z"
  )
)
for (spec in coverage_specs) {
  microbiota_universe <- unique(unlist(spec$gene_sets, use.names = FALSE))
  for (trait_id in names(spec$score_table)) {
    covered <- unique(spec$score_table[[trait_id]]$gene_name)
    missing <- sort(setdiff(microbiota_universe, covered))
    n_universe <- length(microbiota_universe)
    coverage_rows[[length(coverage_rows) + 1L]] <- data.table(
      trait_id = trait_id,
      track_scope = spec$track_scope,
      gene_score_method = spec$score_method,
      n_microbiota_taxa = length(spec$gene_sets),
      n_microbiota_genes = n_universe,
      n_covered_genes = length(intersect(microbiota_universe, covered)),
      coverage_fraction = if (n_universe > 0L) {
        length(intersect(microbiota_universe, covered)) / n_universe
      } else {
        NA_real_
      },
      missing_genes = paste(missing, collapse = ";")
    )
  }
}
coverage_audit <- rbindlist(coverage_rows, use.names = TRUE, fill = TRUE)
data.table::fwrite(
  coverage_audit,
  table_path(mode_cfg, "gene_coverage_audit.tsv"),
  sep = "\t",
  quote = FALSE
)
pipeline_log(
  "Gene coverage audit written for ",
  uniqueN(coverage_audit$trait_id),
  " trait(s) and ", uniqueN(coverage_audit$track_scope), " track scope(s)."
)

run_gsea_task <- function(task) {
  result <- run_microbiota_gsea(
    gene_dt = task$gene_dt,
    gene_sets = task$gene_sets,
    trait_id = task$trait_id,
    n_perm = task$n_perm,
    perm_type = task$perm_type,
    p_weight = task$p_weight,
    min_set_size = task$min_set_size,
    allow_duplicates = task$allow_duplicates,
    seed = task$seed
  )
  result$results[, track_label := task$track_label]
  if (nrow(task$taxon_metadata) > 0L) {
    metadata <- task$taxon_metadata[, .(
      microbe, taxonomic_rank, is_unknown_taxon,
      nested_duplicate_member, nested_sensitivity_retained
    )]
    result$results[metadata, on = "microbe", `:=`(
      taxonomic_rank = i.taxonomic_rank,
      is_unknown_taxon = i.is_unknown_taxon,
      nested_duplicate_member = i.nested_duplicate_member,
      nested_sensitivity_retained = i.nested_sensitivity_retained
    )]
  }
  result
}

results_by_track <- list()
n_workers <- max(1L, as.integer(config$params$project$n_workers))
for (track_name in names(track_configs)) {
  track_cfg <- track_configs[[track_name]]
  scope <- track_scope[[track_name]]
  gene_sets <- if (startsWith(track_name, "trackA")) {
    set_objects$trackA_legacy$trackA_gene_sets
  } else {
    set_objects$trackB_primary$trackB_gene_sets
  }
  gene_tables <- gene_scores_store[[scope]][[track_cfg$gene_score_method]]
  if (is.null(gene_tables) || length(gene_tables) == 0L) {
    stop("No gene-level tables prepared for track: ", track_name)
  }

  tasks <- lapply(names(gene_tables), function(trait_id) {
    gene_dt <- gene_tables[[trait_id]]
    required <- c("gene_name", "chr_num", "start", "score")
    missing <- setdiff(required, names(gene_dt))
    if (length(missing) > 0L) {
      stop(
        "Gene-level table for ", trait_id, " is missing: ",
        paste(missing, collapse = ", ")
      )
    }
    list(
      trait_id = trait_id,
      gene_dt = gene_dt,
      gene_sets = gene_sets,
      n_perm = as.integer(mode_cfg$n_perm),
      perm_type = track_cfg$perm_type,
      p_weight = config$params$gsea$weight_p,
      min_set_size = config$params$gene_set_construction$min_gene_set_size,
      allow_duplicates = !isTRUE(track_cfg$deduplicate_sets),
      seed = as.integer(config$params$project$seed),
      track_label = track_name,
      taxon_metadata = set_objects$taxon_metadata
    )
  })
  names(tasks) <- names(gene_tables)

  pipeline_log(
    "Running GSEA track ", track_name,
    " with ", length(tasks), " gene-level payload(s), ",
    n_workers, " worker slot(s), permutations = ", mode_cfg$n_perm, "."
  )
  worker_count <- min(n_workers, length(tasks))
  track_list <- if (.Platform$OS.type != "windows" && worker_count > 1L) {
    parallel::mclapply(
      tasks,
      run_gsea_task,
      mc.cores = worker_count,
      mc.preschedule = TRUE,
      mc.set.seed = FALSE
    )
  } else {
    lapply(tasks, run_gsea_task)
  }
  worker_errors <- vapply(
    track_list,
    inherits,
    logical(1L),
    what = "try-error"
  )
  if (any(worker_errors)) {
    stop(
      "GSEA worker failed for track ", track_name, ": ",
      as.character(track_list[[which(worker_errors)[[1L]]]])
    )
  }
  results_by_track[[track_name]] <- track_list
  rm(tasks, track_list)
  invisible(gc())
}

saveRDS(results_by_track, processed_path(mode_cfg, "gsea_results.rds"))
saveRDS(gene_scores_store, processed_path(mode_cfg, "gene_scores.rds"))
pipeline_log("GSEA complete for ", length(results_by_track), " tracks.")
