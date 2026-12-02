# ==============================================================================
# Stage 02: Build ±500/±50/±10 kb Track A/B microbiota gene sets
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

genes_cfg <- config$params$gene_set_construction
mibiogen_cfg <- config$datasets$microbiota_gwas
annotation_cfg <- config$datasets$reference_annotation
if (args$mode == "smoke") {
  mibiogen_cfg$local_dir <- mode_cfg$data_root
  annotation_path <- file.path(
    mode_cfg$data_root,
    config$datasets$synthetic_smoke$files$genes_gtf
  )
} else {
  annotation_path <- annotation_cfg$local_file
}

genes_all <- read_gencode_genes(
  annotation_path,
  feature_type = annotation_cfg$feature_type
)
genes_coding <- read_gencode_genes(
  annotation_path,
  feature_type = annotation_cfg$feature_type,
  keep_biotypes = annotation_cfg$keep_biotypes_trackB
)

build_genomic_sets <- function(snp_dt, annotation, window, label) {
  pipeline_log("Mapping MiBioGen SNPs with ", label, " (", window, " bp).")
  construct_microbiota_gene_sets(
    snp_dt = snp_dt,
    genes_gr = annotation,
    window_bp = window,
    min_set_size = genes_cfg$min_gene_set_size,
    max_set_size = genes_cfg$max_gene_set_size
  )
}

build_legacy_sets <- function(path) {
  if (!file.exists(path)) {
    stop("MiBioGen raw hierarchy files are missing and legacy fallback not found: ", path)
  }
  pairs <- data.table::fread(
    path,
    sep = "\t",
    header = FALSE,
    col.names = c("gene_name", "microbe"),
    showProgress = FALSE
  )
  pairs[, `:=`(
    gene_name = trimws(as.character(gene_name)),
    microbe = trimws(as.character(microbe))
  )]
  pairs <- pairs[nzchar(gene_name) & nzchar(microbe)]
  pairs <- unique(pairs, by = c("microbe", "gene_name"))
  unique_counts <- pairs[, .(n_unique = uniqueN(gene_name)), by = microbe]
  retained <- unique_counts[
    n_unique >= genes_cfg$min_gene_set_size &
      n_unique <= genes_cfg$max_gene_set_size,
    unique(as.character(microbe))
  ]
  pairs <- pairs[microbe %in% retained]

  raw_pairs <- pairs[, .(
    microbe = microbe,
    rsid = NA_character_,
    chr = NA_character_,
    pos = NA_integer_,
    gene_id = NA_character_,
    gene_name = gene_name,
    gene_biotype = NA_character_,
    window_bp = 0L
  )]
  dedup_pairs <- unique(raw_pairs, by = c("microbe", "gene_name"))
  duplication_audit <- raw_pairs[, .(
    n_snps = 0L,
    n_raw_pairs = .N,
    n_unique_genes = uniqueN(gene_name),
    n_duplicate_pairs = .N - uniqueN(gene_name),
    max_pairs_per_gene = max(table(gene_name)),
    duplication_ratio = .N / uniqueN(gene_name)
  ), by = microbe]

  list(
    raw_pairs = raw_pairs,
    dedup_pairs = dedup_pairs,
    duplication_audit = duplication_audit,
    trackA_gene_sets = split(raw_pairs$gene_name, raw_pairs$microbe),
    trackB_gene_sets = split(dedup_pairs$gene_name, dedup_pairs$microbe),
    retained_taxa = retained
  )
}

mibiogen_files <- list.files(
  mibiogen_cfg$local_dir,
  pattern = mibiogen_cfg$file_pattern,
  recursive = TRUE,
  full.names = TRUE
)
expected_levels <- mibiogen_cfg$expected_taxonomic_levels
detected_levels <- if (length(mibiogen_files) == 0L) {
  character()
} else {
  expected_levels[vapply(
    expected_levels,
    function(level) any(grepl(level, tolower(basename(mibiogen_files)), fixed = TRUE)),
    logical(1L)
  )]
}
missing_levels <- setdiff(expected_levels, detected_levels)

if (args$mode == "smoke") {
  microbiota_snps <- read_mibiogen_snps(
    mibiogen_cfg = mibiogen_cfg,
    p_threshold = genes_cfg$mibiogen_p_primary,
    autosomes_only = config$params$project$autosomes_only,
    n_threads = config$params$project$n_workers
  )
  set_objects <- list(
    trackA_legacy = build_genomic_sets(
      microbiota_snps, genes_all,
      genes_cfg$windows_bp$trackA_baseline, "Track A ±500 kb"
    ),
    trackB_primary = build_genomic_sets(
      microbiota_snps, genes_coding,
      genes_cfg$windows_bp$trackB_primary, "Track B ±500 kb"
    ),
    trackB_tight = build_genomic_sets(
      microbiota_snps, genes_coding,
      genes_cfg$windows_bp$trackB_tight, "Track B ±50 kb"
    ),
    trackB_strict = build_genomic_sets(
      microbiota_snps, genes_coding,
      genes_cfg$windows_bp$trackB_strict, "Track B ±10 kb"
    )
  )
  set_objects$microbiota_snps <- microbiota_snps
  set_objects$mibiogen_source <- "synthetic_smoke"
} else if (length(mibiogen_files) == 0L || length(missing_levels) > 0L) {
  legacy_path <- mibiogen_cfg$legacy_reference_file
  legacy_sets <- build_legacy_sets(legacy_path)
  set_objects <- list(
    trackA_legacy = legacy_sets,
    trackB_primary = legacy_sets,
    trackB_tight = legacy_sets,
    trackB_strict = legacy_sets,
    mibiogen_source = "legacy_pathwaymapKEGG"
  )
  pipeline_log(
    "WARNING: MiBioGen raw hierarchy is incomplete. ",
    "Using legacy pathwaymapKEGG.txt as the Track A/B baseline; ",
    "window-specific MiBioGen mapping cannot be reconstructed."
  )
  missing_dt <- data.table(
    taxonomic_level = expected_levels,
    expected_pattern = paste0("*", expected_levels, "*.summary.txt[.gz]"),
    status = fifelse(
      expected_levels %in% detected_levels,
      "detected",
      "missing"
    )
  )
  data.table::fwrite(
    missing_dt,
    table_path(mode_cfg, "mibiogen_missing_hierarchy.tsv"),
    sep = "\t",
    quote = FALSE
  )
  pipeline_log(
    "Missing MiBioGen hierarchy levels: ",
    paste(missing_levels, collapse = ", "),
    "."
  )
} else {
  microbiota_snps <- read_mibiogen_snps(
    mibiogen_cfg = mibiogen_cfg,
    p_threshold = genes_cfg$mibiogen_p_primary,
    autosomes_only = config$params$project$autosomes_only,
    n_threads = config$params$project$n_workers
  )
  set_objects <- list(
    trackA_legacy = build_genomic_sets(
      microbiota_snps, genes_all,
      genes_cfg$windows_bp$trackA_baseline, "Track A ±500 kb"
    ),
    trackB_primary = build_genomic_sets(
      microbiota_snps, genes_coding,
      genes_cfg$windows_bp$trackB_primary, "Track B ±500 kb"
    ),
    trackB_tight = build_genomic_sets(
      microbiota_snps, genes_coding,
      genes_cfg$windows_bp$trackB_tight, "Track B ±50 kb"
    ),
    trackB_strict = build_genomic_sets(
      microbiota_snps, genes_coding,
      genes_cfg$windows_bp$trackB_strict, "Track B ±10 kb"
    )
  )
  set_objects$microbiota_snps <- microbiota_snps
  set_objects$mibiogen_source <- "mibiogen_raw"
}

set_objects$gene_annotation <- list(
  all_biotypes = as.data.table(as.data.frame(genes_all)),
  protein_coding = as.data.table(as.data.frame(genes_coding))
)

track_b_sets <- set_objects$trackB_primary$trackB_gene_sets
taxon_metadata <- rbindlist(lapply(names(track_b_sets), function(taxon) {
  members <- sort(unique(as.character(track_b_sets[[taxon]])))
  data.table(
    microbe = taxon,
    taxonomic_rank = sub("^([^.]+)\\..*$", "\\1", tolower(taxon)),
    n_genes = length(members),
    member_fingerprint = paste(members, collapse = "\u001f")
  )
}), use.names = TRUE, fill = TRUE)
if (nrow(taxon_metadata) == 0L) {
  taxon_metadata <- data.table(
    microbe = character(), taxonomic_rank = character(),
    n_genes = integer(), member_fingerprint = character()
  )
}
taxon_metadata[, fingerprint_id := match(
  member_fingerprint,
  unique(member_fingerprint)
)]
taxon_metadata[, is_unknown_taxon := grepl(
  "unknown|unclassified", microbe, ignore.case = TRUE
)]

nested_pairs <- list()
for (fingerprint in unique(taxon_metadata$member_fingerprint)) {
  group <- taxon_metadata[member_fingerprint == fingerprint]
  if (nrow(group) < 2L) next
  combinations <- utils::combn(seq_len(nrow(group)), 2L)
  for (j in seq_len(ncol(combinations))) {
    i1 <- combinations[1L, j]
    i2 <- combinations[2L, j]
    nested_pairs[[length(nested_pairs) + 1L]] <- data.table(
      fingerprint_id = group$fingerprint_id[[1L]],
      taxon_1 = group$microbe[[i1]],
      taxon_2 = group$microbe[[i2]],
      rank_1 = group$taxonomic_rank[[i1]],
      rank_2 = group$taxonomic_rank[[i2]],
      n_genes = group$n_genes[[1L]],
      identical_members = TRUE,
      cross_rank_nested_duplicate = group$taxonomic_rank[[i1]] !=
        group$taxonomic_rank[[i2]]
    )
  }
}
nested_duplicates <- if (length(nested_pairs) > 0L) {
  rbindlist(nested_pairs, use.names = TRUE, fill = TRUE)
} else {
  data.table(
    fingerprint_id = integer(), taxon_1 = character(), taxon_2 = character(),
    rank_1 = character(), rank_2 = character(), n_genes = integer(),
    identical_members = logical(), cross_rank_nested_duplicate = logical()
  )
}
data.table::fwrite(
  nested_duplicates,
  table_path(mode_cfg, "nested_taxon_duplicates.tsv"),
  sep = "\t",
  quote = FALSE
)

taxon_metadata[, nested_duplicate_member := fingerprint_id %in%
  nested_duplicates$fingerprint_id]
taxon_metadata[, nested_sensitivity_retained := FALSE]
for (fingerprint in unique(taxon_metadata$member_fingerprint)) {
  group_rows <- which(taxon_metadata$member_fingerprint == fingerprint)
  group <- taxon_metadata[group_rows]
  if (nrow(group) <= 1L || !any(group$nested_duplicate_member)) {
    taxon_metadata[group_rows, nested_sensitivity_retained := TRUE]
    next
  }
  unknown_rows <- group_rows[group$is_unknown_taxon]
  known_rows <- group_rows[!group$is_unknown_taxon]
  retained_rows <- c(
    unknown_rows,
    if (length(known_rows) > 0L) known_rows[[1L]] else integer()
  )
  taxon_metadata[retained_rows, nested_sensitivity_retained := TRUE]
}

set_objects$trackB_nested_dedup <- list(
  gene_sets = track_b_sets[
    taxon_metadata[nested_sensitivity_retained %in% TRUE, microbe]
  ],
  sensitivity_note = paste(
    "One non-unknown representative retained per identical gene-set",
    "fingerprint; all unknown taxa retained."
  )
)
taxon_metadata[, member_fingerprint := member_fingerprint]
set_objects$taxon_metadata <- taxon_metadata
set_objects$nested_taxon_duplicates <- nested_duplicates
set_objects$missing_mibiogen_levels <- missing_levels

gmt_path <- processed_path(mode_cfg, "microbiota_sets_trackB.gmt")
dir.create(dirname(gmt_path), recursive = TRUE, showWarnings = FALSE)
gmt_lines <- vapply(names(track_b_sets), function(taxon) {
  paste(c(taxon, "Track B deduplicated microbiota gene set", track_b_sets[[taxon]]),
        collapse = "\t")
}, character(1L))
writeLines(gmt_lines, con = gmt_path, useBytes = TRUE)

saveRDS(set_objects, processed_path(mode_cfg, "gene_sets.rds"))

audits <- lapply(names(set_objects)[seq_len(4L)], function(label) {
  obj <- set_objects[[label]]
  if (nrow(obj$duplication_audit) == 0L) return(NULL)
  out <- copy(obj$duplication_audit)
  out[, `:=`(
    track = label,
    window_bp = if (length(obj$raw_pairs) > 0L) obj$raw_pairs$window_bp[[1L]] else NA_integer_
  )]
  out
})
audit <- rbindlist(Filter(Negate(is.null), audits), use.names = TRUE, fill = TRUE)
audit <- merge(
  audit,
  taxon_metadata[, .(
    microbe, taxonomic_rank, is_unknown_taxon,
    nested_duplicate_member, nested_sensitivity_retained
  )],
  by = "microbe",
  all.x = TRUE
)
data.table::fwrite(
  audit,
  table_path(mode_cfg, "gene_set_audit.tsv"),
  sep = "\t",
  quote = FALSE
)

pipeline_log(
  "Gene sets complete: Track A taxa = ",
  length(set_objects$trackA_legacy$trackA_gene_sets),
  ", Track B taxa = ",
  length(set_objects$trackB_primary$trackB_gene_sets),
  ", nested duplicates = ",
  nrow(nested_duplicates),
  ", nested-dedup sensitivity taxa = ",
  nrow(taxon_metadata[nested_sensitivity_retained %in% TRUE]),
  "."
)
