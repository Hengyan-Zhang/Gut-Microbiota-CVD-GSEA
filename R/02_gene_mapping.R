# ==============================================================================
# R/02_gene_mapping.R
# GENCODE GRCh37 Parsing and Vectorized SNP-to-Gene Mapping
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

#' Parse Gene Records from a GENCODE GTF File
#'
#' @param gtf_path Path to an uncompressed or gzip-compressed GTF file.
#' @param feature_type GTF feature to retain (normally "gene").
#' @param keep_biotypes Optional character vector of gene biotypes to retain.
#' @return A genome-ordered GenomicRanges::GRanges object with gene_id,
#'   gene_name, and gene_biotype metadata columns.
read_gencode_genes <- function(gtf_path,
                               feature_type = "gene",
                               keep_biotypes = NULL) {
  if (!file.exists(gtf_path)) {
    stop("GTF file not found: ", gtf_path)
  }

  gtf <- data.table::fread(
    gtf_path,
    sep = "\t",
    header = FALSE,
    comment.char = "#",
    select = 1:9,
    col.names = c(
      "chr", "source", "feature", "start", "end", "score",
      "strand", "frame", "attributes"
    ),
    showProgress = FALSE
  )
  gtf <- gtf[feature == feature_type]
  if (nrow(gtf) == 0L) {
    stop("No GTF records with feature_type = ", feature_type)
  }

  extract_attribute <- function(values, key) {
    pattern <- paste0("(^|;)[[:space:]]*", key, "[[:space:]]+\"([^\"]+)\"")
    matched <- regexec(pattern, values, perl = TRUE)
    pieces <- regmatches(values, matched)
    vapply(pieces, function(x) {
      if (length(x) >= 3L) x[[3L]] else NA_character_
    }, character(1L))
  }

  gtf[, gene_id := extract_attribute(attributes, "gene_id")]
  gtf[, gene_name := extract_attribute(attributes, "gene_name")]
  gtf[, gene_biotype := extract_attribute(attributes, "gene_type")]
  missing_type <- is.na(gtf$gene_biotype)
  if (any(missing_type)) {
    gtf[missing_type, gene_biotype := extract_attribute(attributes, "gene_biotype")]
  }
  gtf[is.na(gene_name) | gene_name == "", gene_name := gene_id]

  if (!is.null(keep_biotypes)) {
    gtf <- gtf[gene_biotype %in% keep_biotypes]
  }
  if (nrow(gtf) == 0L) {
    stop("No GTF genes remain after biotype filtering.")
  }

  genes_dt <- gtf[, .(
    chr = sub("^chr", "", as.character(chr), ignore.case = TRUE),
    start = as.integer(start),
    end = as.integer(end),
    strand = as.character(strand),
    gene_id = as.character(gene_id),
    gene_name = as.character(gene_name),
    gene_biotype = as.character(gene_biotype)
  )]
  genes_dt <- unique(genes_dt, by = c("chr", "start", "end", "gene_id"))
  genes_dt <- genes_dt[!is.na(start) & !is.na(end) & start > 0L & end >= start]

  data.table::setorder(genes_dt, chr, start, end, gene_name)
  GenomicRanges::GRanges(
    seqnames = genes_dt$chr,
    ranges = IRanges::IRanges(start = genes_dt$start, end = genes_dt$end),
    strand = genes_dt$strand,
    gene_id = genes_dt$gene_id,
    gene_name = genes_dt$gene_name,
    gene_biotype = genes_dt$gene_biotype
  )
}

#' Convert a Gene Table to GRanges
#'
#' @param genes_dt data.frame/data.table with chr (or seqnames), start, end,
#'   gene_id, gene_name, and optional gene_biotype/strand columns.
#' @return GenomicRanges::GRanges object.
genes_to_granges <- function(genes_dt) {
  dt <- copy(as.data.table(genes_dt))
  if (!"chr" %in% names(dt) && "seqnames" %in% names(dt)) {
    setnames(dt, "seqnames", "chr")
  }
  required <- c("chr", "start", "end", "gene_name")
  missing <- setdiff(required, names(dt))
  if (length(missing) > 0L) {
    stop("Missing gene annotation columns: ", paste(missing, collapse = ", "))
  }
  if (!"gene_id" %in% names(dt)) dt[, gene_id := gene_name]
  if (!"gene_biotype" %in% names(dt)) dt[, gene_biotype := NA_character_]
  if (!"strand" %in% names(dt)) dt[, strand := "*"]

  dt[, chr := sub("^chr", "", as.character(chr), ignore.case = TRUE)]
  dt[, `:=`(start = as.integer(start), end = as.integer(end))]
  dt <- dt[
    !is.na(chr) & !is.na(start) & !is.na(end) &
      start > 0L & end >= start
  ]
  if (nrow(dt) == 0L) stop("No valid genes supplied.")

  GenomicRanges::GRanges(
    seqnames = dt$chr,
    ranges = IRanges::IRanges(start = dt$start, end = dt$end),
    strand = dt$strand,
    gene_id = as.character(dt$gene_id),
    gene_name = as.character(dt$gene_name),
    gene_biotype = as.character(dt$gene_biotype)
  )
}

#' Map SNP Positions to Genes with Vectorized findOverlaps()
#'
#' The query interval is expanded by `window_bp` on both sides. A value of zero
#' maps only SNPs overlapping the supplied gene bodies, which is useful for
#' assigning disease GWAS SNPs to gene-level scores.
#'
#' @param snp_dt data.table/data.frame with microbe (optional), rsid, chr, pos.
#' @param genes_gr GenomicRanges object, usually from read_gencode_genes().
#' @param window_bp Non-negative symmetric mapping window in base pairs.
#' @return List with raw_pairs, dedup_pairs, and duplication_audit.
map_snps_to_genes <- function(snp_dt, genes_gr, window_bp = 500000L) {
  if (!inherits(genes_gr, "GRanges")) {
    stop("genes_gr must be a GenomicRanges::GRanges object.")
  }
  if (length(window_bp) != 1L || is.na(window_bp) || window_bp < 0) {
    stop("window_bp must be one non-negative integer.")
  }

  dt <- copy(as.data.table(snp_dt))
  required <- c("rsid", "chr", "pos")
  missing <- setdiff(required, names(dt))
  if (length(missing) > 0L) {
    stop("Missing SNP columns: ", paste(missing, collapse = ", "))
  }
  if (!"microbe" %in% names(dt)) dt[, microbe := "all"]

  dt[, chr := sub("^chr", "", as.character(chr), ignore.case = TRUE)]
  dt[, pos := suppressWarnings(as.integer(pos))]
  annotation_chr <- unique(as.character(GenomicRanges::seqnames(genes_gr)))
  dt <- dt[
    !is.na(chr) & !is.na(pos) & pos > 0L & chr %in% annotation_chr
  ]
  if (nrow(dt) == 0L) {
    empty <- data.table(
      microbe = character(), rsid = character(), chr = character(),
      pos = integer(), gene_id = character(), gene_name = character(),
      gene_biotype = character(), window_bp = integer()
    )
    return(list(
      raw_pairs = empty,
      dedup_pairs = copy(empty),
      duplication_audit = data.table::data.table()
    ))
  }

  snp_gr <- GenomicRanges::GRanges(
    seqnames = dt$chr,
    ranges = IRanges::IRanges(
      start = pmax(1L, dt$pos - as.integer(window_bp)),
      end = dt$pos + as.integer(window_bp)
    )
  )

  common_seqlevels <- intersect(
    as.character(Seqinfo::seqlevels(snp_gr)),
    as.character(Seqinfo::seqlevels(genes_gr))
  )
  Seqinfo::seqlevels(snp_gr, pruning.mode = "coarse") <- common_seqlevels
  genes_use <- genes_gr
  Seqinfo::seqlevels(genes_use, pruning.mode = "coarse") <- common_seqlevels

  if (length(snp_gr) == 0L || length(genes_use) == 0L) {
    empty <- data.table(
      microbe = character(), rsid = character(), chr = character(),
      pos = integer(), gene_id = character(), gene_name = character(),
      gene_biotype = character(), window_bp = integer()
    )
    return(list(
      raw_pairs = empty,
      dedup_pairs = copy(empty),
      duplication_audit = data.table::data.table()
    ))
  }

  hits <- GenomicRanges::findOverlaps(
    query = snp_gr,
    subject = genes_use,
    type = "any",
    select = "all"
  )
  q_idx <- S4Vectors::queryHits(hits)
  s_idx <- S4Vectors::subjectHits(hits)

  raw_pairs <- data.table(
    microbe = dt$microbe[q_idx],
    rsid = as.character(dt$rsid[q_idx]),
    chr = dt$chr[q_idx],
    pos = dt$pos[q_idx],
    gene_id = as.character(GenomicRanges::mcols(genes_use)$gene_id[s_idx]),
    gene_name = as.character(GenomicRanges::mcols(genes_use)$gene_name[s_idx]),
    gene_biotype = as.character(GenomicRanges::mcols(genes_use)$gene_biotype[s_idx]),
    window_bp = as.integer(window_bp)
  )
  raw_pairs <- unique(raw_pairs, by = c("microbe", "rsid", "gene_id"))

  # Track B's controlled pair set: one row per (taxon, host gene).
  dedup_pairs <- unique(raw_pairs, by = c("microbe", "gene_id"))

  duplication_audit <- raw_pairs[, .(
    n_snps = uniqueN(rsid),
    n_raw_pairs = .N,
    n_unique_genes = uniqueN(gene_id),
    n_duplicate_pairs = .N - uniqueN(gene_id),
    max_pairs_per_gene = max(.N, na.rm = TRUE)
  ), by = microbe]
  per_gene <- raw_pairs[, .N, by = .(microbe, gene_id)]
  if (nrow(per_gene) > 0L) {
    max_by_taxon <- per_gene[, .(max_pairs_per_gene = max(N)), by = microbe]
    duplication_audit[, max_pairs_per_gene := NULL]
    duplication_audit <- max_by_taxon[duplication_audit, on = "microbe"]
  }
  duplication_audit[, duplication_ratio := fifelse(
    n_unique_genes > 0L, n_raw_pairs / n_unique_genes, NA_real_
  )]
  data.table::setorder(duplication_audit, -duplication_ratio, microbe)

  list(
    raw_pairs = raw_pairs[],
    dedup_pairs = dedup_pairs[],
    duplication_audit = duplication_audit[]
  )
}

#' Construct Track A and Track B Microbiota Gene Sets
#'
#' @param snp_dt Significant MiBioGen SNP table.
#' @param genes_gr Host gene annotation as GRanges.
#' @param window_bp Mapping window in base pairs.
#' @param min_set_size Minimum number of unique mapped genes.
#' @return List containing raw_pairs, dedup_pairs, duplication_audit,
#'   trackA_gene_sets, trackB_gene_sets, and retained_taxa.
construct_microbiota_gene_sets <- function(snp_dt,
                                           genes_gr,
                                           window_bp,
                                           min_set_size = 3L,
                                           max_set_size = Inf) {
  mapping <- map_snps_to_genes(snp_dt, genes_gr, window_bp = window_bp)
  raw_pairs <- mapping$raw_pairs
  dedup_pairs <- mapping$dedup_pairs

  if (nrow(raw_pairs) == 0L) {
    return(c(
      mapping,
      list(trackA_gene_sets = list(), trackB_gene_sets = list(), retained_taxa = character())
    ))
  }

  unique_counts <- dedup_pairs[, .(n_unique = uniqueN(gene_name)), by = microbe]
  retained <- unique_counts[
    n_unique >= min_set_size & n_unique <= max_set_size,
    microbe
  ]

  raw_sets <- split(
    raw_pairs[microbe %in% retained, gene_name],
    raw_pairs[microbe %in% retained, microbe]
  )
  dedup_sets <- split(
    dedup_pairs[microbe %in% retained, gene_name],
    dedup_pairs[microbe %in% retained, microbe]
  )

  list(
    raw_pairs = raw_pairs,
    dedup_pairs = dedup_pairs,
    duplication_audit = mapping$duplication_audit,
    trackA_gene_sets = raw_sets,
    trackB_gene_sets = dedup_sets,
    retained_taxa = retained
  )
}
