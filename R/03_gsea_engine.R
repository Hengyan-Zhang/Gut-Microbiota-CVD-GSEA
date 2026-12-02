# ==============================================================================
# R/03_gsea_engine.R
# Core GWAS-adapted Microbiota Gene Set Enrichment Analysis (GSEA) Engine
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

#' Aggregate SNP-level GWAS statistics to gene-level summary scores
#'
#' @param snp_gene_dt data.table with columns: gene_name, chr, start, end, z, p
#'   where `z` is non-negative magnitude |Z| and `p` is two-sided p-value in (0, 1].
#' @param method One of "max_z", "simes_z", or "max_z_resid".
#' @return data.table ordered by genomic coordinate (chr_num, start) with columns:
#'   gene_name, chr, chr_num, start, end, gene_length, n_snps, raw_max_z, score
aggregate_snps_to_genes <- function(snp_gene_dt,
                                    method = c("max_z", "simes_z", "max_z_resid")) {
  method <- match.arg(method)
  required_cols <- c("gene_name", "chr", "start", "end", "z", "p")
  missing_cols <- setdiff(required_cols, names(snp_gene_dt))
  if (length(missing_cols) > 0L) {
    stop("Missing required columns in snp_gene_dt: ", paste(missing_cols, collapse = ", "))
  }

  dt <- copy(as.data.table(snp_gene_dt))
  dt <- dt[is.finite(z) & is.finite(p) & p > 0 & p <= 1]
  dt[, abs_z := abs(z)]

  # Simes gene-level p-value: min_{i=1..k} (k * p_(i) / i)
  calc_simes_p <- function(p_vec) {
    k <- length(p_vec)
    p_sorted <- sort(p_vec, method = "radix")
    min(min(k * p_sorted / seq_len(k)), 1.0)
  }

  gene_dt <- dt[, .(
    chr         = chr[1L],
    start       = min(start),
    end         = max(end),
    n_snps      = .N,
    raw_max_z   = max(abs_z),
    p_simes     = calc_simes_p(p)
  ), by = gene_name]

  gene_dt[, gene_length := pmax(as.numeric(end - start), 1.0)]

  # Standardize chromosome sort order for circular genomic permutation
  gene_dt[, chr_clean := sub("^chr", "", as.character(chr), ignore.case = TRUE)]
  gene_dt[, chr_num := fifelse(
    chr_clean == "X", 23L,
    fifelse(chr_clean == "Y", 24L, suppressWarnings(as.integer(chr_clean)))
  )]
  gene_dt <- gene_dt[!is.na(chr_num)]

  if (method == "max_z") {
    gene_dt[, score := raw_max_z]
  } else if (method == "simes_z") {
    # Strictly non-negative Z-scale transformation of Simes gene-level p-value
    gene_dt[, score := qnorm(pmax(p_simes, 1e-300) / 2, lower.tail = FALSE)]
  } else if (method == "max_z_resid") {
    # Regress out SNP density and gene length; truncate negative residuals at 0
    # so extreme negative residuals do not receive large |r|^p weights.
    fit <- stats::lm(raw_max_z ~ log1p(n_snps) + log1p(gene_length), data = gene_dt)
    gene_dt[, resid_z := as.numeric(stats::residuals(fit))]
    gene_dt[, score := pmax(resid_z, 0.0)]
  }

  setorder(gene_dt, chr_num, start, gene_name)
  gene_dt[]
}

#' Exact O(N_H log N_H) one-sided weighted Kolmogorov-Smirnov statistic
#'
#' Computes ES(S) = max_{1 <= j <= N} [ P_hit(j) - P_miss(j) ] following
#' Subramanian et al. (2005) for non-negative GWAS gene scores.
#' Because the running sum strictly decreases between hits, the maximum is
#' mathematically guaranteed to occur at one of the N_H hit ranks.
#'
#' @param scores_desc Numeric vector of length N sorted in descending order.
#' @param hit_ranks Integer vector of unique 1-based positions in scores_desc.
#' @param p_weight Weight exponent p (default 1.0).
#' @param hit_multiplicity Optional numeric vector of multiplicities (same length
#'   as hit_ranks) used ONLY for Track A diagnostic reproduction of duplicated pairs.
#' @return List with elements: es, peak_rank, leading_edge_ranks.
compute_weighted_ks_fast <- function(scores_desc,
                                     hit_ranks,
                                     p_weight = 1.0,
                                     hit_multiplicity = NULL) {
  n_total <- length(scores_desc)
  n_hits <- length(hit_ranks)

  if (n_hits == 0L || n_hits >= n_total) {
    return(list(es = NA_real_, peak_rank = NA_integer_, leading_edge_ranks = integer(0)))
  }

  ord_h <- order(hit_ranks)
  r_sorted <- hit_ranks[ord_h]
  weights <- abs(scores_desc[r_sorted])^p_weight

  if (!is.null(hit_multiplicity)) {
    mult_sorted <- hit_multiplicity[ord_h]
    weights <- weights * mult_sorted
  }

  nr <- sum(weights)
  if (!is.finite(nr) || nr <= 0) {
    weights <- rep(1.0, n_hits)
    nr <- as.numeric(n_hits)
  }

  p_hit <- cumsum(weights) / nr
  p_miss <- (r_sorted - seq_len(n_hits)) / (n_total - n_hits)
  running_at_hits <- p_hit - p_miss

  peak_pos <- which.max(running_at_hits)
  es_val <- running_at_hits[peak_pos]

  list(
    es = es_val,
    peak_rank = r_sorted[peak_pos],
    leading_edge_ranks = r_sorted[seq_len(peak_pos)]
  )
}

#' Run Microbiota GSEA with Gene-Label or LD-Preserving Circular Permutation
#'
#' @param gene_dt data.table output from aggregate_snps_to_genes() (genome-ordered).
#' @param gene_sets Named list of character vectors (microbe -> host gene symbols).
#'   If `allow_duplicates = TRUE` (Track A diagnostic), repeated symbols are retained
#'   as multiplicities; otherwise deduplicated per taxon.
#' @param trait_id Character identifier for the disease GWAS trait.
#' @param n_perm Integer number of permutations B (e.g., 10000).
#' @param perm_type "circular" (preserves LD & tandem clusters) or "gene_label".
#' @param p_weight Weighted KS exponent (default 1.0).
#' @param min_set_size Minimum mapped unique genes required to test a taxon.
#' @param allow_duplicates Logical; FALSE for Track B, TRUE only for Track A audit.
#' @param seed Integer RNG seed for exact reproducibility.
#' @return List with:
#'   - results: data.table of ES, NES, p_emp, set size, leading-edge genes
#'   - null_nes_mat: numeric matrix (n_tested_sets x n_perm) for empirical FDR
#'   - null_es_mat: numeric matrix (n_tested_sets x n_perm)
run_microbiota_gsea <- function(gene_dt,
                                gene_sets,
                                trait_id,
                                n_perm = 10000L,
                                perm_type = c("circular", "gene_label"),
                                p_weight = 1.0,
                                min_set_size = 3L,
                                allow_duplicates = FALSE,
                                seed = 20230502L) {
  perm_type <- match.arg(perm_type)
  set.seed(seed)

  # Ensure strict genome coordinate order before building index maps
  gdt <- copy(as.data.table(gene_dt))
  setorder(gdt, chr_num, start, gene_name)
  n_genes <- nrow(gdt)

  # Precompute descending score vector and inverse rank lookup:
  # inv_rank[i] gives the rank position of genome-ordered gene i in scores_desc
  ord_desc <- order(gdt$score, decreasing = TRUE)
  scores_desc <- gdt$score[ord_desc]
  ranked_gene_names <- gdt$gene_name[ord_desc]
  inv_rank <- integer(n_genes)
  inv_rank[ord_desc] <- seq_len(n_genes)

  # Map each taxon's gene set to genome-order indices
  taxa_names <- names(gene_sets)
  mapped_sets <- vector("list", length(taxa_names))
  names(mapped_sets) <- taxa_names

  for (tx in taxa_names) {
    raw_genes <- gene_sets[[tx]]
    if (!allow_duplicates) {
      uniq_genes <- unique(raw_genes)
      g_idx <- match(uniq_genes, gdt$gene_name)
      g_idx <- g_idx[!is.na(g_idx)]
      if (length(g_idx) >= min_set_size) {
        mapped_sets[[tx]] <- list(
          genomic_idx = g_idx,
          multiplicity = NULL,
          n_raw = length(raw_genes),
          n_unique = length(g_idx)
        )
      }
    } else {
      # Track A diagnostic: retain multiplicity of repeated genes within the set
      tab <- table(raw_genes)
      g_idx <- match(names(tab), gdt$gene_name)
      keep <- !is.na(g_idx)
      if (sum(keep) >= min_set_size) {
        mapped_sets[[tx]] <- list(
          genomic_idx = g_idx[keep],
          multiplicity = as.numeric(tab[keep]),
          n_raw = length(raw_genes),
          n_unique = sum(keep)
        )
      }
    }
  }

  mapped_sets <- Filter(Negate(is.null), mapped_sets)
  tested_taxa <- names(mapped_sets)
  n_sets <- length(tested_taxa)

  if (n_sets == 0L) {
    stop("No microbiota gene sets met min_set_size = ", min_set_size)
  }

  # 1. Observed ES and leading-edge genes
  obs_es <- numeric(n_sets)
  leading_edge_str <- character(n_sets)
  n_unique_vec <- integer(n_sets)
  n_raw_vec <- integer(n_sets)

  for (m in seq_len(n_sets)) {
    ms <- mapped_sets[[m]]
    hit_ranks_obs <- inv_rank[ms$genomic_idx]
    ks_res <- compute_weighted_ks_fast(
      scores_desc = scores_desc,
      hit_ranks = hit_ranks_obs,
      p_weight = p_weight,
      hit_multiplicity = ms$multiplicity
    )
    obs_es[m] <- ks_res$es
    leading_edge_str[m] <- paste(ranked_gene_names[ks_res$leading_edge_ranks], collapse = ";")
    n_unique_vec[m] <- ms$n_unique
    n_raw_vec[m] <- ms$n_raw
  }

  # 2. Coherent null permutations across all gene sets (preserves inter-taxon overlap)
  null_es_mat <- matrix(NA_real_, nrow = n_sets, ncol = n_perm,
                        dimnames = list(tested_taxa, NULL))

  if (perm_type == "circular") {
    # Draw random circular shifts along the genome ring
    shifts <- sample.int(n_genes - 1L, size = n_perm, replace = TRUE)
    for (b in seq_len(n_perm)) {
      sh <- shifts[b]
      for (m in seq_len(n_sets)) {
        ms <- mapped_sets[[m]]
        shifted_idx <- ((ms$genomic_idx + sh - 1L) %% n_genes) + 1L
        hit_ranks_b <- inv_rank[shifted_idx]
        null_es_mat[m, b] <- compute_weighted_ks_fast(
          scores_desc = scores_desc,
          hit_ranks = hit_ranks_b,
          p_weight = p_weight,
          hit_multiplicity = ms$multiplicity
        )$es
      }
    }
  } else {
    # Standard gene-label permutation (shared permutation per iteration b)
    for (b in seq_len(n_perm)) {
      perm_rank_map <- sample.int(n_genes)
      for (m in seq_len(n_sets)) {
        ms <- mapped_sets[[m]]
        hit_ranks_b <- perm_rank_map[ms$genomic_idx]
        null_es_mat[m, b] <- compute_weighted_ks_fast(
          scores_desc = scores_desc,
          hit_ranks = hit_ranks_b,
          p_weight = p_weight,
          hit_multiplicity = ms$multiplicity
        )$es
      }
    }
  }

  # 3. Size-normalized Enrichment Score (NES) & Phipson-Smyth empirical P-value
  null_mean_es <- rowMeans(null_es_mat, na.rm = TRUE)
  null_mean_es[null_mean_es <= 0] <- NA_real_

  obs_nes <- obs_es / null_mean_es
  null_nes_mat <- null_es_mat / null_mean_es

  # Exact empirical upper-tail p-value: (count(null >= obs) + 1) / (B + 1)
  n_exceed <- rowSums(null_es_mat >= obs_es, na.rm = TRUE)
  p_emp <- (n_exceed + 1.0) / (n_perm + 1.0)

  results_dt <- data.table(
    trait_id       = trait_id,
    microbe        = tested_taxa,
    n_genes_raw    = n_raw_vec,
    n_genes_unique = n_unique_vec,
    es             = obs_es,
    null_mean_es   = null_mean_es,
    nes            = obs_nes,
    p_emp          = p_emp,
    perm_type      = perm_type,
    n_perm         = n_perm,
    leading_edge   = leading_edge_str
  )

  setorder(results_dt, p_emp, -nes)

  list(
    results = results_dt,
    null_nes_mat = null_nes_mat,
    null_es_mat = null_es_mat
  )
}
