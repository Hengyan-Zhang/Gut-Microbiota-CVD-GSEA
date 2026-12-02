# ==============================================================================
# R/01_io_gwas.R
# Standardized GWAS I/O (TSV, TXT, OpenGWAS VCF, MiBioGen),
# GRCh37 Coordinate Verification & Numerically Stable Z-Score Derivation
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
})

#' Compute Two-Sided |Z| Statistics (Robust vs. Legacy Underflow-Prone Formula)
#'
#' @param p Numeric vector of two-sided p-values.
#' @param beta Optional numeric vector of effect sizes.
#' @param se Optional numeric vector of standard errors.
#' @param neg_log10_p Optional numeric vector of -log10(p) (e.g., OpenGWAS VCF LP).
#' @param mode "robust" (recommended) or "legacy" (reproduces qnorm(1 - p/2)).
#' @param min_se Minimum valid standard error threshold.
#' @return Numeric vector of non-negative |Z| values.
compute_gwas_z <- function(p = NULL,
                           beta = NULL,
                           se = NULL,
                           neg_log10_p = NULL,
                           mode = c("robust", "legacy"),
                           min_se = 1e-8) {
  mode <- match.arg(mode)

  n <- max(length(p), length(beta), length(neg_log10_p))
  if (n == 0L) return(numeric(0))

  if (mode == "legacy") {
    # Exact reproduction of original thesis script:
    # a <- pvalue / 2; b <- 1 - a; c <- qnorm(b)
    # Intentionally allows Inf when p < ~2.2e-16 to quantify floating-point underflow.
    if (is.null(p) && !is.null(neg_log10_p)) {
      p <- 10^(-neg_log10_p)
    }
    out <- rep(NA_real_, n)
    valid <- is.finite(p) & p >= 0 & p <= 1
    out[valid] <- stats::qnorm(1.0 - p[valid] / 2.0)
    return(out)
  }

  # Robust mode priority:
  # 1) |beta / se| when both are finite and se > min_se
  # 2) Exact log-scale conversion from -log10(p) (avoids underflow even at p < 1e-308)
  # 3) qnorm(p / 2, lower.tail = FALSE)
  z_out <- rep(NA_real_, n)

  if (!is.null(beta) && !is.null(se)) {
    ok_bs <- is.finite(beta) & is.finite(se) & se > min_se
    z_out[ok_bs] <- abs(beta[ok_bs] / se[ok_bs])
  }

  if (!is.null(neg_log10_p)) {
    need <- is.na(z_out) & is.finite(neg_log10_p) & neg_log10_p >= 0
    if (any(need)) {
      log_half_p <- -neg_log10_p[need] * log(10) - log(2)
      z_out[need] <- stats::qnorm(log_half_p, lower.tail = FALSE, log.p = TRUE)
    }
  }

  if (!is.null(p)) {
    need <- is.na(z_out) & is.finite(p) & p > 0 & p <= 1
    if (any(need)) {
      z_out[need] <- stats::qnorm(p[need] / 2.0, lower.tail = FALSE)
    }
  }

  z_out
}

#' Audit the chromosome-1 Contig Header in an OpenGWAS VCF
#'
#' @param file_path Path to a VCF or VCF.GZ file.
#' @param target_chr Contig ID to inspect (default "1").
#' @param expected_length Expected chromosome length (GRCh37 chr1 = 249250621).
#' @return List with contig_header_present, contig_length, and build_grch37.
audit_vcf_contig_header <- function(file_path,
                                    target_chr = "1",
                                    expected_length = 249250621) {
  connection <- if (grepl("\\.gz$", file_path, ignore.case = TRUE)) {
    gzfile(file_path, open = "rt")
  } else {
    file(file_path, open = "rt")
  }
  on.exit(close(connection), add = TRUE)
  header <- readLines(connection, n = 1000L, warn = FALSE)

  pattern <- paste0("^##contig=<ID=", target_chr, "(?:,|>)")
  contig_line <- header[grepl(pattern, header, perl = TRUE)]
  if (length(contig_line) == 0L) {
    return(list(
      contig_header_present = FALSE,
      contig_length = NA_real_,
      build_grch37 = FALSE
    ))
  }
  length_text <- sub(
    ".*[,[:space:]]length=([0-9]+).*",
    "\\1",
    contig_line[[1L]],
    perl = TRUE
  )
  contig_length <- suppressWarnings(as.numeric(length_text))
  list(
    contig_header_present = TRUE,
    contig_length = contig_length,
    build_grch37 = is.finite(contig_length) &&
      identical(as.numeric(contig_length), as.numeric(expected_length))
  )
}

#' Fast Vectorized Reader for IEU OpenGWAS VCF / VCF.GZ Files
#'
#' Dynamically parses the FORMAT column (e.g., ES:SE:LP:AF:SS:ID) so column order
#' variations across OpenGWAS releases never cause silent mis-parsing.
#'
#' @param file_path Path to .vcf or .vcf.gz file.
#' @param n_threads Number of data.table threads.
#' @return data.table with standardized columns: rsid, chr, pos, beta, se, neg_log10_p, p.
parse_opengwas_vcf <- function(file_path, n_threads = 4L) {
  if (!file.exists(file_path)) {
    stop("VCF file not found: ", file_path)
  }
  contig_qc <- audit_vcf_contig_header(file_path)

  is_gz <- grepl("\\.gz$", file_path, ignore.case = TRUE)
  cmd <- if (is_gz) {
    sprintf("gzip -dc %s | awk '!/^##/'", shQuote(file_path))
  } else {
    sprintf("awk '!/^##/' %s", shQuote(file_path))
  }

  raw_dt <- data.table::fread(
    cmd = cmd,
    sep = "\t",
    header = TRUE,
    nThread = n_threads,
    showProgress = FALSE
  )

  # Standardize #CHROM header and identify sample value column (col 10)
  if ("#CHROM" %in% names(raw_dt)) {
    setnames(raw_dt, "#CHROM", "CHROM")
  }
  if (ncol(raw_dt) < 10L) {
    stop("Unexpected VCF structure (< 10 columns) in: ", file_path)
  }
  sample_col <- names(raw_dt)[10L]

  # Group by unique FORMAT schema (fast path: usually only 1 schema for entire VCF)
  fmt_groups <- unique(raw_dt$FORMAT)
  parsed_chunks <- vector("list", length(fmt_groups))

  for (k in seq_along(fmt_groups)) {
    fmt_str <- fmt_groups[k]
    tokens <- strsplit(fmt_str, ":", fixed = TRUE)[[1L]]
    sub_dt <- raw_dt[FORMAT == fmt_str]

    split_vals <- data.table::tstrsplit(sub_dt[[sample_col]], ":", fixed = TRUE)

    extract_num <- function(key) {
      idx <- match(key, tokens)
      if (is.na(idx) || idx > length(split_vals)) return(rep(NA_real_, nrow(sub_dt)))
      suppressWarnings(as.numeric(split_vals[[idx]]))
    }
    extract_chr <- function(key) {
      idx <- match(key, tokens)
      if (is.na(idx) || idx > length(split_vals)) return(rep(NA_character_, nrow(sub_dt)))
      as.character(split_vals[[idx]])
    }

    beta_v <- extract_num("ES")
    se_v   <- extract_num("SE")
    lp_v   <- extract_num("LP")
    id_v   <- extract_chr("ID")

    # Fallback to VCF column 3 (ID) if FORMAT lacks ID or contains "."
    rsid_v <- fifelse(is.na(id_v) | id_v == "" | id_v == ".", as.character(sub_dt$ID), id_v)

    parsed_chunks[[k]] <- data.table(
      rsid        = rsid_v,
      chr         = as.character(sub_dt$CHROM),
      pos         = suppressWarnings(as.integer(sub_dt$POS)),
      beta        = beta_v,
      se          = se_v,
      neg_log10_p = lp_v,
      # LP is retained and converted on the log scale by compute_gwas_z().
      # It is intentionally not rounded through 10^(-LP) here.
      p           = NA_real_
    )
  }

  parsed <- rbindlist(parsed_chunks, use.names = TRUE)
  attr(parsed, "vcf_header_qc") <- contig_qc
  parsed
}

#' Read, Harmonize to GRCh37, and QC a Single Disease GWAS Summary Dataset
#'
#' @param trait_cfg Single trait entry from config/datasets.yaml.
#' @param qc_cfg `gwas_qc` list from config/params.yaml.
#' @param autosomes_only Logical; if TRUE keeps chromosomes 1..22 only.
#' @param n_threads Number of data.table threads.
#' @return List with:
#'   - data: cleaned data.table (rsid, chr, pos, beta, se, p, z_robust, z_legacy)
#'   - qc: one-row data.table summarizing filtering counts & build/underflow diagnostics
read_disease_gwas <- function(trait_cfg,
                              qc_cfg,
                              autosomes_only = TRUE,
                              n_threads = 4L) {
  fpath <- trait_cfg$local_file
  fmt   <- trait_cfg$format
  tid   <- trait_cfg$trait_id

  if (!file.exists(fpath)) {
    stop(sprintf("[%s] GWAS file not found: %s", tid, fpath))
  }

  build_shift_rate <- NA_real_
  vcf_header_qc <- list(
    contig_header_present = NA,
    contig_length = NA_real_,
    build_grch37 = NA
  )

  if (fmt == "opengwas_vcf") {
    dt <- parse_opengwas_vcf(fpath, n_threads = n_threads)
    vcf_header_qc <- attr(dt, "vcf_header_qc")
    if (!isTRUE(vcf_header_qc$build_grch37)) {
      warning(
        "[", tid, "] VCF chr1 contig length is not GRCh37 249250621: ",
        vcf_header_qc$contig_length
      )
    }
  } else if (fmt == "gwas_catalog_tsv") {
    raw_dt <- data.table::fread(fpath, sep = "\t", nThread = n_threads, showProgress = FALSE)
    cols <- trait_cfg$columns

    use_orig <- isTRUE(trait_cfg$prefer_original_grch37_cols) &&
      all(c(cols$chr_orig, cols$pos_orig) %in% names(raw_dt))

    chr_col <- if (use_orig) cols$chr_orig else cols$chr_hm
    pos_col <- if (use_orig) cols$pos_orig else cols$pos_hm

    # Audit GRCh37 vs GRCh38 coordinate discrepancy if both columns are present
    if (all(c(cols$pos_orig, cols$pos_hm) %in% names(raw_dt))) {
      p_orig <- suppressWarnings(as.integer(raw_dt[[cols$pos_orig]]))
      p_hm   <- suppressWarnings(as.integer(raw_dt[[cols$pos_hm]]))
      both_ok <- !is.na(p_orig) & !is.na(p_hm)
      if (any(both_ok)) {
        build_shift_rate <- mean(p_orig[both_ok] != p_hm[both_ok])
      }
    }

    rsid_col <- if (cols$rsid %in% names(raw_dt)) cols$rsid else "variant_id"

    dt <- data.table(
      rsid        = as.character(raw_dt[[rsid_col]]),
      chr         = as.character(raw_dt[[chr_col]]),
      pos         = suppressWarnings(as.integer(raw_dt[[pos_col]])),
      beta        = suppressWarnings(as.numeric(raw_dt[[cols$beta]])),
      se          = suppressWarnings(as.numeric(raw_dt[[cols$se]])),
      neg_log10_p = NA_real_,
      p           = suppressWarnings(as.numeric(raw_dt[[cols$p]]))
    )
  } else if (fmt %in% c("hermes_txt", "synthetic_tsv")) {
    raw_dt <- data.table::fread(fpath, nThread = n_threads, showProgress = FALSE)
    cols <- trait_cfg$columns
    dt <- data.table(
      rsid        = as.character(raw_dt[[cols$rsid]]),
      chr         = as.character(raw_dt[[cols$chr]]),
      pos         = suppressWarnings(as.integer(raw_dt[[cols$pos]])),
      beta        = if (!is.null(cols$beta) && cols$beta %in% names(raw_dt)) suppressWarnings(as.numeric(raw_dt[[cols$beta]])) else NA_real_,
      se          = if (!is.null(cols$se) && cols$se %in% names(raw_dt)) suppressWarnings(as.numeric(raw_dt[[cols$se]])) else NA_real_,
      neg_log10_p = NA_real_,
      p           = suppressWarnings(as.numeric(raw_dt[[cols$p]]))
    )
  } else {
    stop(sprintf("[%s] Unsupported GWAS format: %s", tid, fmt))
  }

  n_raw <- nrow(dt)

  # Standardize chromosome labels (strip leading "chr")
  dt[, chr := sub("^chr", "", trimws(chr), ignore.case = TRUE)]

  # Basic coordinate and p-value validity filtering
  valid_chr <- if (autosomes_only) as.character(1:22) else c(as.character(1:22), "X", "Y")
  dt <- dt[chr %in% valid_chr & !is.na(pos) & pos > 0L]
  n_after_coord <- nrow(dt)

  # Derive both robust and legacy Z-scores for Track A vs. Track B auditing
  dt[, z_robust := compute_gwas_z(
    p = p, beta = beta, se = se, neg_log10_p = neg_log10_p,
    mode = "robust", min_se = qc_cfg$min_se
  )]
  dt[, z_legacy := compute_gwas_z(
    p = p, neg_log10_p = neg_log10_p,
    mode = "legacy"
  )]

  n_legacy_inf <- sum(is.infinite(dt$z_legacy), na.rm = TRUE)

  # Keep rows with valid finite robust Z and valid p-value
  dt[, p_clean := fifelse(
    is.finite(p) & p > 0 & p <= qc_cfg$max_p,
    pmax(p, qc_cfg$min_p_floor),
    fifelse(is.finite(z_robust), pmax(2.0 * stats::pnorm(z_robust, lower.tail = FALSE), qc_cfg$min_p_floor), NA_real_)
  )]

  dt <- dt[is.finite(z_robust) & is.finite(p_clean)]

  # Deduplicate by (chr, pos): keep strongest signal if multi-allelic/duplicated
  setorder(dt, chr, pos, -z_robust)
  dt <- unique(dt, by = c("chr", "pos"))
  n_final <- nrow(dt)

  qc_dt <- data.table(
    trait_id                = tid,
    format                  = fmt,
    ancestry                = trait_cfg$ancestry,
    n_snps_raw              = n_raw,
    n_snps_after_coord      = n_after_coord,
    n_snps_final            = n_final,
    n_removed_total         = n_raw - n_final,
    n_legacy_z_inf          = n_legacy_inf,
    max_z_robust            = max(dt$z_robust, na.rm = TRUE),
    pct_hm_vs_orig_pos_diff = round(100 * build_shift_rate, 2),
    vcf_contig1_header_present = vcf_header_qc$contig_header_present,
    vcf_contig1_length         = vcf_header_qc$contig_length,
    vcf_build_grch37           = vcf_header_qc$build_grch37
  )

  list(
    data = dt[, .(rsid, chr, pos, beta, se, p = p_clean, z_robust, z_legacy)],
    qc   = qc_dt
  )
}

#' Read & Filter MiBioGen Gut Microbiota GWAS Summary Files
#'
#' @param mibiogen_cfg `microbiota_gwas` entry from config/datasets.yaml.
#' @param p_threshold Association threshold (default 5e-8 per 2023 lab notes).
#' @param autosomes_only Logical; restrict to chr 1..22.
#' @param n_threads Number of data.table threads.
#' @return data.table with columns: microbe, chr, pos, rsid, z, p.
read_mibiogen_snps <- function(mibiogen_cfg,
                               p_threshold = 5e-8,
                               autosomes_only = TRUE,
                               n_threads = 4L) {
  dir_path <- mibiogen_cfg$local_dir
  if (!dir.exists(dir_path)) {
    stop("MiBioGen directory not found: ", dir_path)
  }

  files <- list.files(
    dir_path,
    pattern = mibiogen_cfg$file_pattern,
    full.names = TRUE,
    recursive = TRUE
  )
  if (length(files) == 0L) {
    stop("No MiBioGen summary files matching pattern found in: ", dir_path)
  }

  cols <- mibiogen_cfg$columns
  req_cols <- c(cols$taxon, cols$chr, cols$pos, cols$rsid, cols$z, cols$p)
  valid_chr <- if (autosomes_only) as.character(1:22) else c(as.character(1:22), "X", "Y")

  hits_list <- lapply(files, function(f) {
    dt <- data.table::fread(
      f,
      select = req_cols,
      nThread = n_threads,
      showProgress = FALSE
    )
    setnames(dt, old = req_cols, new = c("microbe", "chr", "pos", "rsid", "z", "p"))
    dt[, p := suppressWarnings(as.numeric(p))]
    dt <- dt[is.finite(p) & p < p_threshold]
    if (nrow(dt) == 0L) return(NULL)

    dt[, chr := sub("^chr", "", trimws(as.character(chr)), ignore.case = TRUE)]
    dt[, pos := suppressWarnings(as.integer(pos))]
    dt[, z   := suppressWarnings(as.numeric(z))]
    dt[chr %in% valid_chr & !is.na(pos) & pos > 0L]
  })

  hits_dt <- rbindlist(Filter(Negate(is.null), hits_list), use.names = TRUE)
  if (nrow(hits_dt) == 0L) {
    warning("Zero MiBioGen SNPs passed p_threshold = ", p_threshold)
  }
  hits_dt[]
}
