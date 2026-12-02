# ==============================================================================
# R/04_multiple_testing.R
# Multi-Level Type I Error Control & Null Calibration Diagnostics
# ==============================================================================

suppressPackageStartupMessages({
  library(data.table)
  library(ggplot2)
})

#' Compute Subramanian et al. (2005) Empirical Permutation FDR for One-Sided NES
#'
#' For each observed NES*, estimates:
#'   FDR(NES*) = [ P_null(NES >= NES*) ] / [ P_obs(NES >= NES*) ]
#' capped at 1.0 and enforced to be monotone non-increasing with respect to NES*.
#'
#' @param obs_nes Numeric vector of observed NES values (length M).
#' @param null_nes_mat Numeric matrix (M x B) of null NES values from permutations.
#' @return Numeric vector of empirical FDR values aligned with `obs_nes`.
compute_empirical_perm_fdr <- function(obs_nes, null_nes_mat) {
  m_sets <- length(obs_nes)
  null_vec <- as.numeric(null_nes_mat)
  null_vec <- null_vec[is.finite(null_vec)]
  n_null_total <- length(null_vec)

  if (m_sets == 0L || n_null_total == 0L) {
    return(rep(NA_real_, m_sets))
  }

  # Sort null NES once for O(log(M*B)) tail lookups via findInterval
  null_sorted <- sort(null_vec, method = "radix")
  obs_valid <- obs_nes[is.finite(obs_nes)]
  n_obs_valid <- length(obs_valid)

  raw_fdr <- rep(NA_real_, m_sets)
  for (i in seq_len(m_sets)) {
    val <- obs_nes[i]
    if (!is.finite(val)) next

    # Fraction of null NES >= val
    n_null_ge <- n_null_total - findInterval(val, null_sorted, left.open = TRUE)
    frac_null <- n_null_ge / n_null_total

    # Fraction of observed NES >= val
    frac_obs <- sum(obs_valid >= val) / n_obs_valid
    raw_fdr[i] <- min(1.0, frac_null / frac_obs)
  }

  # Enforce step-up monotonicity (q-value convention: NES_1 >= ... >= NES_M => q_1 <= ... <= q_M)
  ord_desc <- order(obs_nes, decreasing = TRUE, na.last = TRUE)
  valid_desc <- ord_desc[is.finite(obs_nes[ord_desc])]
  if (length(valid_desc) > 0L) {
    mono_fdr <- rev(cummin(rev(raw_fdr[valid_desc])))
    raw_fdr[valid_desc] <- mono_fdr
  }

  raw_fdr
}

#' Apply Multi-Level Type I Error Control Across All Traits and Taxa
#'
#' @param gsea_list Named list of outputs from run_microbiota_gsea(), keyed by trait_id.
#' @param alpha Nominal significance threshold (default 0.05).
#' @param fdr_cutoff FDR significance threshold (default 0.05).
#' @param fdr_suggestive Exploratory GSEA FDR threshold (default 0.25).
#' @return Consolidated data.table with within-trait and study-wide adjustments.
apply_type1_error_control <- function(gsea_list,
                                      alpha = 0.05,
                                      fdr_cutoff = 0.05,
                                      fdr_suggestive = 0.25) {
  trait_ids <- names(gsea_list)
  if (is.null(trait_ids) || length(trait_ids) == 0L) {
    stop("gsea_list must be a non-empty named list keyed by trait_id.")
  }

  # 1. Within-trait adjustments (BH, Bonferroni, empirical permutation FDR)
  per_trait_tables <- lapply(trait_ids, function(tid) {
    obj <- gsea_list[[tid]]
    dt <- copy(obj$results)

    # Align null_nes_mat row order with dt$microbe
    null_mat <- obj$null_nes_mat[dt$microbe, , drop = FALSE]

    dt[, fdr_bh_within      := stats::p.adjust(p_emp, method = "BH")]
    dt[, p_bonf_within      := stats::p.adjust(p_emp, method = "bonferroni")]
    dt[, fdr_perm_within    := compute_empirical_perm_fdr(nes, null_mat)]
    dt
  })

  all_dt <- rbindlist(per_trait_tables, use.names = TRUE, fill = TRUE)

  # 2. Study-wide adjustments across all traits x taxa
  all_dt[, fdr_bh_studywide   := stats::p.adjust(p_emp, method = "BH")]
  all_dt[, p_bonf_studywide   := stats::p.adjust(p_emp, method = "bonferroni")]

  # Pool null NES matrices across all traits for study-wide empirical permutation FDR
  pooled_null_mat <- do.call(rbind, lapply(trait_ids, function(tid) {
    obj <- gsea_list[[tid]]
    obj$null_nes_mat[obj$results$microbe, , drop = FALSE]
  }))
  all_dt[, fdr_perm_studywide := compute_empirical_perm_fdr(nes, pooled_null_mat)]

  # 3. Clean significance tier flags for downstream ORA and thesis comparison
  all_dt[, sig_nominal          := p_emp < alpha]
  all_dt[, sig_fdr_within       := fdr_bh_within < fdr_cutoff]
  all_dt[, sig_fdr_studywide    := fdr_bh_studywide < fdr_cutoff]
  all_dt[, sig_perm_studywide   := fdr_perm_studywide < fdr_cutoff]
  all_dt[, sig_suggestive_gsea  := fdr_perm_studywide < fdr_suggestive]
  all_dt[, sig_bonf_studywide   := p_bonf_studywide < alpha]

  setorder(all_dt, fdr_bh_studywide, p_emp, -nes)
  all_dt[]
}

#' Compute Inflation Factor Lambda from Empirical P-values
#'
#' @param p_values Numeric vector of p-values in (0, 1].
#' @return Scalar numeric lambda (1.0 indicates well-calibrated null).
compute_inflation_lambda <- function(p_values) {
  p_clean <- p_values[is.finite(p_values) & p_values > 0 & p_values <= 1]
  if (length(p_clean) < 2L) return(NA_real_)
  chisq_obs <- stats::qchisq(1.0 - p_clean, df = 1L)
  stats::median(chisq_obs) / stats::qchisq(0.5, df = 1L)
}

#' Generate QQ Calibration Plot Comparing Tracks / Permutation Schemes
#'
#' @param results_dt data.table containing columns: p_emp, track_label
#' @param output_path Optional file path (PDF/PNG) to save the figure.
#' @return ggplot object.
plot_qq_calibration <- function(results_dt, output_path = NULL) {
  dt <- copy(as.data.table(results_dt))
  if (!"track_label" %in% names(dt)) {
    dt[, track_label := "Primary"]
  }

  qq_dt <- dt[is.finite(p_emp) & p_emp > 0 & p_emp <= 1, {
    n <- .N
    p_obs <- sort(p_emp)
    i <- seq_len(n)
    p_exp <- (i - 0.5) / n
    ci_lo <- stats::qbeta(0.025, shape1 = i, shape2 = n - i + 1L)
    ci_hi <- stats::qbeta(0.975, shape1 = i, shape2 = n - i + 1L)
    lam   <- compute_inflation_lambda(p_emp)
    .(
      neglog10_exp   = -log10(p_exp),
      neglog10_obs   = -log10(p_obs),
      neglog10_ci_lo = -log10(ci_hi),
      neglog10_ci_hi = -log10(ci_lo),
      facet_title    = sprintf("%s (lambda = %.2f, M = %d)", .BY$track_label, lam, n)
    )
  }, by = track_label]

  p <- ggplot(qq_dt, aes(x = neglog10_exp, y = neglog10_obs)) +
    geom_ribbon(aes(ymin = neglog10_ci_lo, ymax = neglog10_ci_hi),
                fill = "grey82", alpha = 0.6) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "#B22222") +
    geom_point(size = 1.8, alpha = 0.85, color = "#1F4E79") +
    facet_wrap(~ facet_title, scales = "free") +
    labs(
      title = "Microbiota-CVD GSEA P-value Calibration (QQ Diagnostics)",
      subtitle = "Shaded band indicates 95% pointwise Beta confidence interval under the global null",
      x = expression(Expected~~-log[10](italic(P))),
      y = expression(Observed~~-log[10](italic(P)))
    ) +
    theme_bw(base_size = 11) +
    theme(
      panel.grid.minor = element_blank(),
      strip.background = element_rect(fill = "#F2F4F7")
    )

  if (!is.null(output_path)) {
    dir.create(dirname(output_path), recursive = TRUE, showWarnings = FALSE)
    ggsave(output_path, plot = p, width = 9, height = 4.5, dpi = 300)
  }

  p
}
