test_that("weighted KS statistic matches a hand calculation", {
  result <- compute_weighted_ks_fast(
    scores_desc = c(4, 3, 2, 1),
    hit_ranks = c(1L, 3L),
    p_weight = 1
  )

  expect_equal(result$es, 2 / 3, tolerance = 1e-12)
  expect_equal(result$peak_rank, 1L)
  expect_equal(result$leading_edge_ranks, 1L)
})

test_that("weighted KS rejects an all-gene set", {
  result <- compute_weighted_ks_fast(
    scores_desc = c(4, 3, 2, 1),
    hit_ranks = 1:4,
    p_weight = 1
  )
  expect_true(is.na(result$es))
})

test_that("planted signal wins and the duplicate trap is controlled", {
  fixture <- build_synthetic_gsea(n_perm = 500L)
  signal_taxon <- fixture$truth[key == "signal_taxon", value]
  trap_taxon <- fixture$truth[key == "trap_taxon", value]

  signal_result <- fixture$track_b$results[microbe == signal_taxon]
  trap_a <- fixture$track_a$results[microbe == trap_taxon]
  trap_b <- fixture$track_b$results[microbe == trap_taxon]

  signal_rank <- match(
    signal_taxon,
    fixture$track_b$results[order(p_emp), microbe]
  )
  expect_equal(signal_rank, 1L)
  expect_lt(signal_result$p_emp, 0.05)
  expect_gt(trap_a$nes / trap_b$nes, 1.10)
  expect_gte(trap_b$p_emp, 0.05)
})

test_that("duplication audit separates raw and deduplicated pairs", {
  fixture <- build_synthetic_gsea(n_perm = 100L)
  trap_taxon <- fixture$truth[key == "trap_taxon", value]
  trap_audit <- fixture$track_a_obj$duplication_audit[microbe == trap_taxon]

  expect_equal(trap_audit$n_unique_genes, 20L)
  expect_gt(trap_audit$n_raw_pairs, trap_audit$n_unique_genes)
  expect_equal(
    trap_audit$max_pairs_per_gene,
    TEST_CONFIG$datasets$synthetic_smoke$trap_top_gene_multiplicity
  )
})

