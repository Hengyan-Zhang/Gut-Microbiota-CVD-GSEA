test_that("BH adjustment matches stats::p.adjust", {
  p <- c(0.001, 0.01, 0.04, 0.2, 0.9)
  expect_equal(
    stats::p.adjust(p, method = "BH"),
    p.adjust(p, method = "BH")
  )
})

test_that("empirical permutation FDR is bounded and monotone", {
  obs <- c(0.7, 1.0, 1.3, 1.8)
  set.seed(123)
  null_mat <- matrix(stats::rnorm(4 * 1000, mean = 1, sd = 0.2), nrow = 4)
  q <- compute_empirical_perm_fdr(obs, null_mat)

  expect_true(all(is.finite(q)))
  expect_true(all(q >= 0 & q <= 1))
  expect_true(all(diff(q) <= 1e-12))
})

test_that("null p-values have calibrated nominal Type I error", {
  set.seed(TEST_CONFIG$params$project$seed)
  p_null <- stats::runif(20000)
  type1_rate <- mean(p_null < TEST_CONFIG$params$type1_error$alpha)
  expect_gte(type1_rate, 0.04)
  expect_lte(type1_rate, 0.06)
  expect_equal(
    compute_inflation_lambda(p_null),
    1,
    tolerance = 0.08
  )
})

