test_that("robust Z derivation survives extreme p-values", {
  p_extreme <- 1e-300
  z_robust <- compute_gwas_z(p = p_extreme, mode = "robust")
  z_log <- compute_gwas_z(
    neg_log10_p = 300,
    mode = "robust"
  )

  expect_true(is.finite(z_robust))
  expect_true(is.finite(z_log))
  expect_equal(z_robust, z_log, tolerance = 1e-10)
  expect_gt(z_robust, 37)
})

test_that("legacy underflow diagnostic remains faithful", {
  z_legacy <- compute_gwas_z(p = 1e-300, mode = "legacy")
  expect_true(is.infinite(z_legacy))
})

test_that("beta/se and two-sided p agree on the Z scale", {
  beta <- c(0.3, -0.8, 1.2)
  se <- c(0.1, 0.2, 0.3)
  p <- 2 * stats::pnorm(-abs(beta / se))

  z_beta <- compute_gwas_z(beta = beta, se = se, mode = "robust")
  z_p <- compute_gwas_z(p = p, mode = "robust")
  expect_equal(z_beta, abs(beta / se))
  expect_equal(z_beta, z_p, tolerance = 1e-12)
})

