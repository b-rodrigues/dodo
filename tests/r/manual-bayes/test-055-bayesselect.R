# Stata 19 Bayesian Analysis Reference Manual — bayesselect
# https://www.stata.com/manuals/bayesbayesselect.pdf
#
# Example 1: Variable selection using the default horseshoe prior
#   use bmaintro, clear
#   bayesselect y x1-x10, rseed(19)
# The manual reports posterior mean 5.118244 (SD .0870914) for x10 and
# 1.18836 (SD .0717654) for x2, with inclusion coefficients near 1.

test_that("Bayesian manual 055 bayesselect: default horseshoe variable selection matches manual", {
  res <- run_manual_example(
    c(
      'use "bmaintro.dta", clear',
      "bayesselect y x1-x10, rseed(19)",
      'display "BS_N=" e(N)',
      'display "BS_MCMCSIZE=" e(mcmcsize)',
      'display "BS_BURNIN=" e(burnin)',
      'display "BS_CUTOFF=" e(cutoff)',
      'display "BS_CONJUGATE=" e(conjugate)',
      'display "BS_PRIORSIGMA=" e(priorsigma)'
    ),
    data = "bmaintro"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 200)
  expect_manual_output_match(res, "Bayesian variable selection")
  expect_manual_output_match(res, "y ~ normal\\(xb_y,\\{sigma2\\}\\)")
  expect_manual_output_match(res, "\\{y:x1 \\.\\.\\. x10\\} ~ glshrinkage\\(1,\\{tau\\},\\{lambdas\\}\\)")
  expect_manual_output_match(res, "\\{y:_cons\\} ~ normal\\(0,10000\\)")
  expect_manual_output_match(res, "\\{sigma2\\} ~ jeffreys")
  expect_manual_output_match(res, "Hyperprior:")
  expect_manual_output_match(res, "Inclusion")
  expect_manual_bayes_mean(res, "^\\s*x10\\s+", 5.118244, 0.0870914, has_median = FALSE)
  expect_manual_bayes_mean(res, "^\\s*x2\\s+", 1.18836, 0.0717654, has_median = FALSE)
  expect_manual_row_approx(
    res, "^\\s*x10\\s+",
    c(5.118244, 0.0870914, 0.0008709, 4.950923, 5.29129, 1.00),
    tol = c(0.05, 0.02, 0.005, 0.05, 0.05, 0.05),
    label = "bayesselect x10 coefficient/inclusion row"
  )
  expect_manual_row_approx(
    res, "^\\s*x2\\s+",
    c(1.18836, 0.0717654, 0.0007421, 1.048757, 1.328171, 0.95),
    tol = c(0.05, 0.02, 0.005, 0.05, 0.05, 0.05),
    label = "bayesselect x2 coefficient/inclusion row"
  )
  expect_manual_bayes_mean(res, "^\\s*_cons\\s+", 0.603351, 0.0788468)
  expect_manual_bayes_mean(res, "^\\s*sigma2\\s+", 1.16503, 0.1206306)
  expect_equal(manual_num(res, "BS_N"), 200)
  expect_equal(manual_num(res, "BS_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "BS_BURNIN"), 2500)
  expect_equal(manual_num(res, "BS_CUTOFF"), 0.1)
  expect_equal(manual_num(res, "BS_CONJUGATE"), 0)
  expect_equal(manual_num(res, "BS_PRIORSIGMA"), 100)
})
