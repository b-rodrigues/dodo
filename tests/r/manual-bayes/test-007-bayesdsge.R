# Stata 19 Bayesian Analysis Reference Manual — bayes: dsge
# https://www.stata.com/manuals/bayesbayesdsge.pdf
#
# Quick start:
#   tsset
#   bayes, prior({rho}, uniform(0,1)): dsge (y = z) (F.z = {rho}*z, state)
# The manual fits an AR(1) state-space model with a uniform prior on {rho}.

test_that("Bayesian manual 007 bayesdsge: linear AR(1) DSGE model fits with uniform prior", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 120",
      "generate t = _n",
      "generate y = 0.8^t * cos(t/3) + 0.1*sin(t)",
      "tsset t",
      "bayes, prior({rho}, uniform(0,1)) rseed(17): ///",
      "  dsge (y = z) (F.z = {rho}*z, state)",
      'display "DSGE_CMD=" e(cmd)',
      'display "DSGE_N=" e(N)',
      'display "DSGE_MCMCSIZE=" e(mcmcsize)',
      'display "DSGE_BURNIN=" e(burnin)',
      'display "DSGE_NCHAINS=" e(nchains)',
      'display "DSGE_CLEVEL=" e(clevel)'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 120)
  expect_equal(manual_tag(res, "DSGE_CMD"), "dsge")
  expect_manual_output_match(res, "uniform\\(0,\\s*1\\)")
  expect_manual_bayes_param_row(res, "^\\s*rho\\s+")
  expect_manual_bayes_param_row(res, "^\\s*sd\\(e\\.z\\)\\s+", positive = TRUE)
  expect_equal(manual_num(res, "DSGE_N"), 120)
  expect_equal(manual_num(res, "DSGE_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "DSGE_BURNIN"), 2500)
  expect_equal(manual_num(res, "DSGE_NCHAINS"), 1)
  expect_equal(manual_num(res, "DSGE_CLEVEL"), 95)
})
