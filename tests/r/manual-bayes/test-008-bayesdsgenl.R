# Stata 19 Bayesian Analysis Reference Manual — bayes: dsgenl
# https://www.stata.com/manuals/bayesbayesdsgenl.pdf
#
# Quick start:
#   bayes, prior({rho}, uniform(0,1)) prior({alpha}, beta(5,5)):
#       dsgenl (y = z^({alpha})) (ln(F.z) = {rho}*ln(z)),
#              exostate(z) observed(y)
# The manual fits a nonlinear DSGE model with beta and uniform priors.

test_that("Bayesian manual 008 bayesdsgenl: nonlinear DSGE model fits with configured priors", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 120",
      "generate t = _n",
      "generate y = exp(0.8^t * cos(t/3) + 0.1*sin(t))",
      "tsset t",
      "bayes, prior({rho}, uniform(0,1)) prior({alpha}, beta(5,5)) rseed(17): ///",
      "  dsgenl (y = z^({alpha})) (ln(F.z) = {rho}*ln(z)), ///",
      "         exostate(z) observed(y)",
      'display "DSGENL_CMD=" e(cmd)',
      'display "DSGENL_N=" e(N)',
      'display "DSGENL_MCMCSIZE=" e(mcmcsize)',
      'display "DSGENL_BURNIN=" e(burnin)',
      'display "DSGENL_NCHAINS=" e(nchains)',
      'display "DSGENL_CLEVEL=" e(clevel)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 120)
  expect_equal(manual_tag(res, "DSGENL_CMD"), "dsgenl")
  expect_manual_output_match(res, "uniform\\(0,\\s*1\\)")
  expect_manual_output_match(res, "beta\\(5,\\s*5\\)")
  expect_manual_output_match(res, "^\\s*rho\\s*(?:[|│]\\s*)?[-.0-9]+")
  expect_manual_output_match(res, "^\\s*alpha\\s*(?:[|│]\\s*)?[-.0-9]+")
  expect_equal(manual_num(res, "DSGENL_N"), 120)
  expect_equal(manual_num(res, "DSGENL_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "DSGENL_BURNIN"), 2500)
  expect_equal(manual_num(res, "DSGENL_NCHAINS"), 1)
  expect_equal(manual_num(res, "DSGENL_CLEVEL"), 95)
})
