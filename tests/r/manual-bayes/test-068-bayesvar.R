# Stata 19 Bayesian Analysis Reference Manual — bayes: var
# https://www.stata.com/manuals/bayesbayesvar.pdf
#
# Example 1: Default Bayesian VAR model
#   use lutkepohl2, clear
#   tsset qtr
#   bayes, rseed(17) nchains(3):
#       var dln_inv dln_inc dln_consump if qtr<=tq(1978q4)
# The manual reports 73 observations (1960q4 through 1978q4) and three chains.

test_that("Bayesian manual 068 bayesvar: default conjugate Minnesota-prior VAR matches manual", {
  res <- run_manual_example(
    c(
      'use "lutkepohl2.dta", clear',
      "tsset qtr",
      "bayes, rseed(17) nchains(3): ///",
      "  var dln_inv dln_inc dln_consump if qtr<=tq(1978q4)",
      'display "VAR_N=" e(N)',
      'display "VAR_MCMCSIZE=" e(mcmcsize)',
      'display "VAR_BURNIN=" e(burnin)',
      'display "VAR_NCHAINS=" e(nchains)',
      'display "VAR_CLEVEL=" e(clevel)',
      'display "VAR_MLAG=" e(mlag)'
    ),
    data = "lutkepohl2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Bayesian vector autoregression")
  expect_manual_output_match(res, "Model summary")
  expect_manual_output_match(res, "Likelihood:")
  expect_manual_output_match(res, "Sample: 1960q4 thru 1978q4")
  expect_manual_output_match(res, "Number of chains\\s*=\\s*3")
  expect_manual_output_match(res, "Per MCMC chain:")
  expect_manual_output_match(res, "Iterations\\s*=\\s*12,500")
  expect_manual_output_match(res, "Burn-in\\s*=\\s*2,500")
  expect_manual_output_match(res, "Sample size\\s*=\\s*10,000")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*73")
  expect_manual_output_match(res, "Equal-tailed")
  expect_manual_output_match(res, "\\[95% cred\\. interval\\]")
  expect_manual_output_match(res, "dln_inv")
  expect_manual_output_match(res, "L1\\.")
  expect_manual_output_match(res, "Sigma_1_1")
  expect_equal(manual_num(res, "VAR_N"), 73)
  expect_equal(manual_num(res, "VAR_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "VAR_BURNIN"), 2500)
  expect_equal(manual_num(res, "VAR_NCHAINS"), 3)
  expect_equal(manual_num(res, "VAR_CLEVEL"), 95)
  expect_manual_row_approx(res, "^\\s*L1\\.\\s+", c(0.4808475, 0.103581), tol = 0.02, label = "VAR dln_inv L1")
  expect_manual_row_approx(res, "^\\s*Sigma_1_1\\s+", c(0.0039149, 0.0006512), tol = 0.0003, label = "VAR Sigma_1_1")
  expect_equal(manual_num(res, "VAR_MLAG"), 2)
})
