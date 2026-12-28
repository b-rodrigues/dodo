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
      'display "VAR_MLAG=" e(mlag)',
      "matrix var_m = e(mean)",
      "local cnames : colfullnames var_m",
      'display "VAR_CNAMES=" "`cnames\'"',
      'display "VAR_L1_INV_MEAN=" e(mean)[1,1]',
      'display "VAR_L1_INV_SD=" e(sd)[1,1]',
      'display "VAR_L2_INV_MEAN=" e(mean)[1,2]'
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
  expect_true(grepl("^dln_inv:L1?\\.dln_inv\\b", manual_tag(res, "VAR_CNAMES")))
  expect_manual_num_approx(res, "VAR_L1_INV_MEAN", 0.4808475, tol = 0.02)
  expect_manual_num_approx(res, "VAR_L1_INV_SD", 0.103581, tol = 0.02)
  expect_manual_num_approx(res, "VAR_L2_INV_MEAN", 0.0068788, tol = 0.02)
  expect_equal(length(manual_all_row_numbers(res, "^\\s*L1\\.\\s+", min_cols = 6L)), 9L)
  expect_equal(length(manual_all_row_numbers(res, "^\\s*L2\\.\\s+", min_cols = 6L)), 9L)
  expect_manual_bayes_mean(res, "^\\s*L1\\.\\s+", 0.4808475, 0.103581, occurrence = 1L)
  expect_manual_row_approx(res, "^\\s*Sigma_1_1\\s+", c(0.0039149, 0.0006512), tol = 0.0003, label = "VAR Sigma_1_1")
  expect_equal(manual_num(res, "VAR_MLAG"), 2)
})
