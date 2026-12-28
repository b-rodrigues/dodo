# Stata 19 Bayesian Analysis Reference Manual — bayes: qreg
# https://www.stata.com/manuals/bayesbayesqreg.pdf
#
# Example 1: Median regression
#   use engel1857, clear
#   bayes, rseed(19): qreg foodexp income
# The manual reports posterior mean .5567276 (SD .0159401) for income and
# .084986 (SD .0143782) for _cons, plus adjusted normal-approximation
# summaries for foodexp_q50.

test_that("Bayesian manual 053 bayesqreg: median regression and adjusted summaries match manual", {
  res <- run_manual_example(
    c(
      'use "engel1857.dta", clear',
      "bayes, rseed(19): qreg foodexp income",
      'display "QR_N=" e(N)',
      'display "QR_MCMCSIZE=" e(mcmcsize)',
      'display "QR_BURNIN=" e(burnin)',
      'display "QR_NCHAINS=" e(nchains)',
      'display "QR_CLEVEL=" e(clevel)'
    ),
    data = "engel1857"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 235)
  expect_manual_output_match(res, "Bayesian quantile regression")
  expect_manual_output_match(res, "Metropolis(?:--|–|-\\s*)Hastings and Gibbs sampling")
  expect_manual_output_match(res, "Quantile = \\.5")
  expect_manual_output_match(res, "foodexp ~ asymlaplaceq")
  expect_manual_output_match(res, "normal\\(0,10000\\)")
  expect_manual_output_match(res, "igamma\\((?:0?\\.01),\\s*(?:0?\\.01)\\)")
  expect_manual_output_match(res, "Posterior model uses asymmetric Laplace likelihood")
  expect_manual_output_match(res, "Posterior summaries using normal approximation")
  expect_manual_output_match(res, "foodexp_q50")
  expect_manual_bayes_mean(res, "^\\s*income\\s+", 0.5567276, 0.0159401, occurrence = 1L)
  expect_manual_bayes_mean(res, "^\\s*_cons\\s+", 0.084986, 0.0143782, occurrence = 1L)
  expect_manual_bayes_mean(res, "^\\s*income\\s+", 0.5568266, 0.027778, occurrence = 2L)
  expect_manual_bayes_mean(res, "^\\s*_cons\\s+", 0.0849174, 0.0224273, occurrence = 2L)
  expect_manual_bayes_mean(res, "^\\s*sigma_al\\s+", 0.0377533, 0.0024907)
  inc_rows <- manual_all_row_numbers(res, "^\\s*income\\s+", min_cols = 6L)
  expect_equal(length(inc_rows), 2L)
  if (length(inc_rows) >= 2L) expect_gt(inc_rows[[2]][[2]], 1.3 * inc_rows[[1]][[2]])
  expect_equal(manual_num(res, "QR_N"), 235)
  expect_equal(manual_num(res, "QR_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "QR_BURNIN"), 2500)
  expect_equal(manual_num(res, "QR_NCHAINS"), 1)
  expect_equal(manual_num(res, "QR_CLEVEL"), 95)
})
