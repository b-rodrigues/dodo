# Stata 19 Bayesian Analysis Reference Manual — bayespredict
# https://www.stata.com/manuals/bayesbayespredict.pdf
#
# Bayesian predictions (Hoff 2009 rare infectious disease beta-binomial model)
#   set obs 1
#   generate byte y = 0
#   bayesmh y, likelihood(dbinomial({theta}, 20)) ///
#       prior({theta}, beta(2, 20)) saving(betabin_mcmc) rseed(16)
# Example 1: Predicting the number of infected subjects
#   bayespredict {_ysim}, saving(betabin_pred) rseed(16)
#   describe using betabin_pred
# Example 2: Summarizing prediction results
#   bayesstats summary {_ysim} using betabin_pred
# Example 5: Posterior summaries of simulated outcomes
#   bayespredict pmean, mean rseed(16)
#   summarize pmean
# The saved prediction dataset has 10,000 MCMC replicates and variables
# _chain, _index, _frequency, and simulated/expected outcome variables
# _ysim1_1 and _mu1_1 (one per observation and outcome).

test_that("Bayesian manual 051 bayespredict: beta-binomial posterior predictions match manual", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 1",
      "generate byte y = 0",
      "bayesmh y, likelihood(dbinomial({theta}, 20)) ///",
      "  prior({theta}, beta(2, 20)) saving(betabin_mcmc) rseed(16)",
      "bayespredict {_ysim}, saving(betabin_pred) rseed(16)",
      'display "BP_DTA=" fileexists("betabin_pred.dta")',
      'display "BP_STER=" fileexists("betabin_pred.ster")',
      "describe using betabin_pred",
      "bayesstats summary {_ysim} using betabin_pred",
      "bayespredict pmean, mean rseed(16)",
      "summarize pmean",
      'display "BP_PMEAN_N=" r(N)',
      'display "BP_PMEAN=" r(mean)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 1)
  expect_manual_output_match(res, "Bayesian binomial model")
  expect_manual_output_match(res, "y ~ binomial\\(\\{theta\\},20\\)")
  expect_manual_output_match(res, "Prior:")
  expect_manual_output_match(res, "\\{theta\\} ~ beta\\(2,20\\)")
  expect_manual_bayes_mean(res, "^\\s*theta\\s+", 0.0476128, 0.0320509)

  expect_manual_output_match(res, "Computing predictions")
  expect_manual_output_match(res, "file betabin_pred\\.dta saved")
  expect_manual_output_match(res, "file betabin_pred\\.ster saved")
  expect_manual_output_match(res, "Observations:\\s+10,000")
  expect_manual_output_match(res, "Variables:\\s+5")
  expect_manual_output_match(res, "_chain")
  expect_manual_output_match(res, "_index")
  expect_manual_output_match(res, "_ysim1_1")
  expect_manual_output_match(res, "_mu1_1")
  expect_manual_output_match(res, "_frequency")
  expect_equal(manual_num(res, "BP_DTA"), 1)
  expect_equal(manual_num(res, "BP_STER"), 1)

  expect_manual_output_match(res, "Posterior summary statistics")
  expect_manual_output_match(res, "MCMC sample size =\\s+10,000")
  expect_manual_bayes_mean(res, "^\\s*_ysim1_1\\s+", 0.9526, 1.145899)

  expect_manual_output_match(res, "^\\s*pmean\\s*(?:[|│]\\s*)?1\\s+\\.?[0-9]")
  expect_equal(manual_num(res, "BP_PMEAN_N"), 1)
  expect_manual_num_approx(res, "BP_PMEAN", 0.9526, tol = 0.05)
})
