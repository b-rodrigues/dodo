# Stata 19 Bayesian Analysis Reference Manual — bayes: xtpoisson
# https://www.stata.com/manuals/bayesbayesxtpoisson.pdf
#
# Example 1: random-effects Poisson model for ship accidents
#   use ships, clear
#   xtset ship
#   bayes, burnin(5000) rseed(17):
#       xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79,
#       exp(service) irr
# The manual reports posterior IRRs 1.482028 for op_75_79, 2.056534 for
# co_65_69, 2.365398 for co_70_74, 1.641278 for co_75_79, and alpha .182512.

test_that("Bayesian manual 075 bayesxtpoisson: random-effects Poisson IRRs match manual", {
  res <- run_manual_example(
    c(
      'use "ships.dta", clear',
      "xtset ship",
      "bayes, burnin(5000) rseed(17): ///",
      "  xtpoisson accident op_75_79 co_65_69 co_70_74 co_75_79, ///",
      "  exp(service) irr",
      'display "XTP_N=" e(N)',
      'display "XTP_MCMCSIZE=" e(mcmcsize)',
      'display "XTP_BURNIN=" e(burnin)',
      'display "XTP_NCHAINS=" e(nchains)',
      'display "XTP_CLEVEL=" e(clevel)'
    ),
    data = "ships"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(
    res, n_obs = 34, iterations = "15,000", burnin = "5,000", sample = "10,000"
  )
  expect_manual_output_match(res, "Bayesian RE Poisson regression")
  expect_manual_output_match(res, "Group variable: ship")
  expect_manual_output_match(res, "Number of groups\\s*=\\s*5")
  expect_manual_output_match(res, "IRR\\s+Std\\. dev\\.")
  expect_manual_bayes_mean(res, "^\\s*op_75_79\\s+", 1.482028, 0.1872034)
  expect_manual_bayes_mean(res, "^\\s*co_65_69\\s+", 2.056534, 0.3147425)
  expect_manual_bayes_mean(res, "^\\s*co_70_74\\s+", 2.365398, 0.4163733)
  expect_manual_bayes_mean(res, "^\\s*co_75_79\\s+", 1.641278, 0.386874)
  expect_manual_bayes_mean(res, "^\\s*_cons\\s+", 0.0014965, 0.000378, rel_sd = 0.5)
  expect_manual_bayes_mean(res, "^\\s*alpha\\s+", 0.182512, 0.149803, rel_sd = 0.5)
  expect_manual_output_match(res, "Variable service is included in the model as the exposure\\.")
  expect_manual_output_match(res, "_cons estimates baseline incidence rate\\.")
  expect_manual_output_match(res, "Note: Default priors are used for model parameters\\.")
  expect_equal(manual_num(res, "XTP_N"), 34)
  expect_equal(manual_num(res, "XTP_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "XTP_BURNIN"), 5000)
  expect_equal(manual_num(res, "XTP_NCHAINS"), 1)
  expect_equal(manual_num(res, "XTP_CLEVEL"), 95)
})
