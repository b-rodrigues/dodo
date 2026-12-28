# Stata 19 Bayesian Analysis Reference Manual — bayestest interval
# https://www.stata.com/manuals/bayesbayestestinterval.pdf
#
# Example 1: Interval hypothesis and credible intervals
#   use auto, clear
#   set seed 14
#   bayesmh mpg, likelihood(normal({var}))
#       prior({mpg:_cons}, flat) prior({var}, jeffreys)
#   bayestest interval {mpg:_cons}, lower(19.992) upper(22.619)
# The manual reports posterior probability .9496 (SD .21878) for prob1.
# Examples 2-3 test separately and jointly two hypotheses and named labels.

test_that("Bayesian manual 062 bayestestinterval: interval probabilities and stored matrix match manual", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "set seed 14",
      "bayesmh mpg, likelihood(normal({var})) ///",
      "  prior({mpg:_cons}, flat) prior({var}, jeffreys)",
      "bayestest interval {mpg:_cons}, lower(19.992) upper(22.619)",
      'display "IT_MCMCSIZE=" r(mcmcsize)',
      'display "IT_SKIP=" r(skip)',
      'display "IT_NCHAINS=" r(nchains)',
      'display "IT_NAMES=" r(names)',
      'display "IT_ROWS=" rowsof(r(summary))',
      'display "IT_COLS=" colsof(r(summary))',
      'display "IT_MEAN=" r(summary)[1,1]',
      'display "IT_SD=" r(summary)[1,2]',
      'display "IT_MCSE=" r(summary)[1,3]',
      "bayestest interval (mean:{mpg:_cons}), lower(19.992) upper(22.619)",
      'display "IT2_NAMES=" r(names)',
      "bayestest interval (({mpg:_cons}, lower(19.992) upper(22.619)) ///",
      "  ({var}, lower(24.913) upper(47.613)), joint)",
      'display "IT3_NAMES=" r(names)',
      'display "IT3_MEAN=" r(summary)[1,1]',
      'display "IT3_SD=" r(summary)[1,2]',
      "bayestest interval ({mpg:_cons}, lower(19.992) upper(22.619)) ///",
      "  ({var}, lower(24.913) upper(47.613))",
      'display "IT_MULTI_NAMES=" r(names)',
      'display "IT_MULTI_ROWS=" rowsof(r(summary))',
      'display "IT_MULTI_MEAN2=" r(summary)[2,1]',
      "bayestest interval {mpg:_cons}, lower(19.992) upper(22.619) skip(5)",
      'display "IT_SKIP5=" r(skip)',
      'display "IT_SKIP5_MCMCSIZE=" r(mcmcsize)'
    ),
    data = "auto"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 74)
  expect_manual_output_match(res, "Interval tests")
  expect_manual_output_match(res, "MCMC sample size =\\s+10,000")
  expect_manual_output_match(res, "prob1 : 19\\.992 < \\{mpg:_cons\\} < 22\\.619")
  expect_manual_output_match(res, "^\\s*prob1\\s*(?:[|│]\\s*)?[-.0-9]+")
  expect_manual_output_match(res, "mean : 19\\.992 < \\{mpg:_cons\\} < 22\\.619")
  expect_manual_output_match(res, "24\\.913 < \\{var\\} < 47\\.613")
  expect_manual_output_match(res, "skipping every 5 sample observations")
  expect_equal(manual_num(res, "IT_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "IT_SKIP"), 0)
  expect_equal(manual_num(res, "IT_SKIP5"), 5)
  expect_equal(manual_num(res, "IT_SKIP5_MCMCSIZE"), 1667)
  expect_equal(manual_num(res, "IT_NCHAINS"), 1)
  expect_equal(manual_tag(res, "IT_NAMES"), "prob1")
  expect_equal(manual_num(res, "IT_ROWS"), 1)
  expect_equal(manual_num(res, "IT_COLS"), 3)
  expect_manual_num_approx(res, "IT_MEAN", 0.9496, tol = 0.03)
  expect_manual_num_approx(res, "IT_SD", 0.21878, tol = 0.03)
  expect_true(is.finite(manual_num(res, "IT_MCSE")) && manual_num(res, "IT_MCSE") > 0)
  expect_equal(manual_tag(res, "IT2_NAMES"), "mean")
  expect_equal(manual_tag(res, "IT3_NAMES"), "prob1")
  expect_manual_num_approx(res, "IT3_MEAN", 0.9034, tol = 0.05)
  expect_manual_num_approx(res, "IT3_SD", 0.29543, tol = 0.05)
  expect_equal(manual_num(res, "IT_MULTI_ROWS"), 2)
  expect_true(grepl("prob1", manual_tag(res, "IT_MULTI_NAMES")))
  expect_true(grepl("prob2", manual_tag(res, "IT_MULTI_NAMES")))
  expect_manual_num_approx(res, "IT_MULTI_MEAN2", 0.9502, tol = 0.03)
})
