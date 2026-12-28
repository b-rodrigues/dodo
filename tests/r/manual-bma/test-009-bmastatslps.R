# Stata 19 Bayesian Model Averaging Reference Manual — bmastats lps
# https://www.stata.com/manuals/bmabmastatslps.pdf
#
# Example 1: Prediction of systolic blood pressure
#   use chd, clear
#   splitsample, generate(sample) nsplit(5) rseed(100)
#   generate double lsbp = log(sbp)
#   bmaregress lsbp tobacco-age if sample != 5
#   bmastats lps if sample == 5

test_that("BMA manual 009 bmastats lps: out-of-sample log predictive-score matches manual", {
  res <- run_manual_example(
    c(
      'use "chd.dta", clear',
      "splitsample, generate(sample) nsplit(5) rseed(100)",
      "generate double lsbp = log(sbp)",
      "bmaregress lsbp tobacco-age if sample != 5",
      "bmastats lps if sample == 5",
      'display "L_N=" %16.12g r(N)',
      'display "L_SIGMA2=" %16.12g r(sigma2)',
      'display "L_ENTROPY=" %16.12g r(entropy)',
      'display "L_PMPTYPE=" r(pmptype)',
      'display "L_MEAN=" %16.12g el(r(summary),1,1)',
      'display "L_MIN=" %16.12g el(r(summary),1,2)',
      'display "L_MAX=" %16.12g el(r(summary),1,3)'
    ),
    data = "chd"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Bayesian model averaging\\s+No\\. of obs\\s+=\\s+370")
  expect_manual_output_match(res, "No\\. of predictors\\s+=\\s+8")
  expect_manual_output_match(res, "No\\. of models\\s+=\\s+256")
  expect_manual_output_match(res, "g: Benchmark, g = 370")
  expect_manual_output_match(res, "Mean sigma2\\s+=\\s+0?\\.015")

  expect_manual_output_match(res, "Log predictive-score \\(LPS\\)")
  expect_manual_output_match(res, "Number of observations =\\s+92")
  expect_manual_output_match(res, "Posterior mean sigma2 =\\s+\\.015329")
  expect_manual_output_match(res, "Entropy\\s+=\\s+-\\.670055")
  expect_manual_output_match(res, "LPS\\s+-\\.5183101\\s+-1\\.169732\\s+4\\.861686")
  expect_manual_output_match(res, "Note: Using analytical PMPs\\.")

  expect_equal(manual_num(res, "L_N"), 92)
  expect_manual_num_approx(res, "L_SIGMA2", 0.015329, tol = 1e-5)
  expect_manual_num_approx(res, "L_ENTROPY", -0.670055, tol = 1e-4)
  expect_equal(manual_tag(res, "L_PMPTYPE"), "analytical")
  expect_manual_num_approx(res, "L_MEAN", -0.5183101, tol = 1e-5)
  expect_manual_num_approx(res, "L_MIN", -1.169732, tol = 1e-5)
  expect_manual_num_approx(res, "L_MAX", 4.861686, tol = 1e-5)
})
