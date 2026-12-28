# Stata 19 Bayesian Analysis Reference Manual — bayesmh
# https://www.stata.com/manuals/bayesbayesmh.pdf
#
# Example 1: Noninformative prior for the mean when variance is known
#   use auto, clear
#   set seed 14
#   bayesmh mpg, likelihood(normal(36)) prior({mpg:_cons}, flat)
# The manual reports posterior mean 21.29812 (SD .703431) for _cons.

test_that("Bayesian manual 041 bayesmh: normal model with fixed variance matches manual", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "set seed 14",
      "bayesmh mpg, likelihood(normal(36)) prior({mpg:_cons}, flat)",
      'display "BM_N=" e(N)',
      'display "BM_MCMCSIZE=" e(mcmcsize)',
      'display "BM_BURNIN=" e(burnin)',
      'display "BM_NCHAINS=" e(nchains)',
      'display "BM_K=" e(k)',
      'display "BM_CLEVEL=" e(clevel)',
      'display "BM_HPD=" e(hpd)'
    ),
    data = "auto"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 74)
  expect_manual_output_match(res, "Likelihood:")
  expect_manual_output_match(res, "mpg ~ normal\\(\\{mpg:_cons\\},36\\)")
  expect_manual_output_match(res, "\\{mpg:_cons\\} ~ 1 \\(flat\\)")
  expect_manual_bayes_mean(res, "^\\s*_cons\\s+", 21.29812, 0.703431)
  expect_equal(manual_num(res, "BM_N"), 74)
  expect_equal(manual_num(res, "BM_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "BM_BURNIN"), 2500)
  expect_equal(manual_num(res, "BM_NCHAINS"), 1)
  expect_equal(manual_num(res, "BM_K"), 1)
  expect_equal(manual_num(res, "BM_CLEVEL"), 95)
  expect_equal(manual_num(res, "BM_HPD"), 0)
})
