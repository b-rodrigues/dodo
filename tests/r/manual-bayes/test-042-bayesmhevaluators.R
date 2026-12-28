# Stata 19 Bayesian Analysis Reference Manual — bayesmh evaluators
# https://www.stata.com/manuals/bayesbayesmhevaluators.pdf
#
# Simple linear regression model example:
#   use auto, clear
#   quietly replace weight = weight/100
#   set seed 14
#   bayesmh mpg weight, evaluator(normaljeffreys, parameters({var}))
# The manual reports posterior means -.6052218 for weight, 39.56782 for
# _cons, and 12.19046 for var.

test_that("Bayesian manual 042 bayesmhevaluators: user log-posterior evaluator fits normal regression", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "quietly replace weight = weight/100",
      "program define normaljeffreys",
      "  version 19",
      "  args lnfj lnprior xb var",
      "  tempname sd",
      "  scalar `sd' = sqrt(`var')",
      "  quietly replace `lnfj' = lnnormalden($MH_y, `xb', `sd') if $MH_touse",
      "  scalar `lnprior' = -2*ln(`sd')",
      "end",
      "set seed 14",
      "bayesmh mpg weight, evaluator(normaljeffreys, parameters({var}))",
      'display "BE_N=" e(N)',
      'display "BE_K=" e(k)',
      'display "BE_MCMCSIZE=" e(mcmcsize)',
      'display "BE_BURNIN=" e(burnin)'
    ),
    data = "auto"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 74, summary_heading = "Posterior:")
  expect_manual_output_match(res, "Posterior:")
  expect_manual_output_match(res, "mpg ~ normaljeffreys\\(xb_mpg,\\{var\\}\\)")
  expect_manual_output_match(res, "Bayesian regression")
  expect_manual_bayes_mean(res, "^\\s*weight\\s+", -0.6052218, 0.053604)
  expect_manual_bayes_mean(res, "^\\s*_cons\\s+", 39.56782, 1.658124)
  expect_manual_bayes_mean(res, "^\\s*var\\s+", 12.19046, 2.008871)
  expect_equal(manual_num(res, "BE_N"), 74)
  expect_equal(manual_num(res, "BE_K"), 3)
  expect_equal(manual_num(res, "BE_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "BE_BURNIN"), 2500)
})
