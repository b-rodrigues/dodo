# Stata 19 Bayesian Analysis Reference Manual — bayesstats summary
# https://www.stata.com/manuals/bayesbayesstatssummary.pdf
#
# Example 1: Summaries for all parameters
#   use auto, clear
#   set seed 14
#   bayesmh mpg, likelihood(normal({var}))
#       prior({mpg:_cons}, flat) prior({var}, jeffreys)
#   bayesstats summary
#   bayesstats summary {mpg:_cons} {var}
# Example 2: Credible intervals
#   bayesstats summary, clevel(90)
#   bayesstats summary, hpd
#   bayesstats summary (sd:sqrt({var}))
# The manual reports posterior mean 21.29222 (SD .6828864, MCSE .021906,
# median 21.27898, 95% CrI 19.99152 to 22.61904) for _cons and 34.76572
# (SD 5.91534, MCSE .180754, median 34.18391, 95% CrI 24.9129 to 47.61286)
# for var. The 90% intervals are 20.18807 to 22.44172 and 26.28517 to
# 44.81732; the 95% HPD intervals are 19.94985 to 22.54917 and 24.34876 to
# 46.12339.

test_that("Bayesian manual 060 bayesstatssummary: posterior summary table and stored results match manual", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "set seed 14",
      "bayesmh mpg, likelihood(normal({var})) ///",
      "  prior({mpg:_cons}, flat) prior({var}, jeffreys)",
      "bayesstats summary",
      'display "SU_MCMCSIZE=" r(mcmcsize)',
      'display "SU_CLEVEL=" r(clevel)',
      'display "SU_HPD=" r(hpd)',
      'display "SU_ROWS=" rowsof(r(summary))',
      'display "SU_COLS=" colsof(r(summary))',
      'display "SU_CONS_MEAN=" r(summary)[1,1]',
      'display "SU_CONS_SD=" r(summary)[1,2]',
      'display "SU_CONS_MCSE=" r(summary)[1,3]',
      'display "SU_CONS_MED=" r(summary)[1,4]',
      'display "SU_CONS_LO=" r(summary)[1,5]',
      'display "SU_CONS_HI=" r(summary)[1,6]',
      'display "SU_VAR_MEAN=" r(summary)[2,1]',
      'display "SU_VAR_SD=" r(summary)[2,2]',
      'display "SU_VAR_MCSE=" r(summary)[2,3]',
      'display "SU_VAR_MED=" r(summary)[2,4]',
      'display "SU_VAR_LO=" r(summary)[2,5]',
      'display "SU_VAR_HI=" r(summary)[2,6]',
      "bayesstats summary {var} {mpg:_cons}",
      'display "SU_EXP_NAMES=" r(names)',
      'display "SU_EXP_ROWS=" rowsof(r(summary))',
      'display "SU_EXP_VAR_MEAN=" r(summary)[1,1]',
      'display "SU_EXP_CONS_MEAN=" r(summary)[2,1]',
      "bayesstats summary (sd:sqrt({var}))",
      'display "SU_SD_ROWS=" rowsof(r(summary))',
      'display "SU_SD_NAMES=" r(names)',
      'display "SU_SD_MEAN=" r(summary)[1,1]',
      'display "SU_SD_SD=" r(summary)[1,2]',
      "bayesstats summary, clevel(90)",
      'display "SU_CLEVEL2=" r(clevel)',
      'display "SU2_CONS_LO=" r(summary)[1,5]',
      'display "SU2_CONS_HI=" r(summary)[1,6]',
      'display "SU2_VAR_LO=" r(summary)[2,5]',
      'display "SU2_VAR_HI=" r(summary)[2,6]',
      "bayesstats summary, hpd",
      'display "SU_HPD2=" r(hpd)',
      'display "SU3_CONS_LO=" r(summary)[1,5]',
      'display "SU3_CONS_HI=" r(summary)[1,6]',
      'display "SU3_VAR_LO=" r(summary)[2,5]',
      'display "SU3_VAR_HI=" r(summary)[2,6]'
    ),
    data = "auto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 74)
  expect_manual_output_match(res, "Posterior summary statistics")
  expect_manual_output_match(res, "MCMC sample size =\\s+10,000")
  expect_manual_output_match(res, "Mean\\s+Std\\. dev\\.\\s+MCSE\\s+Median\\s+\\[95% cred\\. interval\\]")
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(21.29222, 0.6828864, 0.021906, 21.27898, 19.99152, 22.61904),
    tol = c(0.05, 0.05, 0.01, 0.05, 0.1, 0.1),
    occurrence = 2L,
    label = "summary _cons"
  )
  expect_manual_row_approx(
    res, "^\\s*var\\s+",
    c(34.76572, 5.91534, 0.180754, 34.18391, 24.9129, 47.61286),
    tol = c(0.1, 0.1, 0.02, 0.1, 0.2, 0.2),
    occurrence = 2L,
    label = "summary var"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(21.29222, 0.6828864, 0.021906, 21.27898, 20.18807, 22.44172),
    tol = c(0.05, 0.05, 0.01, 0.05, 0.1, 0.1),
    occurrence = 4L,
    label = "summary clevel(90) _cons"
  )
  expect_manual_row_approx(
    res, "^\\s*var\\s+",
    c(34.76572, 5.91534, 0.180754, 34.18391, 26.28517, 44.81732),
    tol = c(0.1, 0.1, 0.02, 0.1, 0.2, 0.2),
    occurrence = 4L,
    label = "summary clevel(90) var"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(21.29222, 0.6828864, 0.021906, 21.27898, 19.94985, 22.54917),
    tol = c(0.05, 0.05, 0.01, 0.05, 0.1, 0.1),
    occurrence = 5L,
    label = "summary hpd _cons"
  )
  expect_manual_row_approx(
    res, "^\\s*var\\s+",
    c(34.76572, 5.91534, 0.180754, 34.18391, 24.34876, 46.12339),
    tol = c(0.1, 0.1, 0.02, 0.1, 0.2, 0.2),
    occurrence = 5L,
    label = "summary hpd var"
  )
  expect_manual_output_match(res, "sd\\s*:\\s*sqrt\\(\\{var\\}\\)")
  expect_manual_output_match(res, "\\[90% cred\\. interval\\]")
  expect_manual_output_match(res, "HPD")
  expect_equal(manual_num(res, "SU_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "SU_CLEVEL"), 95)
  expect_equal(manual_num(res, "SU_HPD"), 0)
  expect_equal(manual_num(res, "SU_ROWS"), 2)
  expect_equal(manual_num(res, "SU_COLS"), 6)
  expect_manual_num_approx(res, "SU_CONS_MEAN", 21.29222, tol = 0.05)
  expect_manual_num_approx(res, "SU_CONS_SD", 0.6828864, tol = 0.05)
  expect_manual_num_approx(res, "SU_CONS_MCSE", 0.021906, tol = 0.01)
  expect_manual_num_approx(res, "SU_CONS_MED", 21.27898, tol = 0.05)
  expect_manual_num_approx(res, "SU_CONS_LO", 19.99152, tol = 0.1)
  expect_manual_num_approx(res, "SU_CONS_HI", 22.61904, tol = 0.1)
  expect_manual_num_approx(res, "SU_VAR_MEAN", 34.76572, tol = 0.1)
  expect_manual_num_approx(res, "SU_VAR_SD", 5.91534, tol = 0.1)
  expect_manual_num_approx(res, "SU_VAR_MCSE", 0.180754, tol = 0.02)
  expect_manual_num_approx(res, "SU_VAR_MED", 34.18391, tol = 0.1)
  expect_manual_num_approx(res, "SU_VAR_LO", 24.9129, tol = 0.2)
  expect_manual_num_approx(res, "SU_VAR_HI", 47.61286, tol = 0.2)
  expect_equal(manual_num(res, "SU_EXP_ROWS"), 2)
  expect_true(grepl("^\\{?var\\}?\\s+\\{?mpg:_cons\\}?$", manual_tag(res, "SU_EXP_NAMES")))
  expect_manual_num_approx(res, "SU_EXP_VAR_MEAN", 34.76572, tol = 0.1)
  expect_manual_num_approx(res, "SU_EXP_CONS_MEAN", 21.29222, tol = 0.05)
  expect_equal(manual_num(res, "SU_SD_ROWS"), 1)
  expect_true(grepl("sd", manual_tag(res, "SU_SD_NAMES")))
  expect_manual_num_approx(res, "SU_SD_MEAN", 5.875, tol = 0.15)
  expect_manual_num_approx(res, "SU_SD_SD", 0.4951654, tol = 0.1)
  expect_equal(manual_num(res, "SU_CLEVEL2"), 90)
  expect_manual_num_approx(res, "SU2_CONS_LO", 20.18807, tol = 0.1)
  expect_manual_num_approx(res, "SU2_CONS_HI", 22.44172, tol = 0.1)
  expect_manual_num_approx(res, "SU2_VAR_LO", 26.28517, tol = 0.2)
  expect_manual_num_approx(res, "SU2_VAR_HI", 44.81732, tol = 0.2)
  expect_equal(manual_num(res, "SU_HPD2"), 1)
  expect_manual_num_approx(res, "SU3_CONS_LO", 19.94985, tol = 0.1)
  expect_manual_num_approx(res, "SU3_CONS_HI", 22.54917, tol = 0.1)
  expect_manual_num_approx(res, "SU3_VAR_LO", 24.34876, tol = 0.2)
  expect_manual_num_approx(res, "SU3_VAR_HI", 46.12339, tol = 0.2)
})
