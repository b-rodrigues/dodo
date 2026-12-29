# Stata 19 Bayesian Analysis Reference Manual — bayesstats ess
# https://www.stata.com/manuals/bayesbayesstatsess.pdf
#
# Example 1: Effective sample sizes for all parameters
#   use auto, clear
#   set seed 14
#   bayesmh mpg, likelihood(normal({var}))
#       prior({mpg:_cons}, flat) prior({var}, jeffreys)
#   bayesstats ess
# Example 2: Effective sample sizes for functions of model parameters
#   bayesstats ess (sd:sqrt({var})) {var}
# The manual reports ESS/correlation time/efficiency 971.82/10.29/0.0972
# for {mpg:_cons} and 1070.99/9.34/0.1071 for {var}, and 1093.85/9.14/0.1094
# for sd in example 2.

test_that("Bayesian manual 056 bayesstatsess: ESS table and stored matrices match manual", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "set seed 14",
      "bayesmh mpg, likelihood(normal({var})) ///",
      "  prior({mpg:_cons}, flat) prior({var}, jeffreys)",
      "bayesstats ess",
      'display "ESS_MCMCSIZE=" r(mcmcsize)',
      'display "ESS_NCHAINS=" r(nchains)',
      'display "ESS_NAMES=" r(names)',
      'display "ESS_ROWS=" rowsof(r(ess))',
      'display "ESS_COLS=" colsof(r(ess))',
      'display "ESS_CONS=" r(ess)[1,1]',
      'display "ESS_CONS_CT=" r(ess)[1,2]',
      'display "ESS_CONS_EFF=" r(ess)[1,3]',
      'display "ESS_VAR=" r(ess)[2,1]',
      'display "ESS_VAR_CT=" r(ess)[2,2]',
      'display "ESS_VAR_EFF=" r(ess)[2,3]',
      "bayesstats ess {var} {mpg:_cons}",
      'display "ESS_EXP_NAMES=" r(names)',
      'display "ESS_EXP_ROWS=" rowsof(r(ess))',
      'display "ESS_EXP_VAR=" r(ess)[1,1]',
      'display "ESS_EXP_CONS=" r(ess)[2,1]',
      "bayesstats ess (sd:sqrt({var})) {var}",
      'display "ESS_SD_ROWS=" rowsof(r(ess))',
      'display "ESS_SD_NAMES=" r(names)',
      'display "ESS_SD=" r(ess)[1,1]',
      'display "ESS_SD_CT=" r(ess)[1,2]',
      'display "ESS_SD_EFF=" r(ess)[1,3]',
      'display "ESS_SD_VAR=" r(ess)[2,1]'
    ),
    data = "auto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_bayes_fit_header(res, n_obs = 74)
  expect_manual_output_match(res, "Efficiency summaries")
  expect_manual_output_match(res, "MCMC sample size =\\s+10,000")
  expect_manual_output_match(res, "ESS\\s+Corr\\. time\\s+Efficiency")
  expect_manual_output_match(res, "^\\s*_cons\\s*(?:[|│]\\s*)?[0-9]")
  expect_manual_output_match(res, "^\\s*var\\s*(?:[|│]\\s*)?[0-9]")
  expect_manual_output_match(res, "sd\\s*:\\s*sqrt\\(\\{var\\}\\)")
  expect_equal(manual_num(res, "ESS_MCMCSIZE"), 10000)
  expect_equal(manual_num(res, "ESS_NCHAINS"), 1)
  expect_true(grepl("mpg:_cons", manual_tag(res, "ESS_NAMES")))
  expect_true(grepl("var", manual_tag(res, "ESS_NAMES")))
  expect_equal(manual_num(res, "ESS_ROWS"), 2)
  expect_equal(manual_num(res, "ESS_COLS"), 3)
  expect_manual_num_approx(res, "ESS_CONS", 971.82, tol = 0.25 * abs(971.82))
  expect_manual_num_approx(res, "ESS_CONS_CT", 10.29, tol = 0.25 * abs(10.29))
  expect_manual_num_approx(res, "ESS_CONS_EFF", 0.0972, tol = 0.25 * abs(0.0972))
  expect_manual_num_approx(res, "ESS_VAR", 1070.99, tol = 0.25 * abs(1070.99))
  expect_manual_num_approx(res, "ESS_VAR_CT", 9.34, tol = 0.25 * abs(9.34))
  expect_manual_num_approx(res, "ESS_VAR_EFF", 0.1071, tol = 0.25 * abs(0.1071))
  expect_equal(manual_num(res, "ESS_EXP_ROWS"), 2)
  expect_true(grepl("^\\{?var\\}?\\s+\\{?mpg:_cons\\}?$", manual_tag(res, "ESS_EXP_NAMES")))
  expect_manual_num_approx(res, "ESS_EXP_VAR", 1070.99, tol = 0.25 * abs(1070.99))
  expect_manual_num_approx(res, "ESS_EXP_CONS", 971.82, tol = 0.25 * abs(971.82))
  expect_equal(manual_num(res, "ESS_SD_ROWS"), 2)
  expect_true(grepl("sd", manual_tag(res, "ESS_SD_NAMES")))
  expect_manual_num_approx(res, "ESS_SD", 1093.85, tol = 0.25 * abs(1093.85))
  expect_manual_num_approx(res, "ESS_SD_CT", 9.14, tol = 0.25 * abs(9.14))
  expect_manual_num_approx(res, "ESS_SD_EFF", 0.1094, tol = 0.25 * abs(0.1094))
  expect_manual_num_approx(res, "ESS_SD_VAR", 1070.99, tol = 0.25 * abs(1070.99))
  # Exact algebraic identities from [BAYES] bayesstats ess Methods and formulas
  # (tolerance accounts for Stata's default %9.0g display rounding).
  n_mcmc <- manual_num(res, "ESS_MCMCSIZE")
  expect_equal(manual_num(res, "ESS_CONS") * manual_num(res, "ESS_CONS_CT"), n_mcmc, tolerance = 1e-5)
  expect_equal(manual_num(res, "ESS_CONS_EFF"), manual_num(res, "ESS_CONS") / n_mcmc, tolerance = 1e-5)
  expect_equal(manual_num(res, "ESS_VAR") * manual_num(res, "ESS_VAR_CT"), n_mcmc, tolerance = 1e-5)
  expect_equal(manual_num(res, "ESS_VAR_EFF"), manual_num(res, "ESS_VAR") / n_mcmc, tolerance = 1e-5)
  expect_equal(manual_num(res, "ESS_SD") * manual_num(res, "ESS_SD_CT"), n_mcmc, tolerance = 1e-5)
  expect_equal(manual_num(res, "ESS_SD_EFF"), manual_num(res, "ESS_SD") / n_mcmc, tolerance = 1e-5)
  expect_equal(manual_num(res, "ESS_EXP_VAR"), manual_num(res, "ESS_VAR"), tolerance = 1e-6)
  expect_equal(manual_num(res, "ESS_EXP_CONS"), manual_num(res, "ESS_CONS"), tolerance = 1e-6)
  expect_equal(manual_num(res, "ESS_SD_VAR"), manual_num(res, "ESS_VAR"), tolerance = 1e-6)
})
