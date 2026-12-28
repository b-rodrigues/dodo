# Stata 19 Bayesian Analysis Reference Manual — bayesstats grubin
# https://www.stata.com/manuals/bayesbayesstatsgrubin.pdf
#
# Example 1: Convergence diagnostics for all model parameters after three chains
#   use womenwage, clear
#   bayes, nchains(3) rseed(15): regress wage age
#   bayesstats grubin
# Example 2: Convergence diagnostics for functions of parameters
#   bayesstats grubin (lnsigma2: ln({sigma2}))
# The manual reports Rc 1.000062 (age), 1.000323 (_cons), 1.000253 (sigma2),
# max Rc 1.000323, and 1.000268 for lnsigma2.

test_that("Bayesian manual 057 bayesstatsgrubin: Gelman-Rubin diagnostics and stored results match manual", {
  res <- run_manual_example(
    c(
      'use "womenwage.dta", clear',
      "bayes, nchains(3) rseed(15): regress wage age",
      "bayesstats grubin",
      'display "GR_NCHAINS=" r(nchains)',
      'display "GR_MCMCSIZE=" r(mcmcsize)',
      'display "GR_RCMAX=" r(Rc_max)',
      'display "GR_ROWS=" rowsof(r(Rc))',
      'display "GR_COLS=" colsof(r(Rc))',
      'display "GR_AGE=" r(Rc)[1,1]',
      'display "GR_CONS=" r(Rc)[2,1]',
      'display "GR_SIGMA2=" r(Rc)[3,1]',
      "bayesstats grubin (lnsigma2: ln({sigma2}))",
      'display "GR_FN_ROWS=" rowsof(r(Rc))',
      'display "GR_FN=" r(Rc)[1,1]',
      'display "GR_FN_MAX=" r(Rc_max)'
    ),
    data = "womenwage"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Bayesian linear regression")
  expect_manual_output_match(res, "Number of chains\\s*=\\s*3")
  expect_manual_output_match(res, "Per MCMC chain:")
  expect_manual_output_match(res, "Iterations\\s*=\\s*12,500")
  expect_manual_output_match(res, "Sample size\\s*=\\s*10,000")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*488")
  expect_manual_output_match(res, "Gelman(?:--|–|-\\s*)Rubin convergence diagnostic")
  expect_manual_output_match(res, "Number of chains\\s*=\\s*3")
  expect_manual_output_match(res, "MCMC size, per chain\\s*=\\s*10,000")
  expect_manual_output_match(res, "Max Gelman(?:--|–|-\\s*)Rubin Rc\\s*=")
  expect_manual_output_match(res, "Convergence rule: Rc < 1\\.1")
  expect_manual_output_match(res, "^\\s*age\\s*(?:[|│]\\s*)?[0-9]")
  expect_manual_output_match(res, "^\\s*_cons\\s*(?:[|│]\\s*)?[0-9]")
  expect_manual_output_match(res, "^\\s*sigma2\\s*(?:[|│]\\s*)?[0-9]")
  expect_manual_output_match(res, "lnsigma2 : ln\\(\\{sigma2\\}\\)")
  expect_equal(manual_num(res, "GR_NCHAINS"), 3)
  expect_equal(manual_num(res, "GR_MCMCSIZE"), 10000)
  expect_manual_num_approx(res, "GR_RCMAX", 1.000323, tol = 0.002)
  expect_true(manual_num(res, "GR_RCMAX") >= 1 && manual_num(res, "GR_RCMAX") < 1.1)
  expect_equal(manual_num(res, "GR_ROWS"), 3)
  expect_equal(manual_num(res, "GR_COLS"), 1)
  expect_manual_num_approx(res, "GR_AGE", 1.000062, tol = 0.002)
  expect_manual_num_approx(res, "GR_CONS", 1.000323, tol = 0.002)
  expect_manual_num_approx(res, "GR_SIGMA2", 1.000253, tol = 0.002)
  expect_equal(manual_num(res, "GR_FN_ROWS"), 1)
  expect_manual_num_approx(res, "GR_FN", 1.000268, tol = 0.002)
  expect_manual_num_approx(res, "GR_FN_MAX", 1.000268, tol = 0.002)
})
