# Stata 19 Structural Equation Modeling Reference Manual — Example 16
# https://www.stata.com/manuals/semexample16.pdf
#
# Correlations via sem, standardized and estat stdize: test (census13.dta)

test_that("SEM Example 16: correlations and estat stdize: test", {
  res <- run_manual_example(
    c(
      'use "census13.dta", clear',
      "correlate mrgrate dvcrate medage",
      "correlate mrgrate dvcrate medage, covariance",
      'display "EX16_STD"',
      "sem ( <- mrgrate dvcrate medage), standardized",
      'display "EX16_LL=" %16.8f e(ll)',
      'display "EX16_LEG"',
      "sem, coeflegend",
      'display "EX16_TEST"',
      "estat stdize: test _b[/cov(medage,mrgrate)] = _b[/cov(medage,dvcrate)]",
      'display "T_CHI2=" %12.4f r(chi2)',
      'display "T_DF=" r(df)',
      'display "T_P=" %12.6f r(p)'
    ),
    data = "census13"
  )

  expect_identical(res$status, 0L, info = res$output)
  st <- manual_section(res, "EX16_STD", "EX16_LEG")
  expect_manual_num_approx(res, "EX16_LL", 258.58985, tol = 0.02)
  expect_manual_row_approx(st, "cov\\(mrgrate,dvcrate\\)", c(0.7699637, 0.0575805, 13.37), tol = 2e-3, label = "corr mrgrate,dvcrate")
  expect_manual_row_approx(st, "cov\\(mrgrate,medage\\)", c(-0.0176541, 0.1413773, -0.12), tol = 2e-3, label = "corr mrgrate,medage")
  expect_manual_row_approx(st, "cov\\(dvcrate,medage\\)", c(-0.222932, 0.1343929, -1.66), tol = 2e-3, label = "corr dvcrate,medage")

  expect_manual_num_approx(res, "T_CHI2", 4.78, tol = 0.05)
  expect_manual_num_approx(res, "T_DF", 1, tol = 0)
  expect_manual_num_approx(res, "T_P", 0.0288, tol = 5e-3)
})
