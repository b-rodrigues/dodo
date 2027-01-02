# Stata 19 Structural Equation Modeling Reference Manual — Example 26
# https://www.stata.com/manuals/semexample26.pdf
#
# Fitting a model with data missing at random (cfa_missing.dta): method(ml) vs method(mlmv)

test_that("SEM Example 26: method(ml) vs method(mlmv) on cfa_missing.dta", {
  res <- run_manual_example(
    c(
      'use "cfa_missing.dta", clear',
      "summarize",
      'display "EX26_ML"',
      "sem (test1 test2 test3 test4 <- X), nolog",
      'display "ML_N=" e(N)',
      'display "ML_LL=" %16.8f e(ll)',
      'display "ML_CHI2=" %12.4f e(chi2_ms)',
      'display "EX26_MLMV"',
      "sem (test1 test2 test3 test4 <- X), method(mlmv) nolog",
      'display "MLMV_N=" e(N)',
      'display "MLMV_LL=" %16.8f e(ll)',
      'display "MLMV_CHI2=" %12.4f e(chi2_ms)',
      'display "MLMV_DF=" e(df_ms)',
      'display "MLMV_P=" %12.6f e(p_ms)'
    ),
    data = "cfa_missing"
  )

  expect_identical(res$status, 0L, info = res$output)

  ml <- manual_section(res, "EX26_ML", "EX26_MLMV")
  expect_manual_num_approx(res, "ML_N", 230, tol = 0)
  expect_manual_num_approx(res, "ML_LL", -3464.3099, tol = 0.05)
  expect_manual_num_approx(res, "ML_CHI2", 0.39, tol = 0.02)
  expect_manual_row_approx(ml, "^\\s*X\\s+", c(1.021885, 0.1183745), tol = 1e-2, occurrence = 2L, label = "ml test2")
  expect_manual_row_approx(ml, "^\\s*X\\s+", c(0.5084673, 0.0814191), tol = 1e-2, occurrence = 3L, label = "ml test3")

  mv <- manual_section(res, "EX26_MLMV")
  expect_manual_num_approx(res, "MLMV_N", 500, tol = 0)
  expect_manual_num_approx(res, "MLMV_LL", -6592.9961, tol = 0.1)
  expect_manual_num_approx(res, "MLMV_CHI2", 2.27, tol = 0.05)
  expect_manual_num_approx(res, "MLMV_DF", 2, tol = 0)
  expect_manual_num_approx(res, "MLMV_P", 0.3209, tol = 0.01)
  expect_manual_row_approx(mv, "^\\s*X\\s+", c(1.069952, 0.1079173), tol = 1e-2, occurrence = 2L, label = "mlmv test2")
  expect_manual_row_approx(mv, "^\\s*X\\s+", c(0.9489025, 0.0896098), tol = 1e-2, occurrence = 3L, label = "mlmv test3")
  expect_manual_row_approx(mv, "^\\s*X\\s+", c(1.021626, 0.0958982), tol = 1e-2, occurrence = 4L, label = "mlmv test4")
  expect_manual_row_approx(mv, "var\\(X\\)", c(94.04629, 13.96734), tol = 0.2, label = "mlmv var(X)")
})
