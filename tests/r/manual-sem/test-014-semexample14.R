# Stata 19 Structural Equation Modeling Reference Manual — Example 14
# https://www.stata.com/manuals/semexample14.pdf
#
# Predicted values after sem (sem_1fmm.dta): predict xb() and predict latent()

test_that("SEM Example 14: predict xb() and latent()", {
  res <- run_manual_example(
    c(
      'use "sem_1fmm.dta", clear',
      "sem (x1 x2 x3 x4 <- X)",
      "predict x1hat x2hat, xb(x1 x2)",
      "predict Xhat, latent(X)",
      'display "EX14_SUM"',
      "summarize x1 x1hat x2 x2hat Xhat",
      'display "EX14_CORR"',
      "correlate x1 x1hat x2 x2hat Xhat"
    ),
    data = "sem_1fmm"
  )

  expect_identical(res$status, 0L, info = res$output)
  s <- manual_section(res, "EX14_SUM", "EX14_CORR")
  expect_manual_row_approx(s, "^\\s*x1\\s+", c(500, 99.518, 14.35402, 60, 137), tol = 1e-2, label = "x1")
  expect_manual_row_approx(s, "^\\s*x1hat\\s+", c(500, 99.518, 9.363112, 71.45533, 126.7325), tol = 2e-2, label = "x1hat")
  expect_manual_row_approx(s, "^\\s*x2hat\\s+", c(500, 99.954, 9.674426, 70.95827, 128.0733), tol = 2e-2, label = "x2hat")
  expect_manual_row_approx(s, "^\\s*Xhat\\s+", c(500, 0.0, 9.363112, -28.06267, 27.21449), tol = 2e-2, label = "Xhat")

  cr <- manual_section(res, "EX14_CORR")
  expect_manual_row_approx(cr, "^\\s*x1hat\\s+", c(0.6705, 1.0000), tol = 2e-3, label = "corr x1hat")
  expect_manual_row_approx(cr, "^\\s*Xhat\\s+", c(0.6705, 1.0000, 0.7007, 1.0000, 1.0000), tol = 2e-3, label = "corr Xhat")
})
