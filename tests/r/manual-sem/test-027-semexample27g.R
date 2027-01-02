# Stata 19 Structural Equation Modeling Reference Manual — Example 27g
# https://www.stata.com/manuals/semexample27g.pdf
#
# Single-factor measurement model with generalized responses (gsem_1fmm.dta)

test_that("SEM Example 27g: binary probit and mixed probit+gaussian measurement model", {
  res <- run_manual_example(
    c(
      'use "gsem_1fmm.dta", clear',
      "summarize",
      'display "EX27_P"',
      "gsem (x1 x2 x3 x4 <- X), probit",
      'display "P_LL=" %16.8f e(ll)',
      'display "P_N=" e(N)',
      'display "EX27_M"',
      "gsem (x1 x2 x3 <- X, probit) (s4 <- X)",
      'display "M_LL=" %16.8f e(ll)',
      'display "M_N=" e(N)'
    ),
    data = "gsem_1fmm"
  )

  expect_identical(res$status, 0L, info = res$output)

  p <- manual_section(res, "EX27_P", "EX27_M")
  expect_manual_num_approx(res, "P_N", 123, tol = 0)
  expect_manual_num_approx(res, "P_LL", -261.30263, tol = 0.05)
  expect_manual_row_approx(p, "^\\s*X\\s+", c(1.33293, 0.4686743, 2.84), tol = 0.02, occurrence = 2L, label = "x2 X")
  expect_manual_row_approx(p, "^\\s*X\\s+", c(0.6040478, 0.1908343, 3.17), tol = 0.02, occurrence = 3L, label = "x3 X")
  expect_manual_row_approx(p, "var\\(X\\)", c(2.173451, 1.044885), tol = 0.05, label = "var(X)")

  m <- manual_section(res, "EX27_M")
  expect_manual_num_approx(res, "M_N", 123, tol = 0)
  expect_manual_num_approx(res, "M_LL", -869.6892, tol = 0.05)
  expect_manual_row_approx(m, "^\\s*X\\s+", c(1.298311, 0.3280144, 3.96), tol = 0.02, occurrence = 2L, label = "mixed x2 X")
  expect_manual_row_approx(m, "^\\s*X\\s+", c(55.24829, 12.19904, 4.53), tol = 0.5, occurrence = 4L, label = "mixed s4 X")
  expect_manual_row_approx(m, "var\\(X\\)", c(1.854506, 0.7804393), tol = 0.05, label = "mixed var(X)")
  expect_manual_row_approx(m, "var\\(e\\.s4\\)", c(297.8565, 408.64), tol = 5.0, label = "mixed var(e.s4)")
})
