# Stata 19 Structural Equation Modeling Reference Manual — Example 6
# https://www.stata.com/manuals/semexample6.pdf
#
# Linear regression with sem (auto.dta) and standardized replay

test_that("SEM Example 6: linear regression and standardized output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "generate weight2 = weight^2",
      'display "EX6_UNSTD"',
      "sem (mpg <- weight weight2 foreign)",
      'display "EX6_LL=" %16.8f e(ll)',
      'display "EX6_N=" e(N)',
      'display "EX6_STD"',
      "sem, standardized"
    ),
    data = "auto"
  )

  expect_identical(res$status, 0L, info = res$output)

  u <- manual_section(res, "EX6_UNSTD", "EX6_STD")
  expect_manual_num_approx(res, "EX6_N", 74, tol = 0)
  expect_manual_num_approx(res, "EX6_LL", -1909.8206, tol = 0.05)
  expect_manual_row_approx(u, "^\\s*weight\\s+", c(-0.0165729, 0.0038604, -4.29, 0.000), tol = 1e-3, label = "weight")
  expect_manual_row_approx(u, "^\\s*foreign\\s+", c(-2.2035, 1.03022, -2.14, 0.032), tol = 1e-2, label = "foreign")
  expect_manual_row_approx(u, "^\\s*_cons\\s+", c(56.53884, 6.027559, 9.38, 0.000), tol = 0.05, label = "_cons")
  expect_manual_row_approx(u, "var\\(e\\.mpg\\)", c(10.19332, 1.675772), tol = 0.05, label = "var(e.mpg)")

  st <- manual_section(res, "EX6_STD")
  expect_manual_row_approx(st, "^\\s*weight\\s+", c(-2.226321, 0.4950378, -4.50, 0.000), tol = 2e-2, label = "std weight")
  expect_manual_row_approx(st, "^\\s*weight2\\s+", c(1.32654, 0.498261, 2.66, 0.008), tol = 2e-2, label = "std weight2")
  expect_manual_row_approx(st, "^\\s*foreign\\s+", c(-0.17527, 0.0810378, -2.16, 0.031), tol = 5e-3, label = "std foreign")
  expect_manual_row_approx(st, "var\\(e\\.mpg\\)", c(0.308704, 0.0482719), tol = 5e-3, label = "std var(e.mpg)")
})
