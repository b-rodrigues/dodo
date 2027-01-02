# Stata 19 Structural Equation Modeling Reference Manual — Example 47g
# https://www.stata.com/manuals/semexample47g.pdf
#
# Exponential survival model and estat eform (gsem_kva.dta)

test_that("SEM Example 47g: exponential survival model via gsem", {
  res <- run_manual_example(
    c(
      'use "gsem_kva.dta", clear',
      'display "EX47_FIT"',
      "gsem (failtime <- load i.bearings), exponential",
      'display "EX47_LL=" %16.8f e(ll)',
      'display "EX47_N=" e(N)',
      'display "EX47_EF"',
      "estat eform"
    ),
    data = "gsem_kva"
  )

  expect_identical(res$status, 0L, info = res$output)
  f <- manual_section(res, "EX47_FIT", "EX47_EF")
  expect_manual_num_approx(res, "EX47_N", 12, tol = 0)
  expect_manual_num_approx(res, "EX47_LL", -62.227568, tol = 0.02)
  expect_manual_row_approx(f, "^\\s*load\\s+", c(0.0611166, 0.0354318), tol = 2e-3, label = "load")
  expect_manual_row_approx(f, "1\\.bearings", c(-0.2194825, 0.5773503), tol = 5e-3, label = "bearings")
  expect_manual_row_approx(f, "^\\s*_cons\\s+", c(-5.756595, 1.056403), tol = 1e-2, label = "_cons")

  ef <- manual_section(res, "EX47_EF")
  expect_manual_row_approx(ef, "^\\s*load\\s+", c(1.063023, 0.0376648), tol = 2e-3, label = "HR load")
  expect_manual_row_approx(ef, "1\\.bearings", c(0.8029342, 0.4635743), tol = 5e-3, label = "HR bearings")
})
