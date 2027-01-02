# Stata 19 Structural Equation Modeling Reference Manual — Example 33g
# https://www.stata.com/manuals/semexample33g.pdf
#
# Logistic regression with factor variable and estat eform (gsem_lbw.dta)

test_that("SEM Example 33g: logistic regression and estat eform", {
  res <- run_manual_example(
    c(
      'use "gsem_lbw.dta", clear',
      'display "EX33_COEF"',
      "gsem (low <- age lwt i.race smoke ptl ht ui), logit",
      'display "EX33_LL=" %16.8f e(ll)',
      'display "EX33_N=" e(N)',
      'display "EX33_EFORM"',
      "estat eform"
    ),
    data = "gsem_lbw"
  )

  expect_identical(res$status, 0L, info = res$output)

  cf <- manual_section(res, "EX33_COEF", "EX33_EFORM")
  expect_manual_num_approx(res, "EX33_N", 189, tol = 0)
  expect_manual_num_approx(res, "EX33_LL", -100.724, tol = 1e-2)
  expect_manual_row_approx(cf, "^\\s*age\\s+", c(-0.0271003, 0.0364504, -0.74, 0.457), tol = 1e-3, label = "age")
  expect_manual_row_approx(cf, "^\\s*lwt\\s+", c(-0.0151508, 0.0069259, -2.19, 0.029), tol = 1e-3, label = "lwt")
  expect_manual_row_approx(cf, "Black|2\\.race", c(1.262647, 0.5264101, 2.40, 0.016), tol = 2e-3, label = "race Black")
  expect_manual_row_approx(cf, "^\\s*ht\\s+", c(1.832518, 0.6916292, 2.65, 0.008), tol = 2e-3, label = "ht")

  ef <- manual_section(res, "EX33_EFORM")
  expect_manual_row_approx(ef, "^\\s*age\\s+", c(0.9732636, 0.0354759), tol = 1e-3, label = "OR age")
  expect_manual_row_approx(ef, "Black|2\\.race", c(3.534767, 1.860737), tol = 5e-3, label = "OR race Black")
  expect_manual_row_approx(ef, "^\\s*ht\\s+", c(6.249602, 4.322408), tol = 1e-2, label = "OR ht")
})
