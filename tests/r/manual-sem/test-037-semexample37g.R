# Stata 19 Structural Equation Modeling Reference Manual — Example 37g
# https://www.stata.com/manuals/semexample37g.pdf
#
# Multinomial logistic regression and constrained mlogit (gsem_sysdsn1.dta)

test_that("SEM Example 37g: multinomial logistic regression and constraints", {
  res <- run_manual_example(
    c(
      'use "gsem_sysdsn1.dta", clear',
      'display "EX37_M1"',
      "gsem (i.insure <- i.nonwhite), mlogit",
      'display "M1_LL=" %16.8f e(ll)',
      'display "M1_N=" e(N)',
      'display "EX37_M2"',
      "gsem (2.insure <- i.nonwhite age i.male) (3.insure <- i.nonwhite i.site), mlogit",
      'display "M2_LL=" %16.8f e(ll)',
      'display "M2_N=" e(N)'
    ),
    data = "gsem_sysdsn1"
  )

  expect_identical(res$status, 0L, info = res$output)

  m1 <- manual_section(res, "EX37_M1", "EX37_M2")
  expect_manual_num_approx(res, "M1_N", 616, tol = 0)
  expect_manual_num_approx(res, "M1_LL", -551.78348, tol = 0.05)
  expect_manual_row_approx(m1, "1\\.nonwhite", c(0.6608212, 0.2157321, 3.06), tol = 5e-3, occurrence = 1L, label = "2.insure nonwhite")
  expect_manual_row_approx(m1, "^\\s*_cons\\s+", c(-1.941934, 0.1782185), tol = 5e-3, occurrence = 2L, label = "3.insure cons")

  m2 <- manual_section(res, "EX37_M2")
  expect_manual_num_approx(res, "M2_N", 615, tol = 0)
  expect_manual_num_approx(res, "M2_LL", -540.85164, tol = 0.05)
  expect_manual_row_approx(m2, "^\\s*age\\s+", c(-0.0101291, 0.0058972), tol = 2e-3, label = "2.insure age")
  expect_manual_row_approx(m2, "1\\.male", c(0.5037961, 0.1912717), tol = 5e-3, label = "2.insure male")
  expect_manual_row_approx(m2, "2\\.site", c(-1.273576, 0.4562854), tol = 1e-2, label = "3.insure 2.site")
})
