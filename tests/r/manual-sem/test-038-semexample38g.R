# Stata 19 Structural Equation Modeling Reference Manual — Example 38g
# https://www.stata.com/manuals/semexample38g.pdf
#
# Random-intercept and random-slope models (gsem_nlsy.dta)

test_that("SEM Example 38g: multilevel random-intercept and random-slope models", {
  res <- run_manual_example(
    c(
      'use "gsem_nlsy.dta", clear',
      'display "EX38_RI1"',
      "gsem (ln_wage <- i.union grade M1[idcode])",
      'display "RI1_LL=" %16.8f e(ll)',
      'display "RI1_N=" e(N)',
      'display "EX38_RI2"',
      "gsem (ln_wage <- i.union M1[idcode]) (M1[idcode] <- grade)",
      'display "RI2_LL=" %16.8f e(ll)',
      'display "EX38_RS1"',
      "gsem (ln_wage <- i.union grade i.union#c.grade M1[idcode] 1.union#M2[idcode])",
      'display "RS1_LL=" %16.8f e(ll)',
      'display "EX38_RS2"',
      "gsem (ln_wage <- i.union M1[idcode] 1.union#M2[idcode]) (M1[idcode] M2[idcode] <- grade), cov(e.M1[idcode]*e.M2[idcode])",
      'display "RS2_LL=" %16.8f e(ll)'
    ),
    data = "gsem_nlsy"
  )

  expect_identical(res$status, 0L, info = res$output)

  ri1 <- manual_section(res, "EX38_RI1", "EX38_RI2")
  expect_manual_num_approx(res, "RI1_N", 1904, tol = 0)
  expect_manual_num_approx(res, "RI1_LL", -607.49233, tol = 0.05)
  expect_manual_row_approx(ri1, "1\\.union", c(0.1637408, 0.0227254), tol = 5e-3, label = "ri1 union")
  expect_manual_row_approx(ri1, "^\\s*grade\\s+", c(0.0767919, 0.0067923), tol = 5e-3, label = "ri1 grade")
  expect_manual_row_approx(ri1, "M1\\[idcode\\]\\)", c(0.080247, 0.0073188), tol = 5e-3, label = "ri1 var(M1)")
  expect_manual_row_approx(ri1, "var\\(e\\.ln_w", c(0.078449, 0.0028627), tol = 5e-3, label = "ri1 var(e)")

  expect_manual_num_approx(res, "RI2_LL", -607.49233, tol = 0.05)

  rs1 <- manual_section(res, "EX38_RS1", "EX38_RS2")
  expect_manual_num_approx(res, "RS1_LL", -581.29003, tol = 0.1)
  expect_manual_row_approx(rs1, "M1\\[idcode\\]\\)", c(0.0927931, 0.0088245), tol = 1e-2, label = "rs1 var(M1)")
  expect_manual_row_approx(rs1, "M2\\[idcode\\]\\)", c(0.0823065, 0.018622), tol = 1e-2, occurrence = 1L, label = "rs1 var(M2)")
  expect_manual_row_approx(rs1, "var\\(e\\.ln_w", c(0.0720873, 0.0027135), tol = 5e-3, label = "rs1 var(e)")

  expect_manual_num_approx(res, "RS2_LL", -581.29003, tol = 0.1)
})
