# Stata 19 Structural Equation Modeling Reference Manual — Example 49g
# https://www.stata.com/manuals/semexample49g.pdf
#
# Multiple-group Weibull survival model (gsem_cancer.dta)

test_that("SEM Example 49g: multiple-group Weibull survival model", {
  res <- run_manual_example(
    c(
      'use "gsem_cancer.dta", clear',
      'display "EX49_FIT"',
      "gsem (studytime <- age, family(weibull, failure(died))), group(drug) ginvariant(coef)",
      'display "EX49_LL=" %16.8f e(ll)',
      'display "EX49_N=" e(N)',
      'display "EX49_NG=" e(N_groups)',
      'display "EX49_BP"',
      "gsem, byparm",
      'display "EX49_TEST"',
      "test _b[studytime:1.drug]=_b[studytime:2.drug]=_b[studytime:3.drug]",
      'display "T_CHI2=" %12.4f r(chi2)',
      'display "T_DF=" r(df)',
      'display "T_P=" %12.6f r(p)'
    ),
    data = "gsem_cancer"
  )

  expect_identical(res$status, 0L, info = res$output)
  f <- manual_section(res, "EX49_FIT", "EX49_BP")
  expect_manual_num_approx(res, "EX49_N", 48, tol = 0)
  expect_manual_num_approx(res, "EX49_NG", 3, tol = 0)
  expect_manual_num_approx(res, "EX49_LL", -109.28976, tol = 0.05)
  expect_manual_row_approx(f, "age\\s*\\|", c(0.1212332, 0.0367538), tol = 5e-3, occurrence = 1L, label = "age")
  expect_manual_row_approx(f, "ln_p", c(0.4541282, 0.1715663), tol = 1e-2, occurrence = 1L, label = "g1 ln_p")
  expect_manual_row_approx(f, "ln_p", c(0.9413477, 0.2943728), tol = 2e-2, occurrence = 2L, label = "g2 ln_p")
  expect_manual_row_approx(f, "ln_p", c(0.6735495, 0.369625), tol = 2e-2, occurrence = 3L, label = "g3 ln_p")

  bp <- manual_section(res, "EX49_BP", "EX49_TEST")
  expect_manual_output_match(bp, "age")
  expect_manual_output_match(bp, "ln_p")

  expect_manual_num_approx(res, "T_CHI2", 5.49, tol = 0.1)
  expect_manual_num_approx(res, "T_DF", 2, tol = 0)
  expect_manual_num_approx(res, "T_P", 0.0641, tol = 5e-3)
})
