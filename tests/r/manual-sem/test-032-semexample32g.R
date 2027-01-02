# Stata 19 Structural Equation Modeling Reference Manual — Example 32g
# https://www.stata.com/manuals/semexample32g.pdf
#
# Full generalized structural equation model (gsem_cfa.dta)

test_that("SEM Example 32g: full generalized SEM (MathAtt -> MathAb)", {
  res <- run_manual_example(
    c(
      'use "gsem_cfa.dta", clear',
      "gsem (MathAb -> q1-q8, logit) (MathAtt -> att1-att5, ologit) (MathAtt -> MathAb)",
      'display "EX32_LL=" %16.8f e(ll)'
    ),
    data = "gsem_cfa"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EX32_LL", -6394.3923, tol = 0.2)
  expect_manual_row_approx(res, "^\\s*MathAtt\\s+", c(0.581103, 0.14776, 3.93), tol = 0.04, occurrence = 6L, label = "MathAb<-MathAtt")
  expect_manual_row_approx(res, "var\\(e\\.MathAb\\)", c(1.787117, 0.5974753), tol = 0.1, label = "var(e.MathAb)")
  expect_manual_row_approx(res, "var\\(MathAtt\\)", c(1.520854, 0.4077885), tol = 0.08, label = "var(MathAtt)")
})
