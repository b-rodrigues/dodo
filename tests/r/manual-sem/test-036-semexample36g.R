# Stata 19 Structural Equation Modeling Reference Manual — Example 36g
# https://www.stata.com/manuals/semexample36g.pdf
#
# Generalized MIMIC model (gsem_issp93.dta)

test_that("SEM Example 36g: generalized MIMIC model (oprobit)", {
  res <- run_manual_example(
    c(
      'use "gsem_issp93.dta", clear',
      "gsem (y1 y2 y3 y4 <- SciAtt) (SciAtt <- sex), oprobit",
      'display "EX36_LL=" %16.8f e(ll)'
    ),
    data = "gsem_issp93"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EX36_LL", -5032.3778, tol = 0.2)
  expect_manual_row_approx(res, "^\\s*sex\\s+", c(-0.2337427, 0.0644245, -3.63), tol = 0.01, label = "SciAtt<-sex")
  expect_manual_row_approx(res, "var\\(e\\.SciAtt\\)", c(0.5283629, 0.0978703), tol = 0.03, label = "var(e.SciAtt)")
})
