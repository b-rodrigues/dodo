# Stata 19 Structural Equation Modeling Reference Manual — Example 13
# https://www.stata.com/manuals/semexample13.pdf
#
# Equation-level Wald test (estat eqtest) after SUR on auto.dta

test_that("SEM Example 13: estat eqtest", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "sem (price <- foreign mpg displacement) (weight <- foreign length), cov(e.price*e.weight)",
      "estat eqtest"
    ),
    data = "auto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Wald tests for equations")
  expect_manual_row_approx(res, "^\\s*price\\s+", c(36.43, 3, 0.0000), tol = 0.2, label = "eqtest price")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(633.34, 2, 0.0000), tol = 1.0, label = "eqtest weight")
})
