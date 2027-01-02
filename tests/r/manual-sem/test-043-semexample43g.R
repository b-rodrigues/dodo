# Stata 19 Structural Equation Modeling Reference Manual — Example 43g
# https://www.stata.com/manuals/semexample43g.pdf
#
# Tobit regression via gsem family(gaussian, lcensored(17)) (auto.dta)

test_that("SEM Example 43g: tobit regression via gsem", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "generate wgt = weight/1000",
      "gsem mpg <- wgt, family(gaussian, lcensored(17))",
      'display "EX43_LL=" %16.8f e(ll)',
      'display "EX43_N=" e(N)'
    ),
    data = "auto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EX43_N", 74, tol = 0)
  expect_manual_num_approx(res, "EX43_LL", -164.25438, tol = 0.02)
  expect_manual_row_approx(res, "^\\s*wgt\\s+", c(-6.87305, 0.700257, -9.82), tol = 1e-2, label = "wgt")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(41.49856, 2.058384, 20.16), tol = 0.02, label = "_cons")
  expect_manual_row_approx(res, "var\\(e\\.mpg\\)", c(14.78942, 2.817609), tol = 0.05, label = "var(e.mpg)")
})
