# Stata 19 Structural Equation Modeling Reference Manual — Example 12
# https://www.stata.com/manuals/semexample12.pdf
#
# Seemingly unrelated regression with sem (auto.dta)

test_that("SEM Example 12: seemingly unrelated regression (SUR)", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "sem (price <- foreign mpg displacement) (weight <- foreign length), cov(e.price*e.weight)",
      'display "EX12_N=" e(N)',
      'display "EX12_LL=" %16.8f e(ll)',
      'display "EX12_CHI2=" %12.4f e(chi2_ms)',
      'display "EX12_DF=" e(df_ms)',
      'display "EX12_P=" %12.6f e(p_ms)'
    ),
    data = "auto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EX12_N", 74, tol = 0)
  expect_manual_num_approx(res, "EX12_LL", -2133.1956, tol = 0.1)
  expect_manual_num_approx(res, "EX12_CHI2", 38.86, tol = 0.1)
  expect_manual_num_approx(res, "EX12_DF", 3, tol = 0)
  expect_manual_num_approx(res, "EX12_P", 0.0000, tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(2940.929, 724.7311, 4.06), tol = 1.0, occurrence = 1L, label = "price foreign")
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(-105.0163, 57.93461, -1.81), tol = 0.2, label = "price mpg")
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(-153.2515, 76.21732, -2.01), tol = 0.2, occurrence = 2L, label = "weight foreign")
  expect_manual_row_approx(res, "^\\s*length\\s+", c(30.73507, 1.584743, 19.39), tol = 0.05, label = "weight length")
  expect_manual_row_approx(res, "e\\.weight\\)", c(209268, 73909.54, 2.83), tol = 100, label = "cov(e.price,e.weight)")
})
