# Stata 19 Multilevel Mixed-Effects Reference Manual — menbreg postestimation
# https://www.stata.com/manuals/memenbregpostestimation.pdf
#
# Worked example:
# - Example 1: Predicting counts and random effects (melanoma.dta)

test_that("ME manual 017 menbreg postestimation: Example 1 melanoma.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "melanoma.dta", clear',
      'menbreg deaths uv, exposure(expected) || nation: || region:',
      'predict mu',
      'predict re_nat re_reg, reffects',
      'display "LIST_BEGIN"',
      'list nation region deaths mu re_nat re_reg if nation==1, sepby(region)'
    ),
    data = "melanoma"
  )

  expect_identical(res$status, 0L, info = res$output)
  lst <- manual_section(res, "LIST_BEGIN")
  expect_manual_row_approx(lst, "^\\s*1\\.\\s+Belgium\\s+", c(1, 79, 64.4892, -0.0819939, 0.2937711), tol = 0.05, label = "obs 1")
  expect_manual_row_approx(lst, "^\\s*2\\.\\s+Belgium\\s+", c(2, 80, 77.64736, -0.0819939, 0.024005), tol = 0.05, label = "obs 2")
  expect_manual_row_approx(lst, "^\\s*7\\.\\s+Belgium\\s+", c(3, 19, 8.770186, -0.0819939, -0.3434432), tol = 0.05, label = "obs 7")
  expect_manual_row_approx(lst, "^\\s*11\\.\\s+Belgium\\s+", c(3, 12, 12.93873, -0.0819939, -0.3434432), tol = 0.05, label = "obs 11")
})
