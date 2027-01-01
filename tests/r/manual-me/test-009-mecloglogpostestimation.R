# Stata 19 Multilevel Mixed-Effects Reference Manual — mecloglog postestimation
# https://www.stata.com/manuals/memecloglogpostestimation.pdf
#
# Worked example:
# - Example 1: Obtaining predicted probabilities and random effects (towerlondon.dta)

test_that("ME manual 009 mecloglog postestimation: Example 1 towerlondon.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "towerlondon.dta", clear',
      'mecloglog dtlm difficulty i.group || family: || subject:',
      'predict pr',
      'predict re*, reffects',
      'display "LIST_BEGIN"',
      'list family subject dtlm pr re1 re2 if family==16, sepby(subject)'
    ),
    data = "towerlondon"
  )

  expect_identical(res$status, 0L, info = res$output)
  lst <- manual_section(res, "LIST_BEGIN")
  expect_manual_row_approx(lst, "^\\s*208\\.\\s+", c(16, 5, 1, 0.486453, 0.4184933, 0.2760492), tol = 3e-3, label = "obs 208")
  expect_manual_row_approx(lst, "^\\s*209\\.\\s+", c(16, 5, 0, 0.1597047, 0.4184933, 0.2760492), tol = 3e-3, label = "obs 209")
  expect_manual_row_approx(lst, "^\\s*210\\.\\s+", c(16, 5, 0, 0.0444156, 0.4184933, 0.2760492), tol = 3e-3, label = "obs 210")
  expect_manual_row_approx(lst, "^\\s*211\\.\\s+", c(16, 34, 1, 0.9659582, 0.4184933, 1.261488), tol = 3e-3, label = "obs 211")
  expect_manual_row_approx(lst, "^\\s*214\\.\\s+", c(16, 35, 0, 0.5571261, 0.4184933, -0.1616545), tol = 3e-3, label = "obs 214")
  expect_manual_row_approx(lst, "^\\s*216\\.\\s+", c(16, 35, 0, 0.0540124, 0.4184933, -0.1616545), tol = 3e-3, label = "obs 216")
})
