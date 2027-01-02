# Stata 19 Multilevel Mixed-Effects Reference Manual — mecloglog
# https://www.stata.com/manuals/memecloglog.pdf
#
# Worked examples:
# - Example 1: Two-level random-intercept model (union.dta)
# - Example 2: Three-level random-intercept model (towerlondon.dta)

test_that("ME manual 008 mecloglog: Example 1 union.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      'mecloglog union age grade not_smsa south##c.year || idcode:, intpoints(12)',
      'display "E_CMD=" e(cmd)',
      'display "E_CMD2=" e(cmd2)',
      'display "E_FAMILY=" e(family)',
      'display "E_LINK=" e(link)',
      'display "E_N=" e(N)',
      'display "E_LL=" %16.8f e(ll)',
      'display "E_CHI2=" %12.4f e(chi2)'
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mixed-effects cloglog regression\\s+Number of obs\\s*=\\s*26,200")
  expect_manual_row_approx(res, "Number of groups\\s*=", 4434, tol = 0, label = "n groups")
  expect_manual_row_approx(res, "Integration pts\\.\\s*=", 12, tol = 0, label = "intpoints")
  expect_manual_row_approx(res, "Wald chi2\\(6\\)\\s*=", 248.12, tol = 1.0, label = "Wald chi2")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -10535.941, tol = 0.05, label = "ll")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.0128542, 0.0119441, 1.08, 0.282), tol = 2e-3, label = "age")
  expect_manual_row_approx(res, "^\\s*grade\\s+", c(0.0699965, 0.0138551, 5.05, 0.000), tol = 2e-3, label = "grade")
  expect_manual_row_approx(res, "^\\s*not_smsa\\s+", c(-0.1982009, 0.0649258, -3.05, 0.002), tol = 2e-3, label = "not_smsa")
  expect_manual_row_approx(res, "^\\s*1\\.south\\s+", c(-2.049901, 0.4892644, -4.19, 0.000), tol = 5e-3, label = "1.south")
  expect_manual_row_approx(res, "^\\s*year\\s+", c(-0.0006158, 0.0123999, -0.05, 0.960), tol = 2e-3, label = "year")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(0.0164457, 0.0060685, 2.71, 0.007), tol = 2e-3, label = "south#c.year")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-3.277375, 0.6610552, -4.96, 0.000), tol = c(5e-3, 5e-3, 0.02, 1e-3), label = "_cons")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(3.489803, 0.1630921), tol = 1e-2, label = "var(_cons)")
  expect_manual_row_approx(res, "chibar2\\(01\\)\\s*=", 6009.33, tol = 1.0, label = "LR chibar2")
  expect_equal(manual_tag(res, "E_CMD"), "meglm")
  expect_equal(manual_tag(res, "E_CMD2"), "mecloglog")
  expect_equal(manual_tag(res, "E_FAMILY"), "bernoulli")
  expect_equal(manual_tag(res, "E_LINK"), "cloglog")
})

test_that("ME manual 008 mecloglog: Example 2 towerlondon.dta 3-level matches manual", {
  res <- run_manual_example(
    c(
      'use "towerlondon.dta", clear',
      'mecloglog dtlm difficulty i.group || family: || subject:'
    ),
    data = "towerlondon"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mixed-effects cloglog regression\\s+Number of obs\\s*=\\s*677")
  expect_manual_row_approx(res, "^\\s*family\\s+", c(118, 2, 5.7, 27), tol = 0.1, label = "family group")
  expect_manual_row_approx(res, "^\\s*subject\\s+", c(226, 2, 3.0, 3), tol = 0.1, label = "subject group")
  expect_manual_row_approx(res, "Wald chi2\\(3\\)\\s*=", 83.32, tol = 0.5, label = "Wald chi2")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -305.26516, tol = 1e-2, label = "ll")
  expect_manual_row_approx(res, "^\\s*difficulty\\s+", c(-1.342844, 0.1501508, -8.94, 0.000), tol = c(3e-3, 3e-3, 0.025, 1e-3), label = "difficulty")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(-0.1331007, 0.269389, -0.49, 0.621), tol = 3e-3, label = "group 2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(-0.7714314, 0.3097099, -2.49, 0.013), tol = 3e-3, label = "group 3")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-1.6718, 0.2290325, -7.30, 0.000), tol = 3e-3, label = "_cons")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.2353453, 0.2924064), tol = 5e-3, occurrence = 1L, label = "family var")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.7737687, 0.4260653), tol = 5e-3, occurrence = 2L, label = "subject var")
  expect_manual_row_approx(res, "chi2\\(2\\)\\s*=", 16.61, tol = 0.1, label = "LR chi2")
})
