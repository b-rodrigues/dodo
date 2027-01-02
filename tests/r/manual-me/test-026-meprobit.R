# Stata 19 Multilevel Mixed-Effects Reference Manual — meprobit
# https://www.stata.com/manuals/memeprobit.pdf
#
# Worked examples:
# - Example 1: Two-level random-intercept model (bangladesh.dta)
# - Example 2: Three-level random-intercept model (towerlondon.dta)

test_that("ME manual 026 meprobit: Example 1 bangladesh.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'meprobit c_use i.urban age i.children || district:'
    ),
    data = "bangladesh"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mixed-effects probit regression\\s+Number of obs\\s*=\\s*1,934")
  expect_manual_row_approx(res, "Number of groups\\s*=", 60, tol = 0, label = "n groups")
  expect_manual_row_approx(res, "Wald chi2\\(5\\)\\s*=", 115.36, tol = 0.5, label = "Wald chi2")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -1206.5336, tol = 1e-2, label = "ll")
  expect_manual_row_approx(res, "^\\s*Urban\\s+", c(0.4490191, 0.0727176, 6.17, 0.000), tol = 2e-3, label = "urban")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(-0.0162203, 0.0048005, -3.38, 0.001), tol = 1e-3, label = "age")
  expect_manual_row_approx(res, "1 child\\s+", c(0.674377, 0.0947829, 7.11, 0.000), tol = 2e-3, label = "c1")
  expect_manual_row_approx(res, "2 children\\s+", c(0.8281581, 0.1048136, 7.90, 0.000), tol = 2e-3, label = "c2")
  expect_manual_row_approx(res, "3 or more", c(0.8137876, 0.1073951, 7.58, 0.000), tol = 2e-3, label = "c3")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-1.02799, 0.0870307, -11.81, 0.000), tol = 2e-3, label = "_cons")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.0798719, 0.026886), tol = 2e-3, label = "var(_cons)")
  expect_manual_row_approx(res, "chibar2\\(01\\)\\s*=", 43.43, tol = 0.2, label = "LR chibar2")
})

test_that("ME manual 026 meprobit: Example 2 towerlondon.dta 3-level matches manual", {
  res <- run_manual_example(
    c(
      'use "towerlondon.dta", clear',
      'meprobit dtlm difficulty i.group || family: || subject:'
    ),
    data = "towerlondon"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mixed-effects probit regression\\s+Number of obs\\s*=\\s*677")
  expect_manual_row_approx(res, "^\\s*family\\s+", c(118, 2, 5.7, 27), tol = 0.1, label = "family group")
  expect_manual_row_approx(res, "^\\s*subject\\s+", c(226, 2, 3.0, 3), tol = 0.1, label = "subject group")
  expect_manual_row_approx(res, "Wald chi2\\(3\\)\\s*=", 83.28, tol = 0.5, label = "Wald chi2")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -304.88845, tol = 1e-2, label = "ll")
  expect_manual_row_approx(res, "^\\s*difficulty\\s+", c(-0.9329891, 0.1037376, -8.99, 0.000), tol = 2e-3, label = "difficulty")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(-0.1632243, 0.204265, -0.80, 0.424), tol = 2e-3, label = "group 2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(-0.6220196, 0.228063, -2.73, 0.006), tol = 2e-3, label = "group 3")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(-0.8405154, 0.1597223, -5.26, 0.000), tol = 2e-3, label = "_cons")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.2120948, 0.1736281), tol = 5e-3, occurrence = 1L, label = "family var")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.3559141, 0.219331), tol = 5e-3, occurrence = 2L, label = "subject var")
  expect_manual_row_approx(res, "chi2\\(2\\)\\s*=", 19.23, tol = 0.1, label = "LR chi2")
})
