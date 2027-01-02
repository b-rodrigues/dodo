# Stata 19 Multilevel Mixed-Effects Reference Manual — estat wcorrelation
# https://www.stata.com/manuals/meestatwcorrelation.pdf
#
# Worked example:
# - Example 1: Displaying within-cluster correlations for different clusters (childweight.dta)

test_that("ME manual 007 estat wcorrelation: Example 1 childweight.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "childweight.dta", clear',
      'display "FIT_BEGIN"',
      'mixed weight age || id: age, covariance(unstructured)',
      'display "WC1_BEGIN"',
      'estat wcorrelation, list',
      'display "WC2_BEGIN"',
      'estat wcorrelation, at(id=258) list'
    ),
    data = "childweight"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "WC1_BEGIN")
  expect_manual_output_match(fit, "Mixed-effects ML regression\\s+Number of obs\\s*=\\s*198")
  expect_manual_row_approx(fit, "Number of groups\\s*=", 68, tol = 0, label = "n groups")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -342.71777, tol = 1e-3, label = "ll")
  expect_manual_row_approx(fit, "^\\s*age\\s+", c(3.459671, 0.1258878, 27.48, 0.000), tol = 1e-3, label = "age")
  expect_manual_row_approx(fit, "^\\s*_cons\\s+", c(5.110496, 0.149478, 34.19, 0.000), tol = 1e-3, label = "_cons")
  expect_manual_row_approx(fit, "var\\(age\\)", c(0.2023928, 0.12429), tol = 2e-3, label = "var(age)")
  expect_manual_row_approx(fit, "var\\(_cons\\)", c(0.0970259, 0.1108024), tol = 2e-3, label = "var(_cons)")
  expect_manual_row_approx(fit, "cov\\(age,_cons\\)", c(0.1401334, 0.0566912), tol = 2e-3, label = "cov(age,_cons)")
  expect_manual_row_approx(fit, "var\\(Residual\\)", c(1.357922, 0.1650507), tol = 2e-3, label = "var(Residual)")

  wc1 <- manual_section(res, "WC1_BEGIN", "WC2_BEGIN")
  expect_manual_output_match(wc1, "Standard deviations and correlations for id = 45:")
  expect_manual_row_approx(wc1, "^\\s*sd\\s+", c(1.224, 1.314, 1.448, 1.506, 1.771), tol = 5e-3, label = "id 45 sd")
  expect_manual_row_approx(wc1, "^\\s*1\\s+", 1.000, tol = 2e-3, occurrence = 1L, label = "id 45 r1")
  expect_manual_row_approx(wc1, "^\\s*2\\s+", c(0.141, 1.000), tol = 5e-3, occurrence = 1L, label = "id 45 r2")
  expect_manual_row_approx(wc1, "^\\s*3\\s+", c(0.181, 0.274, 1.000), tol = 5e-3, occurrence = 1L, label = "id 45 r3")
  expect_manual_row_approx(wc1, "^\\s*4\\s+", c(0.193, 0.293, 0.376, 1.000), tol = 5e-3, occurrence = 1L, label = "id 45 r4")
  expect_manual_row_approx(wc1, "^\\s*5\\s+", c(0.230, 0.348, 0.447, 0.477, 1.000), tol = 5e-3, occurrence = 1L, label = "id 45 r5")
  expect_manual_output_match(wc1, "Data:")

  wc2 <- manual_section(res, "WC2_BEGIN")
  expect_manual_output_match(wc2, "Standard deviations and correlations for id = 258:")
  expect_manual_row_approx(wc2, "^\\s*sd\\s+", c(1.231, 1.320, 1.424, 1.782), tol = 5e-3, label = "id 258 sd")
  expect_manual_row_approx(wc2, "^\\s*2\\s+", c(0.152, 1.000), tol = 5e-3, occurrence = 1L, label = "id 258 r2")
  expect_manual_row_approx(wc2, "^\\s*3\\s+", c(0.186, 0.270, 1.000), tol = 5e-3, occurrence = 1L, label = "id 258 r3")
  expect_manual_row_approx(wc2, "^\\s*4\\s+", c(0.244, 0.356, 0.435, 1.000), tol = 5e-3, occurrence = 1L, label = "id 258 r4")
})
