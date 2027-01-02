# Stata 19 Multilevel Mixed-Effects Reference Manual — estat df
# https://www.stata.com/manuals/meestatdf.pdf
#
# Worked example:
# - Example 1: Changing the degrees of freedom method (veneer.dta)

test_that("ME manual 002 estat df: Example 1 veneer.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "veneer.dta", clear',
      'display "MIXED_BEGIN"',
      'mixed gcf followup base_gcf cda age || patient: followup, covariance(unstructured) || tooth:, reml nolog dfmethod(kroger)',
      'display "DF_DEFAULT_BEGIN"',
      'estat df',
      'display "DF_COMP_BEGIN"',
      'estat df, method(kroger satterthwaite)',
      'display "DF_POST_BEGIN"',
      'estat df, method(satterthwaite) post',
      'display "POST_DFMETHOD=" e(dfmethod)',
      'display "POST_DFMIN=" %12.5f e(df_min)',
      'display "POST_DFAVG=" %12.5f e(df_avg)',
      'display "POST_DFMAX=" %12.5f e(df_max)'
    ),
    data = "veneer"
  )

  expect_identical(res$status, 0L, info = res$output)

  mx <- manual_section(res, "MIXED_BEGIN", "DF_DEFAULT_BEGIN")
  expect_manual_output_match(mx, "Mixed-effects REML regression\\s+Number of obs\\s*=\\s*110")
  expect_manual_row_approx(mx, "patient\\s+", c(12, 2, 9.2, 12), tol = 0.1, label = "patient group")
  expect_manual_row_approx(mx, "tooth\\s+", c(55, 2, 2.0, 2), tol = 0.1, label = "tooth group")
  expect_manual_row_approx(mx, "Log restricted-likelihood\\s*=", -420.92761, tol = 1e-3, label = "reml ll")
  expect_manual_row_approx(mx, "F\\(4,\\s*27\\.96\\)\\s*=", 1.47, tol = 0.05, label = "F stat")
  expect_manual_row_approx(mx, "^\\s*followup\\s+", c(0.3009815, 1.938641, 0.16, 0.879), tol = 2e-3, occurrence = 1L, label = "followup")
  expect_manual_row_approx(mx, "^\\s*base_gcf\\s+", c(-0.0183127, 0.1466261, -0.12, 0.901), tol = 2e-3, label = "base_gcf")
  expect_manual_row_approx(mx, "^\\s*cda\\s+", c(-0.329303, 0.5533506, -0.60, 0.554), tol = 2e-3, label = "cda")
  expect_manual_row_approx(mx, "^\\s*age\\s+", c(-0.5773932, 0.2350491, -2.46, 0.033), tol = 2e-3, label = "age")
  expect_manual_row_approx(mx, "^\\s*_cons\\s+", c(45.73862, 13.21824, 3.46, 0.002), tol = 1e-2, label = "_cons")
  expect_manual_row_approx(mx, "var\\(followup\\)", c(41.88772, 18.79997), tol = 5e-2, label = "var(followup)")
  expect_manual_row_approx(mx, "var\\(_cons\\)", c(524.9851, 253.0205), tol = 0.5, occurrence = 1L, label = "patient var(_cons)")
  expect_manual_row_approx(mx, "cov\\(followup,_cons\\)", c(-140.4229, 66.57623), tol = 0.2, label = "cov")
  expect_manual_row_approx(mx, "var\\(_cons\\)", c(47.45738, 16.63034), tol = 5e-2, occurrence = 2L, label = "tooth var(_cons)")
  expect_manual_row_approx(mx, "var\\(Residual\\)", c(48.86704, 10.50523), tol = 5e-2, label = "var(Residual)")

  d1 <- manual_section(res, "DF_DEFAULT_BEGIN", "DF_COMP_BEGIN")
  expect_manual_output_match(d1, "Degrees of freedom")
  expect_manual_output_match(d1, "Kenward-\\s*Roger")
  expect_manual_row_approx(d1, "^\\s*followup\\s+", 10.96355, tol = 5e-2, label = "kr followup")
  expect_manual_row_approx(d1, "^\\s*base_gcf\\s+", 47.2708, tol = 0.1, label = "kr base_gcf")
  expect_manual_row_approx(d1, "^\\s*cda\\s+", 50.70932, tol = 0.1, label = "kr cda")
  expect_manual_row_approx(d1, "^\\s*age\\s+", 10.41127, tol = 5e-2, label = "kr age")
  expect_manual_row_approx(d1, "^\\s*_cons\\s+", 25.43377, tol = 0.1, label = "kr _cons")

  d2 <- manual_section(res, "DF_COMP_BEGIN", "DF_POST_BEGIN")
  expect_manual_output_match(d2, "Kenward-\\s*Roger\\s+Satterthwaite")
  expect_manual_row_approx(d2, "^\\s*followup\\s+", c(10.96355, 10.96355), tol = 5e-2, label = "cmp followup")
  expect_manual_row_approx(d2, "^\\s*base_gcf\\s+", c(47.2708, 47.2708), tol = 0.1, label = "cmp base_gcf")
  expect_manual_row_approx(d2, "^\\s*cda\\s+", c(50.70932, 50.70932), tol = 0.1, label = "cmp cda")
  expect_manual_row_approx(d2, "^\\s*age\\s+", c(10.41127, 10.41127), tol = 5e-2, label = "cmp age")
  expect_manual_row_approx(d2, "^\\s*_cons\\s+", c(25.43377, 25.43377), tol = 0.1, label = "cmp _cons")

  d3 <- manual_section(res, "DF_POST_BEGIN")
  expect_manual_output_match(d3, "Satterthwaite")
  expect_equal(manual_tag(d3, "POST_DFMETHOD"), "satterthwaite")
  expect_manual_num_approx(d3, "POST_DFMIN", 10.41127, tol = 5e-2)
  expect_manual_num_approx(d3, "POST_DFAVG", 28.95774, tol = 0.1)
  expect_manual_num_approx(d3, "POST_DFMAX", 50.70932, tol = 0.1)
})
