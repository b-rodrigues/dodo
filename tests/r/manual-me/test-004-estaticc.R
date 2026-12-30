# Stata 19 Multilevel Mixed-Effects Reference Manual — estat icc
# https://www.stata.com/manuals/meestaticc.pdf
#
# Cross-referenced examples:
# - Example 2 in [ME] mixed postestimation (pefrate.dta)
# - Example 3 in [ME] mixed postestimation (productivity.dta)

test_that("ME manual 004 estat icc: 2-level pefrate.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "pefrate.dta", clear',
      'mixed wm || id:',
      'display "ICC_BEGIN"',
      'estat icc',
      'display "R_ICC2=" %12.7f r(icc2)',
      'display "R_SE2=" %12.7f r(se2)',
      'display "R_LEVEL=" r(level)'
    ),
    data = "pefrate"
  )

  expect_identical(res$status, 0L, info = res$output)
  icc <- manual_section(res, "ICC_BEGIN")
  expect_manual_output_match(icc, "Intraclass correlation")
  expect_manual_row_approx(icc, "^\\s*id\\s+", c(0.9665602, 0.0159495, 0.9165853, 0.9870185), tol = 1e-3, label = "pefrate icc")
  expect_manual_num_approx(icc, "R_ICC2", 0.9665602, tol = 1e-3)
  expect_manual_num_approx(icc, "R_SE2", 0.0159495, tol = 1e-3)
  expect_equal(manual_num(icc, "R_LEVEL"), 95)
})

test_that("ME manual 004 estat icc: 3-level productivity.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "productivity.dta", clear',
      'mixed gsp private emp hwy water other unemp || region: || state:',
      'display "ICC_BEGIN"',
      'estat icc',
      'display "R_ICC3=" %12.7f r(icc3)',
      'display "R_SE3=" %12.7f r(se3)',
      'display "R_ICC2=" %12.7f r(icc2)',
      'display "R_SE2=" %12.7f r(se2)'
    ),
    data = "productivity"
  )

  expect_identical(res$status, 0L, info = res$output)
  icc <- manual_section(res, "ICC_BEGIN")
  expect_manual_output_match(icc, "Residual intraclass correlation")
  expect_manual_row_approx(icc, "^\\s*region\\s+", c(0.159893, 0.127627, 0.0287143, 0.5506202), tol = 2e-3, label = "region icc")
  expect_manual_row_approx(icc, "^\\s*state\\|region\\s+", c(0.8516265, 0.0301733, 0.7823466, 0.9016272), tol = 2e-3, label = "state|region icc")
  expect_manual_num_approx(icc, "R_ICC3", 0.159893, tol = 2e-3)
  expect_manual_num_approx(icc, "R_SE3", 0.127627, tol = 2e-3)
  expect_manual_num_approx(icc, "R_ICC2", 0.8516265, tol = 2e-3)
  expect_manual_num_approx(icc, "R_SE2", 0.0301733, tol = 2e-3)
})
