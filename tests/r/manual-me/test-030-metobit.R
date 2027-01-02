# Stata 19 Multilevel Mixed-Effects Reference Manual — metobit
# https://www.stata.com/manuals/memetobit.pdf
#
# Worked example:
# - Example 1: Random-intercept model (nlswork.dta)

test_that("ME manual 030 metobit: Example 1 nlswork.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      'metobit ln_wage i.union age south##c.grade || idcode:, ul(1.96)',
      'display "E_CMD=" e(cmd) " E_CMD2=" e(cmd2)',
      'display "E_N=" e(N) " E_UNC=" e(N_unc) " E_LC=" e(N_lc) " E_RC=" e(N_rc)'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mixed-effects tobit regression\\s+Number of obs\\s*=\\s*19,224")
  expect_manual_row_approx(res, "Uncensored\\s*=", 13188, tol = 0, label = "unc")
  expect_manual_row_approx(res, "Left-censored\\s*=", 0, tol = 0, label = "lc")
  expect_manual_row_approx(res, "Right-censored\\s*=", 6036, tol = 0, label = "rc")
  expect_manual_row_approx(res, "Number of groups\\s*=", 4148, tol = 0, label = "groups")
  expect_manual_row_approx(res, "Wald chi2\\(5\\)\\s*=", 2812.43, tol = 5.0, label = "Wald")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -6818.5512, tol = 0.05, label = "ll")
  expect_manual_row_approx(res, "^\\s*1\\.union\\s+", c(0.1418088, 0.0068398, 20.73, 0.000), tol = 1e-3, label = "union")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.0107585, 0.0004068, 26.45, 0.000), tol = 1e-3, label = "age")
  expect_manual_row_approx(res, "^\\s*1\\.south\\s+", c(-0.2373995, 0.048346, -4.91, 0.000), tol = 2e-3, label = "south")
  expect_manual_row_approx(res, "^\\s*grade\\s+", c(0.0763865, 0.0029104, 26.25, 0.000), tol = 1e-3, label = "grade")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(0.0099306, 0.0037452, 2.65, 0.008), tol = 1e-3, label = "south#c.grade")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.4146363, 0.0396691, 10.45, 0.000), tol = 2e-3, label = "_cons")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.0985482, 0.003018), tol = 1e-3, label = "idcode var")
  expect_manual_row_approx(res, "var\\(e\\.ln_w", c(0.0619327, 0.000876), tol = 1e-3, label = "e var")
  expect_manual_row_approx(res, "chibar2\\(01\\)\\s*=", 7472.46, tol = 2.0, label = "LR chibar2")
  expect_equal(manual_tag(res, "E_CMD"), "meglm")
  expect_equal(manual_tag(res, "E_CMD2"), "metobit")
})
