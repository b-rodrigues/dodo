# Stata 19 Multilevel Mixed-Effects Reference Manual — meintreg
# https://www.stata.com/manuals/memeintreg.pdf
#
# Worked example:
# - Example 1: Three-level random-intercept model (mastitis.dta)

test_that("ME manual 012 meintreg: Example 1 mastitis.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "mastitis.dta", clear',
      'generate lnleft = ln(left)',
      'generate lnright = ln(right)',
      'meintreg lnleft lnright i.multiparous || farm: || cow:',
      'display "E_N=" e(N) " E_UNC=" e(N_unc) " E_LC=" e(N_lc) " E_RC=" e(N_rc) " E_INT=" e(N_int)',
      'display "E_CMD=" e(cmd) " E_CMD2=" e(cmd2)'
    ),
    data = "mastitis"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mixed-effects interval regression\\s+Number of obs\\s*=\\s*400")
  expect_manual_row_approx(res, "Uncensored\\s*=", 0, tol = 0, label = "unc")
  expect_manual_row_approx(res, "Left-censored\\s*=", 5, tol = 0, label = "lc")
  expect_manual_row_approx(res, "Right-censored\\s*=", 82, tol = 0, label = "rc")
  expect_manual_row_approx(res, "Interval-cens\\.\\s*=", 313, tol = 0, label = "int")
  expect_manual_row_approx(res, "^\\s*farm\\s+", c(10, 40, 40.0, 40), tol = 0.1, label = "farm")
  expect_manual_row_approx(res, "^\\s*cow\\s+", c(100, 4, 4.0, 4), tol = 0.1, label = "cow")
  expect_manual_row_approx(res, "Wald chi2\\(1\\)\\s*=", 8.75, tol = 0.05, label = "Wald")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -846.24426, tol = 1e-2, label = "ll")
  expect_manual_row_approx(res, "^\\s*1\\.multiparous\\s+", c(-0.5689113, 0.1923729, -2.96, 0.003), tol = 3e-3, label = "multiparous")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(5.644119, 0.1896383, 29.76, 0.000), tol = 3e-3, label = "_cons")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.0246795, 0.0258621), tol = 2e-3, occurrence = 1L, label = "farm var")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.2481394, 0.0497735), tol = 3e-3, occurrence = 2L, label = "cow var")
  expect_manual_row_approx(res, "var\\(e\\.lnleft\\)", c(0.2626232, 0.0257671), tol = 3e-3, label = "e var")
  expect_manual_row_approx(res, "chi2\\(2\\)\\s*=", 110.47, tol = 0.2, label = "LR chi2")
  expect_equal(manual_tag(res, "E_CMD"), "meglm")
  expect_equal(manual_tag(res, "E_CMD2"), "meintreg")
})
