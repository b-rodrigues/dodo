# Stata 19 Structural Equation Modeling Reference Manual — Example 8
# https://www.stata.com/manuals/semexample8.pdf
#
# Testing equality of coefficients, coeflegend, symbolic @name constraints, estat scoretests

test_that("SEM Example 8: test equality, @name constraints, estat scoretests", {
  res <- run_manual_example(
    c(
      'use "sem_sm1.dta", clear',
      "sem (r_occasp <- f_occasp r_intel r_ses f_ses) (f_occasp <- r_occasp f_intel f_ses r_ses), cov(e.r_occasp*e.f_occasp) standardized",
      'display "EX8_LEGEND"',
      "sem, coeflegend",
      "display sqrt(_b[/var(e.r_occasp)])",
      "display sqrt(_b[/var(e.f_occasp)])",
      'display "EX8_TEST"',
      "test (_b[r_occasp:r_intel]==_b[f_occasp:f_intel]) (_b[r_occasp:r_ses]==_b[f_occasp:f_ses]) (_b[r_occasp:f_ses]==_b[f_occasp:r_ses]) (_b[r_occasp:f_occasp]==_b[f_occasp:r_occasp])",
      'display "T_CHI2=" %12.4f r(chi2)',
      'display "T_DF=" r(df)',
      'display "T_P=" %12.6f r(p)',
      'display "EX8_CON"',
      "sem (r_occasp <- f_occasp@b1 r_intel@b2 r_ses@b3 f_ses@b4) (f_occasp <- r_occasp@b1 f_intel@b2 f_ses@b3 r_ses@b4), cov(e.r_occasp*e.f_occasp)",
      'display "C_LL=" %16.8f e(ll)',
      'display "C_CHI2=" %12.4f e(chi2_ms)',
      'display "C_DF=" e(df_ms)',
      'display "C_P=" %12.6f e(p_ms)',
      'display "EX8_SCORE"',
      "estat scoretests",
      "estat scoretests, min(0)"
    ),
    data = "sem_sm1"
  )

  expect_identical(res$status, 0L, info = res$output)

  leg <- manual_section(res, "EX8_LEGEND", "EX8_TEST")
  expect_manual_output_match(leg, "_b\\[r_occasp:f_occasp\\]")
  expect_manual_output_match(leg, "_b\\[/var\\(e\\.r_occasp\\)\\]")
  expect_manual_output_match(leg, "_b\\[/cov\\(e\\.r_occasp,e\\.f_occasp\\)\\]")

  expect_manual_num_approx(res, "T_CHI2", 1.61, tol = 0.05)
  expect_manual_num_approx(res, "T_DF", 4, tol = 0)
  expect_manual_num_approx(res, "T_P", 0.8062, tol = 5e-3)

  con <- manual_section(res, "EX8_CON", "EX8_SCORE")
  expect_manual_num_approx(res, "C_LL", -2617.8705, tol = 0.05)
  expect_manual_num_approx(res, "C_CHI2", 1.64, tol = 0.05)
  expect_manual_num_approx(res, "C_DF", 4, tol = 0)
  expect_manual_num_approx(res, "C_P", 0.8010, tol = 5e-3)
  expect_manual_row_approx(con, "^\\s*f_occasp\\s+", c(0.2471578, 0.1024504), tol = 5e-3, label = "constrained b1")
  expect_manual_row_approx(con, "^\\s*r_intel\\s+", c(0.3271847, 0.0407973), tol = 5e-3, label = "constrained b2")
  expect_manual_row_approx(con, "^\\s*r_ses\\s+", c(0.1635056, 0.0380582), tol = 5e-3, occurrence = 1L, label = "constrained b3")
  expect_manual_row_approx(con, "^\\s*f_ses\\s+", c(0.088364, 0.0427106), tol = 5e-3, occurrence = 1L, label = "constrained b4")

  sc <- manual_section(res, "EX8_SCORE")
  expect_manual_output_match(sc, "no score tests to report")
  expect_manual_row_approx(sc, "\\( 1\\)", c(0.014, 1, 0.91), tol = 0.02, label = "scoretest 1")
  expect_manual_row_approx(sc, "\\( 2\\)", c(1.225, 1, 0.27), tol = 0.05, label = "scoretest 2")
  expect_manual_row_approx(sc, "\\( 3\\)", c(0.055, 1, 0.81), tol = 0.02, label = "scoretest 3")
  expect_manual_row_approx(sc, "\\( 4\\)", c(0.136, 1, 0.71), tol = 0.02, label = "scoretest 4")
})
