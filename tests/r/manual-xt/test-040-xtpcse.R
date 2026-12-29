# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtpcse
# https://www.stata.com/manuals/xtxtpcse.pdf
#
# Worked examples:
#   Example 1: Controlling for heteroskedasticity and cross-panel correlation (grunfeld)
#   Example 2: Comparing the FGLS and PCSE approaches (grunfeld)
#   Example 3: Controlling for cross-panel correlation and autocorrelation (grunfeld)
#   Example 4: Controlling for heteroskedasticity only; not quite PCSEs (grunfeld)

test_that("xtpcse: manual example 1 listing, xtset, and default PCSE", {
  res <- run_manual_example(
    c(
      'use "grunfeld.dta", clear',
      'display "EX1_LIST"',
      "list in 1/5",
      'display "EX1_XTSET"',
      "xtset company year, yearly",
      'display "EX1_PCSE"',
      "xtpcse invest mvalue kstock",
      'display "EX1_N=" e(N)',
      'display "EX1_NG=" e(N_g)',
      'display "EX1_NCF=" e(n_cf)',
      'display "EX1_NCV=" e(n_cv)',
      'display "EX1_NCR=" e(n_cr)',
      'display "EX1_GMIN=" e(g_min)',
      'display "EX1_GAVG=" e(g_avg)',
      'display "EX1_GMAX=" e(g_max)',
      'display "EX1_DFM=" e(df_m)',
      'display "EX1_R2=" e(r2)',
      'display "EX1_CHI2=" e(chi2)',
      'display "EX1_P=" e(p)',
      'display "EX1_CMD=" e(cmd)',
      'display "EX1_IVAR=" e(ivar)',
      'display "EX1_TVAR=" e(tvar)',
      'display "EX1_PANELS=" e(panels)',
      'display "EX1_CORR=" e(corr)',
      'display "EX1_BALANCE=" e(balance)',
      'display "EX1_CHI2TYPE=" e(chi2type)',
      'display "EX1_END"'
    ),
    data = "grunfeld"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec_list <- manual_section(res, "EX1_LIST", "EX1_XTSET")
  expect_manual_row_approx(sec_list, "^\\s*1\\.\\s+", c(1, 1935, 317.6, 3078.5, 2.8, 1), tol = 1e-3)
  expect_manual_row_approx(sec_list, "^\\s*2\\.\\s+", c(1, 1936, 391.8, 4661.7, 52.6, 2), tol = 1e-3)
  expect_manual_row_approx(sec_list, "^\\s*3\\.\\s+", c(1, 1937, 410.6, 5387.1, 156.9, 3), tol = 1e-3)
  expect_manual_row_approx(sec_list, "^\\s*4\\.\\s+", c(1, 1938, 257.7, 2792.2, 209.2, 4), tol = 1e-3)
  expect_manual_row_approx(sec_list, "^\\s*5\\.\\s+", c(1, 1939, 330.8, 4313.2, 203.4, 5), tol = 1e-3)

  sec_xt <- manual_section(res, "EX1_XTSET", "EX1_PCSE")
  expect_manual_output_match(sec_xt, "Panel variable:\\s*company\\s*\\(strongly balanced\\)")
  expect_manual_output_match(sec_xt, "Time variable:\\s*year,\\s*1935 to 1954")
  expect_manual_output_match(sec_xt, "Delta:\\s*1 year")

  sec <- manual_section(res, "EX1_PCSE", "EX1_END")
  expect_manual_output_match(
    sec,
    "Linear regression, correlated panels corrected standard errors \\(PCSEs\\)"
  )
  expect_manual_output_match(sec, "Group variable:\\s*company")
  expect_manual_output_match(sec, "Time variable:\\s*year")
  expect_manual_output_match(sec, "Panels:\\s*correlated \\(balanced\\)")
  expect_manual_output_match(sec, "Autocorrelation:\\s*no autocorrelation")
  expect_manual_row_approx(sec, "Number of obs\\s*=\\s*", 200, tol = 1e-6)
  expect_manual_row_approx(sec, "Number of groups\\s*=\\s*", 10, tol = 1e-6)
  expect_manual_row_approx(sec, "\\bmin\\s*=\\s*", 20, tol = 1e-6)
  expect_manual_row_approx(sec, "\\bavg\\s*=\\s*", 20, tol = 1e-6)
  expect_manual_row_approx(sec, "\\bmax\\s*=\\s*", 20, tol = 1e-6)
  expect_manual_row_approx(sec, "Estimated covariances\\s*=\\s*", 55, tol = 1e-6)
  expect_manual_row_approx(sec, "Estimated autocorrelations\\s*=\\s*", 0, tol = 1e-6)
  expect_manual_row_approx(sec, "Estimated coefficients\\s*=\\s*", 3, tol = 1e-6)
  expect_manual_row_approx(sec, "R-squared\\s*=\\s*", 0.8124, tol = 1e-4)
  expect_manual_row_approx(sec, "Wald chi2\\(2\\)\\s*=\\s*", 637.41, tol = 1e-2)
  expect_manual_row_approx(sec, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)

  expect_manual_output_match(sec, "Panel-corrected")
  expect_manual_row_approx(
    sec, "^\\s*mvalue\\s*(?:[|│]\\s*)?",
    c(0.1155622, 0.0072124, 16.02, 0.000, 0.101426, 0.1296983),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*kstock\\s*(?:[|│]\\s*)?",
    c(0.2306785, 0.0278862, 8.27, 0.000, 0.1760225, 0.2853345),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(-42.71437, 6.780965, -6.30, 0.000, -56.00482, -29.42392),
    tol = 1e-3
  )

  expect_manual_num_approx(sec, "EX1_N", 200, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_NG", 10, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_NCF", 3, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_NCV", 55, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_NCR", 0, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_GMIN", 20, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_GAVG", 20, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_GMAX", 20, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_DFM", 2, tol = 1e-6)
  expect_manual_num_approx(sec, "EX1_R2", 0.8124, tol = 1e-4)
  expect_manual_num_approx(sec, "EX1_CHI2", 637.41, tol = 1e-2)
  expect_manual_num_approx(sec, "EX1_P", 0.0000, tol = 1e-4)
  expect_identical(manual_tag(sec, "EX1_CMD"), "xtpcse")
  expect_identical(manual_tag(sec, "EX1_IVAR"), "company")
  expect_identical(manual_tag(sec, "EX1_TVAR"), "year")
  expect_identical(manual_tag(sec, "EX1_PANELS"), "correlated")
  expect_identical(manual_tag(sec, "EX1_CORR"), "independent")
  expect_identical(manual_tag(sec, "EX1_BALANCE"), "balanced")
  expect_identical(manual_tag(sec, "EX1_CHI2TYPE"), "Wald")
})

test_that("xtpcse: manual example 2 compares FGLS and PCSE with common AR(1)", {
  res <- run_manual_example(
    c(
      'use "grunfeld.dta", clear',
      "xtset company year, yearly",
      'display "EX2_FGLS"',
      "xtgls invest mvalue kstock, panels(correlated)",
      'display "EX2_AR1"',
      "xtpcse invest mvalue kstock, correlation(ar1)",
      'display "EX2_N=" e(N)',
      'display "EX2_NG=" e(N_g)',
      'display "EX2_NCF=" e(n_cf)',
      'display "EX2_NCV=" e(n_cv)',
      'display "EX2_NCR=" e(n_cr)',
      'display "EX2_R2=" e(r2)',
      'display "EX2_CHI2=" e(chi2)',
      'display "EX2_P=" e(p)',
      'display "EX2_RHO=" e(rho)',
      'display "EX2_CORR=" e(corr)',
      'display "EX2_RHOTYPE=" e(rhotype)',
      'display "EX2_END"'
    ),
    data = "grunfeld"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec_fgls <- manual_section(res, "EX2_FGLS", "EX2_AR1")
  expect_manual_output_match(sec_fgls, "Cross-sectional time-series FGLS regression")
  expect_manual_output_match(sec_fgls, "Panels:\\s*heteroskedastic with cross-sectional correlation")
  expect_manual_output_match(sec_fgls, "Correlation:\\s*no autocorrelation")
  expect_manual_row_approx(sec_fgls, "Estimated covariances\\s*=\\s*", 55, tol = 1e-6)
  expect_manual_row_approx(sec_fgls, "Estimated autocorrelations\\s*=\\s*", 0, tol = 1e-6)
  expect_manual_row_approx(sec_fgls, "Estimated coefficients\\s*=\\s*", 3, tol = 1e-6)
  expect_manual_row_approx(sec_fgls, "Number of obs\\s*=\\s*", 200, tol = 1e-6)
  expect_manual_row_approx(sec_fgls, "Number of groups\\s*=\\s*", 10, tol = 1e-6)
  expect_manual_row_approx(sec_fgls, "Time periods\\s*=\\s*", 20, tol = 1e-6)
  expect_manual_row_approx(sec_fgls, "Wald chi2\\(2\\)\\s*=\\s*", 3738.07, tol = 1e-2)
  expect_manual_row_approx(sec_fgls, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_row_approx(
    sec_fgls, "^\\s*mvalue\\s*(?:[|│]\\s*)?",
    c(0.1127515, 0.0022364, 50.42, 0.000, 0.1083683, 0.1171347),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_fgls, "^\\s*kstock\\s*(?:[|│]\\s*)?",
    c(0.2231176, 0.0057363, 38.90, 0.000, 0.2118746, 0.2343605),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_fgls, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(-39.84382, 1.717563, -23.20, 0.000, -43.21018, -36.47746),
    tol = 1e-3
  )

  sec_ar1 <- manual_section(res, "EX2_AR1", "EX2_END")
  expect_manual_output_match(sec_ar1, "estimates of rho outside \\[-1,1\\] bounded to be in the range \\[-1,1\\]\\.")
  expect_manual_output_match(
    sec_ar1,
    "Prais-\\s*Winsten regression, correlated panels corrected standard errors \\(PCSEs\\)"
  )
  expect_manual_output_match(sec_ar1, "Panels:\\s*correlated \\(balanced\\)")
  expect_manual_output_match(sec_ar1, "Autocorrelation:\\s*common AR\\(1\\)")
  expect_manual_row_approx(sec_ar1, "Estimated covariances\\s*=\\s*", 55, tol = 1e-6)
  expect_manual_row_approx(sec_ar1, "Estimated autocorrelations\\s*=\\s*", 1, tol = 1e-6)
  expect_manual_row_approx(sec_ar1, "Estimated coefficients\\s*=\\s*", 3, tol = 1e-6)
  expect_manual_row_approx(sec_ar1, "R-squared\\s*=\\s*", 0.5468, tol = 1e-4)
  expect_manual_row_approx(sec_ar1, "Wald chi2\\(2\\)\\s*=\\s*", 93.71, tol = 1e-2)
  expect_manual_row_approx(sec_ar1, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_row_approx(
    sec_ar1, "^\\s*mvalue\\s*(?:[|│]\\s*)?",
    c(0.0950157, 0.0129934, 7.31, 0.000, 0.0695492, 0.1204822),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_ar1, "^\\s*kstock\\s*(?:[|│]\\s*)?",
    c(0.306005, 0.0603718, 5.07, 0.000, 0.1876784, 0.4243317),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_ar1, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(-39.12569, 30.50355, -1.28, 0.200, -98.91154, 20.66016),
    tol = 1e-3
  )
  expect_manual_row_approx(sec_ar1, "^\\s*rho\\s*(?:[|│]\\s*)?", 0.9059774, tol = 1e-4)

  expect_manual_num_approx(sec_ar1, "EX2_N", 200, tol = 1e-6)
  expect_manual_num_approx(sec_ar1, "EX2_NG", 10, tol = 1e-6)
  expect_manual_num_approx(sec_ar1, "EX2_NCF", 3, tol = 1e-6)
  expect_manual_num_approx(sec_ar1, "EX2_NCV", 55, tol = 1e-6)
  expect_manual_num_approx(sec_ar1, "EX2_NCR", 1, tol = 1e-6)
  expect_manual_num_approx(sec_ar1, "EX2_R2", 0.5468, tol = 1e-4)
  expect_manual_num_approx(sec_ar1, "EX2_CHI2", 93.71, tol = 1e-2)
  expect_manual_num_approx(sec_ar1, "EX2_P", 0.0000, tol = 1e-4)
  expect_manual_num_approx(sec_ar1, "EX2_RHO", 0.9059774, tol = 1e-4)
  expect_identical(manual_tag(sec_ar1, "EX2_CORR"), "ar1")
  expect_identical(manual_tag(sec_ar1, "EX2_RHOTYPE"), "regress")
})

test_that("xtpcse: manual example 3 panel-specific AR(1) with rhotype(tscorr)", {
  res <- run_manual_example(
    c(
      'use "grunfeld.dta", clear',
      "xtset company year, yearly",
      'display "EX3_PSAR1"',
      "xtpcse invest mvalue kstock, correlation(psar1) rhotype(tscorr)",
      'display "EX3_NCV=" e(n_cv)',
      'display "EX3_NCR=" e(n_cr)',
      'display "EX3_R2=" e(r2)',
      'display "EX3_CHI2=" e(chi2)',
      'display "EX3_P=" e(p)',
      'display "EX3_CORR=" e(corr)',
      'display "EX3_RHOTYPE=" e(rhotype)',
      "matrix R = e(rhomat)",
      'display "EX3_RHO1=" R[1,1]',
      'display "EX3_RHO6=" R[1,6]',
      'display "EX3_RHO10=" R[1,10]',
      'display "EX3_END"'
    ),
    data = "grunfeld"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "EX3_PSAR1", "EX3_END")
  expect_manual_output_match(
    sec,
    "Prais-\\s*Winsten regression, correlated panels corrected standard errors \\(PCSEs\\)"
  )
  expect_manual_output_match(sec, "Panels:\\s*correlated \\(balanced\\)")
  expect_manual_output_match(sec, "Autocorrelation:\\s*panel-specific AR\\(1\\)")
  expect_manual_row_approx(sec, "Estimated covariances\\s*=\\s*", 55, tol = 1e-6)
  expect_manual_row_approx(sec, "Estimated autocorrelations\\s*=\\s*", 10, tol = 1e-6)
  expect_manual_row_approx(sec, "Estimated coefficients\\s*=\\s*", 3, tol = 1e-6)
  expect_manual_row_approx(sec, "R-squared\\s*=\\s*", 0.8670, tol = 1e-4)
  expect_manual_row_approx(sec, "Wald chi2\\(2\\)\\s*=\\s*", 444.53, tol = 1e-2)
  expect_manual_row_approx(sec, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_row_approx(
    sec, "^\\s*mvalue\\s*(?:[|│]\\s*)?",
    c(0.1052613, 0.0086018, 12.24, 0.000, 0.0884021, 0.1221205),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*kstock\\s*(?:[|│]\\s*)?",
    c(0.3386743, 0.0367568, 9.21, 0.000, 0.2666322, 0.4107163),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(-58.18714, 12.63687, -4.60, 0.000, -82.95496, -33.41933),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*rhos\\s*=\\s*",
    c(0.5135627, 0.87017, 0.9023497, 0.63368, 0.8571502),
    tol = 1e-4
  )

  expect_manual_num_approx(sec, "EX3_NCV", 55, tol = 1e-6)
  expect_manual_num_approx(sec, "EX3_NCR", 10, tol = 1e-6)
  expect_manual_num_approx(sec, "EX3_R2", 0.8670, tol = 1e-4)
  expect_manual_num_approx(sec, "EX3_CHI2", 444.53, tol = 1e-2)
  expect_manual_num_approx(sec, "EX3_P", 0.0000, tol = 1e-4)
  expect_manual_num_approx(sec, "EX3_RHO1", 0.5135627, tol = 1e-4)
  # Empirically verified in R on grunfeld.dta under rhotype(tscorr):
  # company 6 (printed after "..." in Stata's 6-element summary line) is 0.8752707,
  # while company 10 (R[1,10]) is 0.9472990.
  expect_manual_num_approx(sec, "EX3_RHO6", 0.8752707, tol = 1e-4)
  expect_manual_num_approx(sec, "EX3_RHO10", 0.9472990, tol = 1e-4)
  expect_identical(manual_tag(sec, "EX3_CORR"), "psar1")
  expect_identical(manual_tag(sec, "EX3_RHOTYPE"), "tscorr")
})

test_that("xtpcse: manual example 4 heteroskedasticity only with common AR(1)", {
  res <- run_manual_example(
    c(
      'use "grunfeld.dta", clear',
      "xtset company year, yearly",
      'display "EX4_HET"',
      "xtpcse invest mvalue kstock, correlation(ar1) hetonly",
      'display "EX4_NCV=" e(n_cv)',
      'display "EX4_NCR=" e(n_cr)',
      'display "EX4_R2=" e(r2)',
      'display "EX4_CHI2=" e(chi2)',
      'display "EX4_P=" e(p)',
      'display "EX4_RHO=" e(rho)',
      'display "EX4_PANELS=" e(panels)',
      'display "EX4_CORR=" e(corr)',
      'display "EX4_END"'
    ),
    data = "grunfeld"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "EX4_HET", "EX4_END")
  expect_manual_output_match(sec, "estimates of rho outside \\[-1,1\\] bounded to be in the range \\[-1,1\\]\\.")
  expect_manual_output_match(
    sec,
    "Prais-\\s*Winsten regression, heteroskedastic panels corrected standard errors"
  )
  expect_manual_output_match(sec, "Panels:\\s*heteroskedastic \\(balanced\\)")
  expect_manual_output_match(sec, "Autocorrelation:\\s*common AR\\(1\\)")
  expect_manual_row_approx(sec, "Estimated covariances\\s*=\\s*", 10, tol = 1e-6)
  expect_manual_row_approx(sec, "Estimated autocorrelations\\s*=\\s*", 1, tol = 1e-6)
  expect_manual_row_approx(sec, "Estimated coefficients\\s*=\\s*", 3, tol = 1e-6)
  expect_manual_row_approx(sec, "R-squared\\s*=\\s*", 0.5468, tol = 1e-4)
  expect_manual_row_approx(sec, "Wald chi2\\(2\\)\\s*=\\s*", 91.72, tol = 1e-2)
  expect_manual_row_approx(sec, "Prob > chi2\\s*=\\s*", 0.0000, tol = 1e-4)
  expect_manual_output_match(sec, "Het-corrected")
  expect_manual_row_approx(
    sec, "^\\s*mvalue\\s*(?:[|│]\\s*)?",
    c(0.0950157, 0.0130872, 7.26, 0.000, 0.0693653, 0.1206661),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*kstock\\s*(?:[|│]\\s*)?",
    c(0.306005, 0.061432, 4.98, 0.000, 0.1856006, 0.4264095),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec, "^\\s*_cons\\s*(?:[|│]\\s*)?",
    c(-39.12569, 26.16935, -1.50, 0.135, -90.41666, 12.16529),
    tol = 1e-3
  )
  expect_manual_row_approx(sec, "^\\s*rho\\s*(?:[|│]\\s*)?", 0.9059774, tol = 1e-4)

  expect_manual_num_approx(sec, "EX4_NCV", 10, tol = 1e-6)
  expect_manual_num_approx(sec, "EX4_NCR", 1, tol = 1e-6)
  expect_manual_num_approx(sec, "EX4_R2", 0.5468, tol = 1e-4)
  expect_manual_num_approx(sec, "EX4_CHI2", 91.72, tol = 1e-2)
  expect_manual_num_approx(sec, "EX4_P", 0.0000, tol = 1e-4)
  expect_manual_num_approx(sec, "EX4_RHO", 0.9059774, tol = 1e-4)
  expect_identical(manual_tag(sec, "EX4_PANELS"), "heteroskedastic")
  expect_identical(manual_tag(sec, "EX4_CORR"), "ar1")
})
