# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtpcse postestimation
# https://www.stata.com/manuals/xtxtpcsepostestimation.pdf
#
# This manual entry has no numbered worked examples; tests exercise the
# documented predict (xb, stdp), margins (xb; stdp disallowed), estat
# (summarize, vce), test, lincom, and estimates subcommands on grunfeld.dta
# after the Example 1 model from [XT] xtpcse.

test_that("xtpcse postestimation: predict xb and stdp", {
  res <- run_manual_example(
    c(
      'use "grunfeld.dta", clear',
      "xtset company year, yearly",
      "xtpcse invest mvalue kstock",
      "predict xb_def",
      "predict xb_hat, xb",
      "predict se_xb, stdp",
      "gen double xb_diff = abs(xb_def - xb_hat)",
      "gen double xb_manual = _b[_cons] + _b[mvalue]*mvalue + _b[kstock]*kstock",
      "gen double xb_err = abs(xb_hat - xb_manual)",
      "quietly summarize xb_diff",
      'display "PE_DIFF_MAX=" r(max)',
      "quietly summarize xb_err",
      'display "PE_ERR_MAX=" r(max)',
      "quietly summarize invest if e(sample)",
      'display "PE_Y_MEAN=" r(mean)',
      "quietly summarize xb_hat if e(sample)",
      'display "PE_XB_N=" r(N)',
      'display "PE_XB_MEAN=" r(mean)',
      "quietly summarize se_xb if e(sample)",
      'display "PE_STDP_N=" r(N)',
      'display "PE_STDP_MIN=" r(min)',
      'display "PE_STDP_MAX=" r(max)'
    ),
    data = "grunfeld"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "PE_DIFF_MAX", 0, tol = 1e-10)
  expect_manual_num_approx(res, "PE_ERR_MAX", 0, tol = 1e-10)
  expect_manual_num_approx(res, "PE_XB_N", 200, tol = 1e-6)
  expect_manual_num_approx(res, "PE_STDP_N", 200, tol = 1e-6)
  expect_equal(manual_num(res, "PE_XB_MEAN"), manual_num(res, "PE_Y_MEAN"), tolerance = 1e-6)
  expect_gt(manual_num(res, "PE_STDP_MIN"), 0)
  expect_true(is.finite(manual_num(res, "PE_STDP_MAX")))
})

test_that("xtpcse postestimation: estat summarize, estat vce, margins, test, lincom, and estimates", {
  res <- run_manual_example(
    c(
      'use "grunfeld.dta", clear',
      "xtset company year, yearly",
      "xtpcse invest mvalue kstock",
      "estimates store pcse_ols",
      'display "PE_SUM"',
      "estat summarize",
      'display "PE_VCE"',
      "estat vce",
      "matrix V = e(V)",
      'display "PE_SE_MV=" sqrt(V[1,1])',
      'display "PE_SE_KS=" sqrt(V[2,2])',
      'display "PE_SE_C=" sqrt(V[3,3])',
      'display "PE_MARGINS"',
      "margins",
      'display "PE_MARGINS_N=" r(N)',
      'display "PE_DYDX"',
      "margins, dydx(*)",
      'display "PE_MARGINS_STDP"',
      "capture noisily margins, predict(stdp)",
      'display "PE_MARGINS_STDP_RC=" _rc',
      'display "PE_TEST"',
      "test mvalue kstock",
      'display "PE_TEST_CHI2=" r(chi2)',
      'display "PE_TEST_DF=" r(df)',
      'display "PE_TEST_P=" r(p)',
      'display "PE_LINCOM"',
      "lincom mvalue + kstock",
      'display "PE_LC_EST=" r(estimate)',
      'display "PE_LC_SE=" r(se)',
      'display "PE_EST"',
      "xtpcse invest mvalue kstock, correlation(ar1)",
      "estimates store pcse_ar1",
      "estimates dir",
      "estimates restore pcse_ols",
      'display "PE_REST_CHI2=" e(chi2)',
      'display "PE_REST_CORR=" e(corr)',
      'display "PE_END"'
    ),
    data = "grunfeld"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec_sum <- manual_section(res, "PE_SUM", "PE_VCE")
  expect_manual_output_match(sec_sum, "Estimation sample\\s+xtpcse")
  expect_manual_output_match(sec_sum, "\\binvest\\b")
  expect_manual_output_match(sec_sum, "\\bmvalue\\b")
  expect_manual_output_match(sec_sum, "\\bkstock\\b")

  sec_vce <- manual_section(res, "PE_VCE", "PE_MARGINS")
  expect_manual_output_match(sec_vce, "Covariance matrix of coefficients of xtpcse model")
  expect_manual_num_approx(sec_vce, "PE_SE_MV", 0.0072124, tol = 1e-4)
  expect_manual_num_approx(sec_vce, "PE_SE_KS", 0.0278862, tol = 1e-4)
  expect_manual_num_approx(sec_vce, "PE_SE_C", 6.780965, tol = 1e-3)

  sec_m <- manual_section(res, "PE_MARGINS", "PE_DYDX")
  expect_manual_output_match(sec_m, "Predictive margins")
  expect_manual_row_approx(sec_m, "Number of obs\\s*=\\s*", 200, tol = 1e-6)
  expect_manual_num_approx(sec_m, "PE_MARGINS_N", 200, tol = 1e-6)

  sec_dy <- manual_section(res, "PE_DYDX", "PE_MARGINS_STDP")
  expect_manual_output_match(sec_dy, "Average marginal effects")
  expect_manual_row_approx(
    sec_dy, "^\\s*mvalue\\s*(?:[|│]\\s*)?",
    c(0.1155622, 0.0072124, 16.02, 0.000, 0.101426, 0.1296983),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_dy, "^\\s*kstock\\s*(?:[|│]\\s*)?",
    c(0.2306785, 0.0278862, 8.27, 0.000, 0.1760225, 0.2853345),
    tol = 1e-3
  )

  sec_bad <- manual_section(res, "PE_MARGINS_STDP", "PE_TEST")
  expect_true(manual_num(sec_bad, "PE_MARGINS_STDP_RC") != 0)

  sec_t <- manual_section(res, "PE_TEST", "PE_LINCOM")
  expect_manual_num_approx(sec_t, "PE_TEST_CHI2", 637.41, tol = 1e-2)
  expect_manual_num_approx(sec_t, "PE_TEST_DF", 2, tol = 1e-6)
  expect_manual_num_approx(sec_t, "PE_TEST_P", 0.0000, tol = 1e-4)

  sec_lc <- manual_section(res, "PE_LINCOM", "PE_EST")
  expect_manual_num_approx(sec_lc, "PE_LC_EST", 0.1155622 + 0.2306785, tol = 1e-4)
  expect_gt(manual_num(sec_lc, "PE_LC_SE"), 0)

  sec_est <- manual_section(res, "PE_EST", "PE_END")
  expect_manual_output_match(sec_est, "\\bpcse_ols\\b")
  expect_manual_output_match(sec_est, "\\bpcse_ar1\\b")
  expect_manual_num_approx(sec_est, "PE_REST_CHI2", 637.41, tol = 1e-2)
  expect_identical(manual_tag(sec_est, "PE_REST_CORR"), "independent")
})
