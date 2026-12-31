# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtrc postestimation
# https://www.stata.com/manuals/xtxtrcpostestimation.pdf
#
# This manual entry has no numbered worked examples; tests exercise the
# documented predict (xb, stdp, group(group)), margins (xb; stdp and group()
# disallowed), estat (summarize, vce), test, lincom, and estimates subcommands
# on invest2.dta after the Example 1 model from [XT] xtrc.

test_that("xtrc postestimation: predict xb, stdp, and group()", {
  res <- run_manual_example(
    c(
      'use "invest2.dta", clear',
      "xtrc invest market stock",
      "predict xb_def",
      "predict xb_hat, xb",
      "predict se_xb, stdp",
      "predict g1_hat, group(1)",
      "gen double xb_diff = abs(xb_def - xb_hat)",
      "gen double xb_manual = _b[_cons] + _b[market]*market + _b[stock]*stock",
      "gen double xb_err = abs(xb_hat - xb_manual)",
      "gen double g1_diff = abs(g1_hat - xb_hat)",
      "quietly summarize xb_diff",
      'display "PE_DIFF_MAX=" r(max)',
      "quietly summarize xb_err",
      'display "PE_ERR_MAX=" r(max)',
      "quietly summarize xb_hat",
      'display "PE_XB_N=" r(N)',
      "quietly summarize se_xb",
      'display "PE_STDP_N=" r(N)',
      'display "PE_STDP_MIN=" r(min)',
      'display "PE_STDP_MAX=" r(max)',
      "quietly summarize g1_hat",
      'display "PE_G1_N=" r(N)',
      "quietly summarize g1_diff",
      'display "PE_G1_DIFF_MAX=" r(max)'
    ),
    data = "invest2"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "PE_DIFF_MAX", 0, tol = 1e-10)
  expect_manual_num_approx(res, "PE_ERR_MAX", 0, tol = 1e-10)
  expect_manual_num_approx(res, "PE_XB_N", 100, tol = 1e-6)
  expect_manual_num_approx(res, "PE_STDP_N", 100, tol = 1e-6)
  expect_gt(manual_num(res, "PE_STDP_MIN"), 0)
  expect_true(is.finite(manual_num(res, "PE_STDP_MAX")))
  expect_manual_num_approx(res, "PE_G1_N", 100, tol = 1e-6)
  expect_gt(manual_num(res, "PE_G1_DIFF_MAX"), 0)
})

test_that("xtrc postestimation: estat summarize, estat vce, margins, test, lincom, and estimates", {
  res <- run_manual_example(
    c(
      'use "invest2.dta", clear',
      "xtrc invest market stock",
      "estimates store rc_base",
      'display "PE_SUM"',
      "estat summarize",
      'display "PE_VCE"',
      "estat vce",
      "matrix V = e(V)",
      'display "PE_SE_MKT=" sqrt(V[1,1])',
      'display "PE_SE_STK=" sqrt(V[2,2])',
      'display "PE_SE_C=" sqrt(V[3,3])',
      'display "PE_MARGINS"',
      "margins",
      'display "PE_MARGINS_N=" r(N)',
      'display "PE_DYDX"',
      "margins, dydx(*)",
      'display "PE_MARGINS_BAD"',
      "capture noisily margins, predict(stdp)",
      'display "PE_MARGINS_STDP_RC=" _rc',
      "capture noisily margins, predict(group(1))",
      'display "PE_MARGINS_GRP_RC=" _rc',
      'display "PE_TEST"',
      "test market stock",
      'display "PE_TEST_CHI2=" r(chi2)',
      'display "PE_TEST_DF=" r(df)',
      'display "PE_TEST_P=" r(p)',
      'display "PE_LINCOM"',
      "lincom market + stock",
      'display "PE_LC_EST=" r(estimate)',
      'display "PE_LC_SE=" r(se)',
      'display "PE_EST"',
      "xtrc invest market stock, noconstant",
      "estimates store rc_nc",
      "estimates dir",
      "estimates restore rc_base",
      'display "PE_REST_CHI2=" e(chi2)',
      'display "PE_REST_CHI2C=" e(chi2_c)',
      'display "PE_END"'
    ),
    data = "invest2"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec_sum <- manual_section(res, "PE_SUM", "PE_VCE")
  expect_manual_output_match(sec_sum, "Estimation sample\\s+xtrc")
  expect_manual_output_match(sec_sum, "\\binvest\\b")
  expect_manual_output_match(sec_sum, "\\bmarket\\b")
  expect_manual_output_match(sec_sum, "\\bstock\\b")

  sec_vce <- manual_section(res, "PE_VCE", "PE_MARGINS")
  expect_manual_output_match(sec_vce, "Covariance matrix of coefficients of xtrc model")
  expect_manual_num_approx(sec_vce, "PE_SE_MKT", 0.0250829, tol = 1e-4)
  expect_manual_num_approx(sec_vce, "PE_SE_STK", 0.0677899, tol = 1e-4)
  expect_manual_num_approx(sec_vce, "PE_SE_C", 34.55547, tol = 1e-3)

  sec_m <- manual_section(res, "PE_MARGINS", "PE_DYDX")
  expect_manual_output_match(sec_m, "Predictive margins")
  expect_manual_row_approx(sec_m, "Number of obs\\s*=\\s*", 100, tol = 1e-6)
  expect_manual_num_approx(sec_m, "PE_MARGINS_N", 100, tol = 1e-6)

  sec_dy <- manual_section(res, "PE_DYDX", "PE_MARGINS_BAD")
  expect_manual_output_match(sec_dy, "Average marginal effects")
  expect_manual_row_approx(
    sec_dy, "^\\s*market\\s*(?:[|│]\\s*)?",
    c(0.0807646, 0.0250829, 3.22, 0.001, 0.0316031, 0.1299261),
    tol = 1e-3
  )
  expect_manual_row_approx(
    sec_dy, "^\\s*stock\\s*(?:[|│]\\s*)?",
    c(0.2839885, 0.0677899, 4.19, 0.000, 0.1511229, 0.4168542),
    tol = 1e-3
  )

  sec_bad <- manual_section(res, "PE_MARGINS_BAD", "PE_TEST")
  expect_true(manual_num(sec_bad, "PE_MARGINS_STDP_RC") != 0)
  expect_true(manual_num(sec_bad, "PE_MARGINS_GRP_RC") != 0)

  sec_t <- manual_section(res, "PE_TEST", "PE_LINCOM")
  expect_manual_num_approx(sec_t, "PE_TEST_CHI2", 17.55, tol = 1e-2)
  expect_manual_num_approx(sec_t, "PE_TEST_DF", 2, tol = 1e-6)
  expect_manual_num_approx(sec_t, "PE_TEST_P", 0.0002, tol = 1e-4)

  sec_lc <- manual_section(res, "PE_LINCOM", "PE_EST")
  expect_manual_num_approx(sec_lc, "PE_LC_EST", 0.0807646 + 0.2839885, tol = 1e-4)
  expect_gt(manual_num(sec_lc, "PE_LC_SE"), 0)

  sec_est <- manual_section(res, "PE_EST", "PE_END")
  expect_manual_output_match(sec_est, "\\brc_base\\b")
  expect_manual_output_match(sec_est, "\\brc_nc\\b")
  expect_manual_num_approx(sec_est, "PE_REST_CHI2", 17.55, tol = 1e-2)
  expect_manual_num_approx(sec_est, "PE_REST_CHI2C", 603.99, tol = 1e-2)
})
