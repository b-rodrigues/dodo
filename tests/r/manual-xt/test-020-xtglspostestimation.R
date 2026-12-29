# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtgls postestimation
# https://www.stata.com/manuals/xtxtglspostestimation.pdf
#
# This entry has no numbered worked examples. Tests exercise the documented
# postestimation commands on invest2.dta:
#   - `predict`: `xb` (default) and `stdp`
#   - `margins`: `xb` (default); `stdp` disallowed
#   - `estat ic` and `lrtest`: available only when `igls` and `corr(independent)`
#     were specified at estimation (footnote *)
#   - `estat summarize`, `estat vce`, `estimates`, `test`, and `lincom`.

test_that("xtgls postestimation: predict, margins, estat, lrtest, test, lincom (igls)", {
  res <- run_manual_example(
    c(
      'use "invest2.dta", clear',
      "xtgls invest market stock, panels(correlated) igls",
      "estimates store gls_corr",
      "predict xb_def",
      "predict xb_exp, xb",
      "predict se_xb, stdp",
      "gen double d_xb = abs(xb_def - xb_exp)",
      "gen double d_formula = abs(xb_def - (_b[market]*market + _b[stock]*stock + _b[_cons]))",
      "quietly summarize d_xb",
      'display "MAX_D_XB=" r(max)',
      "quietly summarize d_formula",
      'display "MAX_D_FORMULA=" r(max)',
      "quietly summarize se_xb",
      'display "MIN_SE_XB=" r(min)',
      "quietly summarize xb_def",
      "scalar mean_xb = r(mean)",
      "margins",
      "matrix M0 = r(b)",
      'display "MARGINS_MEAN_DIFF=" abs(M0[1,1] - mean_xb)',
      "margins, dydx(*)",
      "matrix MD = r(b)",
      'display "DYDX_MARKET_DIFF=" abs(MD[1,1] - _b[market])',
      'display "DYDX_STOCK_DIFF=" abs(MD[1,2] - _b[stock])',
      "margins, at(market=(1000 2000))",
      "estat summarize",
      "estat vce",
      'display "IC_START"',
      "estat ic",
      'display "IC_END"',
      "matrix S = r(S)",
      'display "IC_N=" S[1,1]',
      'display "IC_LL=" S[1,3]',
      "test market stock",
      'display "TEST_DF=" r(df)',
      'display "TEST_CHI2=" r(chi2)',
      "lincom market + stock",
      'display "LINCOM_EST=" r(estimate)',
      "xtgls invest market stock, panels(hetero) igls",
      "estimates store gls_het",
      "lrtest gls_corr gls_het",
      'display "LRTEST_CHI2=" r(chi2)',
      'display "LRTEST_DF=" r(df)',
      "estimates table gls_corr gls_het"
    ),
    data = "invest2"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "MAX_D_XB", 0, tol = 1e-10)
  expect_manual_num_approx(res, "MAX_D_FORMULA", 0, tol = 1e-8)
  expect_gt(manual_num(res, "MIN_SE_XB"), 0)
  expect_manual_num_approx(res, "MARGINS_MEAN_DIFF", 0, tol = 1e-6)
  expect_manual_num_approx(res, "DYDX_MARKET_DIFF", 0, tol = 1e-6)
  expect_manual_num_approx(res, "DYDX_STOCK_DIFF", 0, tol = 1e-6)

  ic <- manual_section(res, "IC_START", "IC_END")
  expect_manual_output_match(ic, "Akaike's information criterion")
  expect_manual_num_approx(res, "IC_N", 100, tol = 0)
  expect_manual_num_approx(res, "IC_LL", -515.4222, tol = 1e-2)

  # Joint Wald test of all slopes reproduces the header Wald chi2(2) = 558.51
  expect_manual_num_approx(res, "TEST_DF", 2, tol = 0)
  expect_manual_num_approx(res, "TEST_CHI2", 558.51, tol = 1e-2)
  expect_manual_num_approx(res, "LINCOM_EST", 0.023631 + 0.1709472, tol = 1e-4)

  expect_gt(manual_num(res, "LRTEST_CHI2"), 0)
  expect_gt(manual_num(res, "LRTEST_DF"), 0)
  expect_manual_output_match(res, "gls_corr")
  expect_manual_output_match(res, "gls_het")
})

test_that("xtgls postestimation: restrictions on estat ic and margins predict(stdp) for AR(1) two-step", {
  res <- run_manual_example(
    c(
      'use "invest2.dta", clear',
      "xtgls invest market stock, panels(hetero) corr(ar1)",
      "estimates store gls_ar1",
      "predict xb_ar1",
      "predict se_ar1, stdp",
      "quietly summarize se_ar1",
      'display "AR1_MIN_SE=" r(min)',
      "estat summarize",
      "estat vce",
      "test market stock",
      'display "AR1_TEST_DF=" r(df)',
      'display "AR1_TEST_CHI2=" r(chi2)',
      "lincom market + stock",
      'display "AR1_LINCOM_EST=" r(estimate)',
      "capture estat ic",
      'display "AR1_IC_RC=" _rc',
      "capture margins, predict(stdp)",
      'display "AR1_MARGINS_STDP_RC=" _rc'
    ),
    data = "invest2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_gt(manual_num(res, "AR1_MIN_SE"), 0)
  expect_manual_num_approx(res, "AR1_TEST_DF", 2, tol = 0)
  expect_manual_num_approx(res, "AR1_TEST_CHI2", 119.69, tol = 1e-2)
  expect_manual_num_approx(res, "AR1_LINCOM_EST", 0.0744315 + 0.2874294, tol = 1e-4)
  expect_true(manual_num(res, "AR1_IC_RC") != 0,
              info = "estat ic is documented as available only with igls and corr(independent)")
  expect_true(manual_num(res, "AR1_MARGINS_STDP_RC") != 0,
              info = "predict(stdp) is documented as not allowed with margins")
})
