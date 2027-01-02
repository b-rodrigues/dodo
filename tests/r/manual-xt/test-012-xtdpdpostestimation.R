# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtdpd postestimation
# https://www.stata.com/manuals/xtxtdpdpostestimation.pdf
#
# No numbered worked examples appear in this entry; tests exercise the
# documented estat sargan (reproducing the four statistics from [XT] xtdpd
# example 5 plus the vce(robust) restriction), estat abond (including
# artests(#) refit and the one-step system vce(robust) restriction), predict
# (xb, e, stdp, difference, and invalid stdp+difference), margins (xb default
# and restrictions on e/stdp), test, lincom, estat summarize, estat vce, and
# estimates on abdata.

test_that("xtdpd postestimation: estat sargan and estat abond rules and artests()", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "AB_GMM_START"',
      "xtdpd L(0/2).n L(0/1).w L(0/2).(k ys) yr1980-yr1984 year, noconstant div(L(0/1).w L(0/2).(k ys) yr1980-yr1984 year) dgmmiv(n)",
      'display "AB_SARGAN_START"',
      "estat sargan",
      'display "AB_ABOND2_START"',
      "estat abond",
      'display "AB_ABOND3_START"',
      "estat abond, artests(3)",
      'display "MA1D_START"',
      "xtdpd L(0/1).n L(0/2).(w k) yr1980-yr1984 year, div(L(0/1).(w k) yr1980-yr1984 year) dgmmiv(n, lag(3 .)) hascons",
      "estat sargan",
      'display "SYS1_GMM_START"',
      "xtdpd L(0/1).n L(0/2).(w k) yr1980-yr1984 year, div(L(0/1).(w k) yr1980-yr1984 year) dgmmiv(n) lgmmiv(n) hascons",
      "estat sargan",
      'display "SYS1_GMM_ABOND_START"',
      "capture noisily estat abond",
      'display "SYS1_GMM_ABOND_RC=" _rc',
      'display "SYS1_MA1_START"',
      "xtdpd L(0/1).n L(0/2).(w k) yr1980-yr1984 year, div(L(0/1).(w k) yr1980-yr1984 year) dgmmiv(n, lag(3 .)) lgmmiv(n, lag(2)) hascons",
      "estat sargan",
      'display "SYS1_ROB_START"',
      "xtdpd L(0/1).n L(0/2).(w k) yr1980-yr1984 year, div(L(0/1).(w k) yr1980-yr1984 year) dgmmiv(n) lgmmiv(n) hascons vce(robust)",
      "capture noisily estat sargan",
      'display "SYS1_ROB_ABOND_START"',
      "estat abond",
      'display "POST_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  sg <- manual_section(res, "AB_SARGAN_START", "AB_ABOND2_START")
  expect_manual_output_match(sg, "chi2\\(25\\)\\s*=\\s*65\\.81806")
  expect_manual_output_match(sg, "Prob > chi2\\s*=\\s*0\\.0000")

  a2 <- manual_section(res, "AB_ABOND2_START", "AB_ABOND3_START")
  expect_manual_row_approx(a2, "^\\s*1\\s*[|│]?", c(-3.9394, 0.0001), tol = c(1e-3, 1e-4), label = "abond 1")
  expect_manual_row_approx(a2, "^\\s*2\\s*[|│]?", c(-.54239, 0.5876), tol = c(1e-3, 1e-4), label = "abond 2")

  a3 <- manual_section(res, "AB_ABOND3_START", "MA1D_START")
  expect_manual_row_approx(a3, "^\\s*1\\s*[|│]?", c(-3.9394, 0.0001), tol = c(1e-3, 1e-4), label = "abond3 1")
  expect_manual_row_approx(a3, "^\\s*2\\s*[|│]?", c(-.54239, 0.5876), tol = c(1e-3, 1e-4), label = "abond3 2")
  expect_manual_output_match(a3, "^\\s*3\\s*[|│]?\\s+-?\\d*\\.\\d+\\s+0?\\.\\d+")

  s_ma1d <- manual_section(res, "MA1D_START", "SYS1_GMM_START")
  expect_manual_output_match(s_ma1d, "chi2\\(18\\)\\s*=\\s*20\\.80081")
  expect_manual_output_match(s_ma1d, "Prob > chi2\\s*=\\s*0\\.2896")

  s_sys <- manual_section(res, "SYS1_GMM_START", "SYS1_GMM_ABOND_START")
  expect_manual_output_match(s_sys, "chi2\\(31\\)\\s*=\\s*59\\.22907")
  expect_manual_output_match(s_sys, "Prob > chi2\\s*=\\s*0\\.0017")

  # One-step system estimator requires vce(robust) for estat abond.
  expect_true(is.finite(manual_num(res, "SYS1_GMM_ABOND_RC")) && manual_num(res, "SYS1_GMM_ABOND_RC") != 0)

  s_sys_ma1 <- manual_section(res, "SYS1_MA1_START", "SYS1_ROB_START")
  expect_manual_output_match(s_sys_ma1, "chi2\\(24\\)\\s*=\\s*27\\.22585")
  expect_manual_output_match(s_sys_ma1, "Prob > chi2\\s*=\\s*0\\.2940")

  # Anchor at start of line so the estimation header's "Wald chi2(13) =" is not matched.
  s_rob <- manual_section(res, "SYS1_ROB_START", "SYS1_ROB_ABOND_START")
  expect_manual_output_no_match(s_rob, "^\\s*chi2\\(\\d+\\)\\s*=")

  a_rob <- manual_section(res, "SYS1_ROB_ABOND_START", "POST_END")
  expect_manual_output_match(a_rob, "^\\s*1\\s*[|│]?\\s+-?\\d+\\.\\d+\\s+0?\\.\\d+")
  expect_manual_output_match(a_rob, "^\\s*2\\s*[|│]?\\s+-?\\d+\\.\\d+\\s+0?\\.\\d+")
})

test_that("xtdpd postestimation: predict xb, e, stdp, and difference options", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      "xtdpd L(0/2).n L(0/1).w L(0/2).(k ys) yr1980-yr1984 year, noconstant div(L(0/1).w L(0/2).(k ys) yr1980-yr1984 year) dgmmiv(n)",
      "predict double p_def",
      "predict double p_xb, xb",
      "predict double p_e, e",
      "predict double p_stdp, stdp",
      "predict double p_dxb, xb difference",
      "predict double p_de, e difference",
      "capture noisily predict double p_bad, stdp difference",
      'display "BAD_RC=" _rc',
      "gen byte es = e(sample)",
      "quietly count if es == 1",
      'display "ES_N=" r(N)',
      "quietly count if !missing(p_dxb)",
      'display "DXB_N=" r(N)',
      "gen double diff_def = abs(p_def - p_xb)",
      "quietly summarize diff_def",
      'display "DIFF_DEF_MAX=" r(max)',
      "gen double diff_e = abs(p_e - (n - p_xb))",
      "quietly summarize diff_e",
      'display "DIFF_E_MAX=" r(max)',
      "gen double diff_dxb = abs(p_dxb - D.p_xb)",
      "quietly summarize diff_dxb",
      'display "DIFF_DXB_MAX=" r(max)',
      "gen double diff_de = abs(p_de - (D.n - p_dxb))",
      "quietly summarize diff_de",
      'display "DIFF_DE_MAX=" r(max)',
      "quietly summarize p_stdp",
      'display "STDP_MIN=" r(min)',
      'display "STDP_MAX=" r(max)'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_true(is.finite(manual_num(res, "BAD_RC")) && manual_num(res, "BAD_RC") != 0)
  expect_manual_num_approx(res, "ES_N", 611, tol = 1e-6)
  expect_manual_num_approx(res, "DXB_N", 611, tol = 1e-6)
  expect_manual_num_approx(res, "DIFF_DEF_MAX", 0, tol = 1e-10)
  expect_manual_num_approx(res, "DIFF_E_MAX", 0, tol = 1e-10)
  expect_manual_num_approx(res, "DIFF_DXB_MAX", 0, tol = 1e-10)
  expect_manual_num_approx(res, "DIFF_DE_MAX", 0, tol = 1e-10)
  expect_true(manual_num(res, "STDP_MIN") > 0 && is.finite(manual_num(res, "STDP_MAX")))
})

test_that("xtdpd postestimation: margins, test, lincom, estat summarize/vce, and estimates", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      "xtdpd L(0/2).n L(0/1).w L(0/2).(k ys) yr1980-yr1984 year, noconstant div(L(0/1).w L(0/2).(k ys) yr1980-yr1984 year) dgmmiv(n)",
      "estimates store dpd_gmm",
      "xtdpd L(0/2).n L(0/1).w L(0/2).(k ys) yr1980-yr1984 year, noconstant div(L(0/1).w L(0/2).(k ys) yr1980-yr1984 year) dgmmiv(n) vce(robust)",
      "estimates store dpd_rob",
      'display "TEST_START"',
      "test l.n l2.n w l.w k l.k l2.k ys l.ys l2.ys",
      'display "TEST_CHI2=" r(chi2)',
      "lincom w + l.w",
      'display "LINCOM_EST=" r(estimate)',
      'display "LINCOM_SE=" r(se)',
      'display "MARGINS_START"',
      "margins",
      'display "MARGINS_XB_START"',
      "margins, predict(xb)",
      "capture noisily margins, predict(e)",
      'display "MARGINS_E_RC=" _rc',
      "capture noisily margins, predict(stdp)",
      'display "MARGINS_STDP_RC=" _rc',
      'display "ESUM_START"',
      "estat summarize",
      'display "EVCE_START"',
      "estat vce",
      'display "EST_START"',
      "estimates table dpd_gmm dpd_rob",
      "estimates restore dpd_rob",
      'display "RESTORED_CMD=" e(cmd)',
      'display "RESTORED_CHI2=" e(chi2)',
      'display "ALL_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  st <- manual_section(res, "TEST_START", "MARGINS_START")
  expect_manual_output_match(st, "chi2\\(\\s*10\\)\\s*=\\s*408\\.29")
  expect_manual_output_match(st, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_num_approx(res, "TEST_CHI2", 408.29, tol = 1e-2)
  expect_manual_num_approx(res, "LINCOM_EST", -0.6078208 + 0.3926237, tol = 1e-4)
  expect_true(is.finite(manual_num(res, "LINCOM_SE")) && manual_num(res, "LINCOM_SE") > 0)

  m1 <- manual_section(res, "MARGINS_START", "MARGINS_XB_START")
  m2 <- manual_section(res, "MARGINS_XB_START", "ESUM_START")
  expect_manual_output_match(m1, "_cons\\s*[|│]?\\s+-?\\d+\\.\\d+")
  expect_manual_output_match(m2, "_cons\\s*[|│]?\\s+-?\\d+\\.\\d+")
  expect_true(is.finite(manual_num(res, "MARGINS_E_RC")) && manual_num(res, "MARGINS_E_RC") != 0)
  expect_true(is.finite(manual_num(res, "MARGINS_STDP_RC")) && manual_num(res, "MARGINS_STDP_RC") != 0)

  expect_manual_output_match(manual_section(res, "ESUM_START", "EVCE_START"), "\\bn\\b")
  expect_manual_output_match(manual_section(res, "EVCE_START", "EST_START"), "Covariance matrix of coefficients")
  etab <- manual_section(res, "EST_START", "ALL_END")
  expect_manual_output_match(etab, "dpd_gmm")
  expect_manual_output_match(etab, "dpd_rob")
  expect_identical(manual_tag(res, "RESTORED_CMD"), "xtdpd")
  expect_manual_num_approx(res, "RESTORED_CHI2", 1727.45, tol = 1e-2)
})
