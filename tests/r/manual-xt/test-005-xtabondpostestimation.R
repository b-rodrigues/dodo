# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtabond postestimation
# https://www.stata.com/manuals/xtxtabondpostestimation.pdf
#
# No numbered worked examples appear in this entry; tests exercise the
# documented estat abond (including artests(#) refit and one-step system
# restriction), estat sargan (including vce(robust) restriction), predict
# (xb, e, stdp, difference, and invalid stdp+difference), margins (xb default
# and restrictions on e/stdp), test, lincom, estat summarize, estat vce, and
# estimates on abdata using the models from [XT] xtabond.

test_that("xtabond postestimation: estat sargan and estat abond rules and artests()", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "GMM_SARGAN_START"',
      "xtabond n l(0/1).w l(0/2).(k ys) yr1980-yr1984 year, lags(2) noconstant",
      'display "GMM_SARGAN_BODY"',
      "estat sargan",
      'display "GMM_ABOND2_START"',
      "estat abond",
      'display "GMM_ABOND3_START"',
      "estat abond, artests(3)",
      'display "ROB_SARGAN_START"',
      "xtabond n l(0/1).w l(0/2).(k ys) yr1980-yr1984 year, lags(2) vce(robust) noconstant",
      "capture noisily estat sargan",
      'display "ROB_ABOND_START"',
      "estat abond",
      'display "SYS1_GMM_START"',
      "xtabond n l(0/1).w l(0/2).(k ys) yr1980-yr1984 year, lags(2)",
      "capture noisily estat abond",
      'display "SYS1_GMM_ABOND_RC=" _rc',
      'display "SYS1_ROB_START"',
      "xtabond n l(0/1).w l(0/2).(k ys) yr1980-yr1984 year, lags(2) vce(robust)",
      "estat abond",
      'display "POST_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  sg <- manual_section(res, "GMM_SARGAN_BODY", "GMM_ABOND2_START")
  expect_manual_output_match(sg, "chi2\\(25\\)\\s*=\\s*65\\.81806")
  expect_manual_output_match(sg, "Prob > chi2\\s*=\\s*0\\.0000")

  a2 <- manual_section(res, "GMM_ABOND2_START", "GMM_ABOND3_START")
  expect_manual_row_approx(a2, "^\\s*1\\s*[|│]?", c(-3.9394, 0.0001), tol = c(1e-3, 1e-4), label = "gmm abond 1")
  expect_manual_row_approx(a2, "^\\s*2\\s*[|│]?", c(-.54239, 0.5876), tol = c(1e-3, 1e-4), label = "gmm abond 2")

  # Refitting with artests(3) preserves orders 1 and 2 and adds order 3.
  a3 <- manual_section(res, "GMM_ABOND3_START", "ROB_SARGAN_START")
  expect_manual_row_approx(a3, "^\\s*1\\s*[|│]?", c(-3.9394, 0.0001), tol = c(1e-3, 1e-4), label = "gmm abond3 1")
  expect_manual_row_approx(a3, "^\\s*2\\s*[|│]?", c(-.54239, 0.5876), tol = c(1e-3, 1e-4), label = "gmm abond3 2")
  expect_manual_output_match(a3, "^\\s*3\\s*[|│]?\\s+-?\\d*\\.\\d+\\s+0?\\.\\d+")

  # estat sargan must not produce a test statistic after vce(robust).
  # Anchor at start of line so the estimation header's "Wald chi2(16) =" is not matched.
  sr <- manual_section(res, "ROB_SARGAN_START", "ROB_ABOND_START")
  expect_manual_output_no_match(sr, "^\\s*chi2\\(\\d+\\)\\s*=")

  ar <- manual_section(res, "ROB_ABOND_START", "SYS1_GMM_START")
  expect_manual_row_approx(ar, "^\\s*1\\s*[|│]?", c(-3.5996, 0.0003), tol = c(1e-3, 1e-4), label = "rob abond 1")
  expect_manual_row_approx(ar, "^\\s*2\\s*[|│]?", c(-.51603, 0.6058), tol = c(1e-3, 1e-4), label = "rob abond 2")

  # One-step system estimator (constant included) requires vce(robust) for estat abond.
  expect_true(is.finite(manual_num(res, "SYS1_GMM_ABOND_RC")) && manual_num(res, "SYS1_GMM_ABOND_RC") != 0)
  sys_r <- manual_section(res, "SYS1_ROB_START", "POST_END")
  expect_manual_row_approx(sys_r, "^\\s*1\\s*[|│]?", c(-3.5996, 0.0003), tol = c(1e-3, 1e-4), label = "sys1 rob abond 1")
  expect_manual_row_approx(sys_r, "^\\s*2\\s*[|│]?", c(-.51603, 0.6058), tol = c(1e-3, 1e-4), label = "sys1 rob abond 2")
})

test_that("xtabond postestimation: predict xb, e, stdp, and difference options", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      "xtabond n l(0/1).w l(0/2).(k ys) yr1980-yr1984 year, lags(2) noconstant",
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
      'display "STDP_MAX=" r(max)',
      'save "out.dta", replace'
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

test_that("xtabond postestimation: margins, test, lincom, estat summarize/vce, and estimates", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      "xtabond n l(0/1).w l(0/2).(k ys) yr1980-yr1984 year, lags(2) noconstant",
      "estimates store ab_gmm",
      "xtabond n l(0/1).w l(0/2).(k ys) yr1980-yr1984 year, lags(2) vce(robust) noconstant",
      "estimates store ab_rob",
      'display "TEST_START"',
      "test l.n l2.n w l.w k l.k l2.k ys l.ys l2.ys",
      'display "TEST_CHI2=" r(chi2)',
      'display "LINCOM_START"',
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
      "estimates table ab_gmm ab_rob",
      "estimates restore ab_rob",
      'display "RESTORED_VCE=" e(vce)',
      'display "RESTORED_CHI2=" e(chi2)',
      'display "ALL_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  st <- manual_section(res, "TEST_START", "LINCOM_START")
  expect_manual_output_match(st, "chi2\\(\\s*10\\)\\s*=\\s*408\\.29")
  expect_manual_output_match(st, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_num_approx(res, "TEST_CHI2", 408.29, tol = 1e-2)

  # Sum of printed manual coefficients for w and L.w: -0.6078208 + 0.3926237 = -0.2151971.
  expect_manual_num_approx(res, "LINCOM_EST", -0.6078208 + 0.3926237, tol = 1e-4)
  expect_true(is.finite(manual_num(res, "LINCOM_SE")) && manual_num(res, "LINCOM_SE") > 0)

  m1 <- manual_section(res, "MARGINS_START", "MARGINS_XB_START")
  m2 <- manual_section(res, "MARGINS_XB_START", "ESUM_START")
  expect_manual_output_match(m1, "_cons\\s*[|│]?\\s+-?\\d+\\.\\d+")
  expect_manual_output_match(m2, "_cons\\s*[|│]?\\s+-?\\d+\\.\\d+")
  expect_true(is.finite(manual_num(res, "MARGINS_E_RC")) && manual_num(res, "MARGINS_E_RC") != 0)
  expect_true(is.finite(manual_num(res, "MARGINS_STDP_RC")) && manual_num(res, "MARGINS_STDP_RC") != 0)

  esum <- manual_section(res, "ESUM_START", "EVCE_START")
  expect_manual_output_match(esum, "\\bn\\b")
  expect_manual_output_match(esum, "year")

  evce <- manual_section(res, "EVCE_START", "EST_START")
  expect_manual_output_match(evce, "Covariance matrix of coefficients")

  etab <- manual_section(res, "EST_START", "ALL_END")
  expect_manual_output_match(etab, "ab_gmm")
  expect_manual_output_match(etab, "ab_rob")
  expect_identical(manual_tag(res, "RESTORED_VCE"), "robust")
  expect_manual_num_approx(res, "RESTORED_CHI2", 1727.45, tol = 1e-2)
})
