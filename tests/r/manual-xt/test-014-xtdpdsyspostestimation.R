# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtdpdsys postestimation
# https://www.stata.com/manuals/xtxtdpdsyspostestimation.pdf
#
# Includes the printed estat sargan example on abdata:
#   xtdpdsys n L(0/2).(w k) yr1980-yr1984 year
#   estat sargan   -> chi2(33) = 63.63911, Prob > chi2 = 0.0011
# Also exercises estat abond (including artests(#) refit and the one-step
# system vce(robust) restriction), estat sargan restriction under vce(robust),
# predict (xb, e, stdp, difference, invalid stdp+difference), margins (xb
# default and restrictions on e/stdp), test, lincom, estat summarize, estat vce,
# and estimates.

test_that("xtdpdsys postestimation: estat sargan example and estat abond rules", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "GMM_START"',
      "xtdpdsys n L(0/2).(w k) yr1980-yr1984 year",
      'display "GMM_SARGAN_START"',
      "estat sargan",
      'display "GMM_ABOND_START"',
      "capture noisily estat abond",
      'display "GMM_ABOND_RC=" _rc',
      'display "ROB_START"',
      "xtdpdsys n L(0/2).(w k) yr1980-yr1984 year, vce(robust)",
      "capture noisily estat sargan",
      'display "ROB_ABOND2_START"',
      "estat abond",
      'display "ROB_ABOND3_START"',
      "estat abond, artests(3)",
      'display "POST_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  sg <- manual_section(res, "GMM_SARGAN_START", "GMM_ABOND_START")
  expect_manual_output_match(sg, "Sargan test of overidentifying restrictions")
  expect_manual_output_match(sg, "H0: Overidentifying restrictions are valid")
  expect_manual_output_match(sg, "chi2\\(33\\)\\s*=\\s*63\\.63911")
  expect_manual_output_match(sg, "Prob > chi2\\s*=\\s*0\\.0011")

  # After one-step system estimator, estat abond requires vce(robust).
  expect_true(is.finite(manual_num(res, "GMM_ABOND_RC")) && manual_num(res, "GMM_ABOND_RC") != 0)

  # estat sargan must not produce a test statistic after vce(robust).
  # Anchor at start of line so the estimation header's "Wald chi2(13) =" is not matched.
  sr <- manual_section(res, "ROB_START", "ROB_ABOND2_START")
  expect_manual_output_no_match(sr, "^\\s*chi2\\(\\d+\\)\\s*=")

  a2 <- manual_section(res, "ROB_ABOND2_START", "ROB_ABOND3_START")
  expect_manual_row_approx(a2, "^\\s*1\\s*[|│]?", c(-4.6414, 0.0000), tol = c(1e-3, 1e-4), label = "abond 1")
  expect_manual_row_approx(a2, "^\\s*2\\s*[|│]?", c(-1.0572, 0.2904), tol = c(1e-3, 1e-4), label = "abond 2")

  a3 <- manual_section(res, "ROB_ABOND3_START", "POST_END")
  expect_manual_row_approx(a3, "^\\s*1\\s*[|│]?", c(-4.6414, 0.0000), tol = c(1e-3, 1e-4), label = "abond3 1")
  expect_manual_row_approx(a3, "^\\s*2\\s*[|│]?", c(-1.0572, 0.2904), tol = c(1e-3, 1e-4), label = "abond3 2")
  expect_manual_output_match(a3, "^\\s*3\\s*[|│]?\\s+-?\\d*\\.\\d+\\s+0?\\.\\d+")
})

test_that("xtdpdsys postestimation: predict xb, e, stdp, and difference options", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      "xtdpdsys n L(0/2).(w k) yr1980-yr1984 year, vce(robust)",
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
  expect_manual_num_approx(res, "ES_N", 751, tol = 1e-6)
  expect_manual_num_approx(res, "DIFF_DEF_MAX", 0, tol = 1e-10)
  expect_manual_num_approx(res, "DIFF_E_MAX", 0, tol = 1e-10)
  expect_manual_num_approx(res, "DIFF_DXB_MAX", 0, tol = 1e-10)
  expect_manual_num_approx(res, "DIFF_DE_MAX", 0, tol = 1e-10)
  expect_true(manual_num(res, "STDP_MIN") > 0 && is.finite(manual_num(res, "STDP_MAX")))
})

test_that("xtdpdsys postestimation: margins, test, lincom, estat summarize/vce, and estimates", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      "xtdpdsys n L(0/2).(w k) yr1980-yr1984 year",
      "estimates store sys_gmm",
      "xtdpdsys n L(0/2).(w k) yr1980-yr1984 year, vce(robust)",
      "estimates store sys_rob",
      'display "TEST_START"',
      "test l.n w l.w l2.w k l.k l2.k",
      'display "TEST_DF=" r(df)',
      'display "TEST_CHI2=" r(chi2)',
      "lincom w + l.w + l2.w",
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
      "estimates table sys_gmm sys_rob",
      "estimates restore sys_rob",
      'display "RESTORED_CMD=" e(cmd)',
      'display "RESTORED_CHI2=" e(chi2)',
      'display "ALL_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "TEST_DF", 7, tol = 1e-6)
  expect_true(is.finite(manual_num(res, "TEST_CHI2")) && manual_num(res, "TEST_CHI2") > 0)

  # Sum of printed manual coefficients for w, L.w, L2.w: -0.5427935 + 0.3703602 - 0.0726314.
  expect_manual_num_approx(res, "LINCOM_EST", -0.5427935 + 0.3703602 - 0.0726314, tol = 1e-4)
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
  expect_manual_output_match(etab, "sys_gmm")
  expect_manual_output_match(etab, "sys_rob")
  expect_identical(manual_tag(res, "RESTORED_CMD"), "xtdpdsys")
  expect_manual_num_approx(res, "RESTORED_CHI2", 2579.96, tol = 1e-2)
})
