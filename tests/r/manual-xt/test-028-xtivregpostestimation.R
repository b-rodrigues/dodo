# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtivreg postestimation
# https://www.stata.com/manuals/xtxtivregpostestimation.pdf
#
# This manual entry contains no worked examples under Remarks and examples.
# The tests below exercise the documented postestimation commands on the
# datasets from [XT] xtivreg (nlswork.dta and abdata.dta):
#   - predict (xb, ue, xbu, u, e for fe/re/be; xb, e for fd)
#   - margins (xb; disallowed statistics rejected)
#   - estat summarize, estat vce
#   - estimates store / dir / restore
#   - hausman, test, lincom

test_that("xtivreg postestimation: fe, re, and be predict, margins, estat, test, lincom, estimates, and hausman", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      # FE model from [XT] xtivreg Example 1
      "quietly xtivreg ln_w age c.age#c.age not_smsa (tenure = union south), fe",
      "estimates store iv_fe",
      "predict fe_xb, xb",
      "predict fe_ue, ue",
      "predict fe_xbu, xbu",
      "predict fe_u, u",
      "predict fe_e, e",
      "gen double fe_diff_xbu = abs(fe_xbu - (fe_xb + fe_u))",
      "gen double fe_diff_ue = abs(fe_ue - (fe_u + fe_e))",
      "gen double fe_diff_y = abs(ln_w - (fe_xb + fe_ue))",
      "quietly summarize fe_diff_xbu if e(sample)",
      'display "FE_DIFF_XBU=" r(max)',
      "quietly summarize fe_diff_ue if e(sample)",
      'display "FE_DIFF_UE=" r(max)',
      "quietly summarize fe_diff_y if e(sample)",
      'display "FE_DIFF_Y=" r(max)',
      "quietly summarize fe_u",
      'display "FE_NU=" r(N)',
      "quietly summarize fe_xb if e(sample)",
      'display "FE_MEAN_XB=" r(mean)',
      'display "FE_MARG_START"',
      "margins, predict(xb)",
      'display "FE_MARG_END"',
      'display "FE_MARG_B=" r(b)[1,1]',
      "capture noisily margins, predict(u)",
      'display "FE_MARG_U_RC=" _rc',
      'display "FE_ESUM_START"',
      "estat summarize",
      'display "FE_ESUM_END"',
      'display "FE_EVCE_START"',
      "estat vce",
      'display "FE_EVCE_END"',
      "test age not_smsa",
      'display "FE_TEST_DF=" r(df)',
      'display "FE_TEST_CHI2=" r(chi2)',
      "lincom tenure + age",
      'display "FE_LC_EST=" r(estimate)',
      'display "FE_LC_EXP=" (_b[tenure] + _b[age])',
      # RE model from [XT] xtivreg Example 2
      "quietly xtivreg ln_w age c.age#c.age not_smsa 2.race (tenure = union birth south), re",
      "estimates store iv_re",
      "predict re_xb, xb",
      "predict re_ue, ue",
      "predict re_xbu, xbu",
      "predict re_u, u",
      "predict re_e, e",
      "gen double re_diff_xbu = abs(re_xbu - (re_xb + re_u))",
      "gen double re_diff_ue = abs(re_ue - (re_u + re_e))",
      "gen double re_diff_y = abs(ln_w - (re_xb + re_ue))",
      "quietly summarize re_diff_xbu if e(sample)",
      'display "RE_DIFF_XBU=" r(max)',
      "quietly summarize re_diff_ue if e(sample)",
      'display "RE_DIFF_UE=" r(max)',
      "quietly summarize re_diff_y if e(sample)",
      'display "RE_DIFF_Y=" r(max)',
      "quietly summarize re_u",
      'display "RE_NU=" r(N)',
      "quietly summarize re_xb if e(sample)",
      'display "RE_MEAN_XB=" r(mean)',
      "margins, predict(xb)",
      'display "RE_MARG_B=" r(b)[1,1]',
      # BE model (documented in [XT] xtivreg and postestimation)
      "quietly xtivreg ln_w age c.age#c.age not_smsa 2.race (tenure = union birth south), be",
      "estimates store iv_be",
      'display "BE_MODEL=" e(model)',
      "predict be_xb, xb",
      "predict be_ue, ue",
      "quietly summarize be_xb if e(sample)",
      'display "BE_NXB=" r(N)',
      'display "EDIR_START"',
      "estimates dir",
      'display "EDIR_END"',
      # Hausman comparison of FE and RE models on common covariates
      'display "HAUS_START"',
      "hausman iv_fe iv_re",
      'display "HAUS_END"',
      'display "HAUS_DF=" r(df)',
      'display "HAUS_CHI2=" r(chi2)',
      "estimates restore iv_fe",
      'display "RESTORED_MODEL=" e(model)'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  # FE predictions and identities
  expect_manual_num_approx(res, "FE_NU", 19007, tol = 0)
  expect_manual_num_approx(res, "FE_DIFF_XBU", 0, tol = 1e-8)
  expect_manual_num_approx(res, "FE_DIFF_UE", 0, tol = 1e-8)
  expect_manual_num_approx(res, "FE_DIFF_Y", 0, tol = 1e-8)
  expect_equal(manual_num(res, "FE_MARG_B"), manual_num(res, "FE_MEAN_XB"), tolerance = 1e-6)
  expect_true(manual_num(res, "FE_MARG_U_RC") != 0)

  expect_manual_output_match(manual_section(res, "FE_ESUM_START", "FE_ESUM_END"), "tenure")
  expect_manual_output_match(manual_section(res, "FE_EVCE_START", "FE_EVCE_END"), "tenure")
  expect_manual_num_approx(res, "FE_TEST_DF", 2, tol = 0)
  expect_gt(manual_num(res, "FE_TEST_CHI2"), 0)
  expect_equal(manual_num(res, "FE_LC_EST"), manual_num(res, "FE_LC_EXP"), tolerance = 1e-8)

  # RE predictions and identities
  expect_manual_num_approx(res, "RE_NU", 19007, tol = 0)
  expect_manual_num_approx(res, "RE_DIFF_XBU", 0, tol = 1e-8)
  expect_manual_num_approx(res, "RE_DIFF_UE", 0, tol = 1e-8)
  expect_manual_num_approx(res, "RE_DIFF_Y", 0, tol = 1e-8)
  expect_equal(manual_num(res, "RE_MARG_B"), manual_num(res, "RE_MEAN_XB"), tolerance = 1e-6)

  # BE, estimates, and hausman
  expect_identical(manual_tag(res, "BE_MODEL"), "be")
  expect_manual_num_approx(res, "BE_NXB", 19007, tol = 0)
  edir <- manual_section(res, "EDIR_START", "EDIR_END")
  expect_manual_output_match(edir, "iv_fe")
  expect_manual_output_match(edir, "iv_re")
  expect_manual_output_match(edir, "iv_be")
  expect_gt(manual_num(res, "HAUS_DF"), 0)
  expect_true(is.finite(manual_num(res, "HAUS_CHI2")))
  expect_identical(manual_tag(res, "RESTORED_MODEL"), "fe")
})

test_that("xtivreg postestimation: fd predict, margins, estat, test, lincom, and disallowed options", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      "quietly xtivreg n l2.n l(0/1).w l(0/2).(k ys) yr1981-yr1984 (l.n = l3.n), fd vce(robust)",
      "estimates store iv_fd",
      "predict fd_xb, xb",
      "predict fd_e, e",
      "gen double d_n = D.n",
      "gen double fd_diff = abs(d_n - (fd_xb + fd_e))",
      "quietly summarize fd_diff if e(sample)",
      'display "FD_MAX_DIFF=" r(max)',
      "quietly summarize fd_xb if e(sample)",
      'display "FD_NXB=" r(N)',
      'display "FD_MEAN_XB=" r(mean)',
      "margins, predict(xb)",
      'display "FD_MARG_B=" r(b)[1,1]',
      'display "FD_ESUM_START"',
      "estat summarize",
      'display "FD_ESUM_END"',
      'display "FD_EVCE_START"',
      "estat vce",
      'display "FD_EVCE_END"',
      "test LD.n L2D.n",
      'display "FD_TEST_DF=" r(df)',
      'display "FD_TEST_CHI2=" r(chi2)',
      "lincom LD.n + L2D.n",
      'display "FD_LC_EST=" r(estimate)',
      'display "FD_LC_EXP=" (_b[LD.n] + _b[L2D.n])',
      "capture noisily predict fd_ue, ue",
      'display "FD_UE_RC=" _rc',
      "capture noisily predict fd_xbu, xbu",
      'display "FD_XBU_RC=" _rc',
      "capture noisily predict fd_u, u",
      'display "FD_U_RC=" _rc',
      "capture noisily margins, predict(e)",
      'display "FD_MARG_E_RC=" _rc'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "FD_NXB", 471, tol = 0)
  expect_manual_num_approx(res, "FD_MAX_DIFF", 0, tol = 1e-8)
  expect_equal(manual_num(res, "FD_MARG_B"), manual_num(res, "FD_MEAN_XB"), tolerance = 1e-6)
  expect_manual_output_match(manual_section(res, "FD_ESUM_START", "FD_ESUM_END"), "n")
  expect_manual_output_match(manual_section(res, "FD_EVCE_START", "FD_EVCE_END"), "_cons")
  expect_manual_num_approx(res, "FD_TEST_DF", 2, tol = 0)
  expect_gt(manual_num(res, "FD_TEST_CHI2"), 0)
  expect_equal(manual_num(res, "FD_LC_EST"), manual_num(res, "FD_LC_EXP"), tolerance = 1e-8)

  # Disallowed FD postestimation statistics
  expect_true(manual_num(res, "FD_UE_RC") != 0)
  expect_true(manual_num(res, "FD_XBU_RC") != 0)
  expect_true(manual_num(res, "FD_U_RC") != 0)
  expect_true(manual_num(res, "FD_MARG_E_RC") != 0)
})
