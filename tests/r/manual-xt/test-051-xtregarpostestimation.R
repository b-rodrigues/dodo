# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtregar postestimation
# https://www.stata.com/manuals/xtxtregarpostestimation.pdf
#
# Note: This manual entry has no "Remarks and examples" section and no worked
# examples or graphs. The tests below exercise the documented postestimation
# contract on grunfeld.dta (from [XT] xtregar Examples 1 and 4):
#   - predict statistics: xb (default, in/out of sample), ue (in/out of sample),
#     u* (estimation sample only), e* (estimation sample only)
#   - margins: xb allowed; ue, u, and e not allowed
#   - estat ic: allowed after xtregar, fe; not appropriate after xtregar, re
#   - standard commands: test, lincom, estat summarize, estat vce

test_that("xtregar postestimation: documented predict, margins, and estat contract after fe", {
  res <- run_manual_example(
    c(
      'use "grunfeld.dta", clear',
      "xtregar invest mvalue kstock if year !=1943 & year !=1944, fe",
      "predict p_xb",
      "predict p_ue, ue",
      "predict p_u, u",
      "predict p_e, e",
      "gen double diff_ue = p_ue - (p_u + p_e)",
      "gen double diff_y = invest - (p_xb + p_ue)",
      "quietly count if !missing(p_xb)",
      'display "N_XB=" r(N)',
      "quietly count if !missing(p_ue)",
      'display "N_UE=" r(N)',
      "quietly count if !missing(p_u)",
      'display "N_U=" r(N)',
      "quietly count if !missing(p_e)",
      'display "N_E=" r(N)',
      "quietly summarize diff_ue if e(sample)",
      'display "MAX_ABS_UE=" max(abs(r(min)), abs(r(max)))',
      "quietly summarize diff_y if e(sample)",
      'display "MAX_ABS_Y=" max(abs(r(min)), abs(r(max)))',
      "quietly egen double u_sd = sd(p_u), by(company)",
      "quietly summarize u_sd",
      'display "MAX_USD=" r(max)',
      "test mvalue kstock",
      'display "TEST_RC=" _rc',
      "lincom mvalue + kstock",
      'display "LINCOM_RC=" _rc',
      "estat summarize",
      'display "ESUM_RC=" _rc',
      "estat vce",
      'display "EVCE_RC=" _rc',
      "estat ic",
      'display "EIC_RC=" _rc',
      "margins, predict(xb)",
      'display "MARG_XB_RC=" _rc',
      "capture margins, predict(ue)",
      'display "MARG_UE_RC=" _rc',
      "capture margins, predict(u)",
      'display "MARG_U_RC=" _rc',
      "capture margins, predict(e)",
      'display "MARG_E_RC=" _rc'
    ),
    data = "grunfeld"
  )

  expect_identical(res$status, 0L, info = res$output)

  # Unstarred statistics (xb, ue) are computed out of sample; starred (u, e) are
  # restricted to e(sample) (170 obs for FE with 1943 and 1944 excluded).
  expect_manual_num_approx(res, "N_XB", 200, tol = 0)
  expect_manual_num_approx(res, "N_UE", 200, tol = 0)
  expect_manual_num_approx(res, "N_U", 170, tol = 0)
  expect_manual_num_approx(res, "N_E", 170, tol = 0)
  expect_manual_num_approx(res, "MAX_ABS_UE", 0, tol = 1e-6)
  expect_manual_num_approx(res, "MAX_ABS_Y", 0, tol = 1e-6)
  expect_manual_num_approx(res, "MAX_USD", 0, tol = 1e-6)

  expect_manual_num_approx(res, "TEST_RC", 0, tol = 0)
  expect_manual_num_approx(res, "LINCOM_RC", 0, tol = 0)
  expect_manual_num_approx(res, "ESUM_RC", 0, tol = 0)
  expect_manual_num_approx(res, "EVCE_RC", 0, tol = 0)
  expect_manual_num_approx(res, "EIC_RC", 0, tol = 0)
  expect_manual_num_approx(res, "MARG_XB_RC", 0, tol = 0)
  expect_true(manual_num(res, "MARG_UE_RC") != 0, info = res$output)
  expect_true(manual_num(res, "MARG_U_RC") != 0, info = res$output)
  expect_true(manual_num(res, "MARG_E_RC") != 0, info = res$output)
})

test_that("xtregar postestimation: documented predict, margins, and estat ic contract after re", {
  res <- run_manual_example(
    c(
      'use "grunfeld.dta", clear',
      "xtregar invest mvalue kstock if year !=1943 & year !=1944, re",
      "predict p_xb",
      "predict p_ue, ue",
      "predict p_u, u",
      "predict p_e, e",
      "gen double diff_ue = p_ue - (p_u + p_e)",
      "gen double diff_y = invest - (p_xb + p_ue)",
      "quietly count if !missing(p_xb)",
      'display "N_XB=" r(N)',
      "quietly count if !missing(p_ue)",
      'display "N_UE=" r(N)',
      "quietly count if !missing(p_u)",
      'display "N_U=" r(N)',
      "quietly count if !missing(p_e)",
      'display "N_E=" r(N)',
      "quietly summarize diff_ue if e(sample)",
      'display "MAX_ABS_UE=" max(abs(r(min)), abs(r(max)))',
      "quietly summarize diff_y if e(sample)",
      'display "MAX_ABS_Y=" max(abs(r(min)), abs(r(max)))',
      "capture estat ic",
      'display "EIC_RC=" _rc',
      "capture margins, predict(xb)",
      'display "MARG_XB_RC=" _rc',
      "capture margins, predict(ue)",
      'display "MARG_UE_RC=" _rc',
      "capture margins, predict(u)",
      'display "MARG_U_RC=" _rc',
      "capture margins, predict(e)",
      'display "MARG_E_RC=" _rc'
    ),
    data = "grunfeld"
  )

  expect_identical(res$status, 0L, info = res$output)

  # Unstarred statistics (xb, ue) are computed out of sample; starred (u, e) are
  # restricted to e(sample) (180 obs for RE with 1943 and 1944 excluded).
  expect_manual_num_approx(res, "N_XB", 200, tol = 0)
  expect_manual_num_approx(res, "N_UE", 200, tol = 0)
  expect_manual_num_approx(res, "N_U", 180, tol = 0)
  expect_manual_num_approx(res, "N_E", 180, tol = 0)
  expect_manual_num_approx(res, "MAX_ABS_UE", 0, tol = 1e-6)
  expect_manual_num_approx(res, "MAX_ABS_Y", 0, tol = 1e-6)

  # Footnote in [XT] xtregar postestimation: estat ic is not appropriate after xtregar, re.
  expect_true(manual_num(res, "EIC_RC") != 0, info = res$output)
  expect_manual_num_approx(res, "MARG_XB_RC", 0, tol = 0)
  expect_true(manual_num(res, "MARG_UE_RC") != 0, info = res$output)
  expect_true(manual_num(res, "MARG_U_RC") != 0, info = res$output)
  expect_true(manual_num(res, "MARG_E_RC") != 0, info = res$output)
})
