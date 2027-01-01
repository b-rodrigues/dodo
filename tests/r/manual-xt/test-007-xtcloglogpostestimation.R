# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtcloglog postestimation
# https://www.stata.com/manuals/xtxtcloglogpostestimation.pdf
#
# Example 1: union.dta — average marginal effects (`margins, dydx(*)`) after
#   `xtcloglog union age grade not_smsa south##c.year, pa`.
# Also exercises documented predict/margins/estat/estimates/test/lincom tools
# for both PA (`mu`, `rate`, `xb`, `stdp`, `score`, `estat ic` disallowed) and
# RE (`xb`, `pr`, `pu0`, `stdp`, `margins, predict(pu0|xb)`, `estat ic`).

test_that("xtcloglog postestimation: manual example 1 average marginal effects", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      "xtcloglog union age grade not_smsa south##c.year, pa",
      'display "EX1_MARGINS_START"',
      "margins, dydx(*)",
      'display "EX1_MARGINS_END"',
      'display "EX1_MR_N=" r(N)',
      "matrix B = r(b)",
      'display "EX1_DYDX_AGE=" B[1,1]',
      'display "EX1_DYDX_GRADE=" B[1,2]',
      'display "EX1_DYDX_NOTSMSA=" B[1,3]',
      'display "EX1_DYDX_SOUTH=" B[1,5]',
      'display "EX1_DYDX_YEAR=" B[1,6]'
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)
  sec <- manual_section(res, "EX1_MARGINS_START", "EX1_MARGINS_END")

  expect_manual_output_match(sec, "Average marginal effects\\s+Number of obs\\s*=\\s*26,200")
  expect_manual_output_match(sec, "Model VCE:\\s+Conventional")
  expect_manual_output_match(sec, "Expression:\\s+Pr\\(union != 0\\), predict\\(\\)")
  expect_manual_output_match(sec, "dy/dx wrt:\\s+age grade not_smsa 1\\.south year")
  expect_manual_output_match(sec, "Delta-method")
  expect_manual_output_match(sec, "Note: dy/dx for factor levels is the discrete change from the base level\\.")

  expect_manual_row_approx(sec, "^\\s*age\\s*[|│]?\\s*",
    c(0.0028297, 0.0014952, 1.89, 0.058, -0.000101, 0.0057603), tol = 1e-3, label = "dydx age")
  expect_manual_row_approx(sec, "^\\s*grade\\s*[|│]?\\s*",
    c(0.0101144, 0.0017498, 5.78, 0.000, 0.0066848, 0.013544), tol = 1e-3, label = "dydx grade")
  expect_manual_row_approx(sec, "^\\s*not_smsa\\s*[|│]?\\s*",
    c(-0.0192384, 0.0079304, -2.43, 0.015, -0.0347818, -0.0036951), tol = 1e-3, label = "dydx not_smsa")
  expect_manual_row_approx(sec, "^\\s*1\\.south\\s*[|│]?\\s*",
    c(-0.0913197, 0.0073101, -12.49, 0.000, -0.1056473, -0.0769921), tol = 1e-3, label = "dydx 1.south")
  expect_manual_row_approx(sec, "^\\s*year\\s*[|│]?\\s*",
    c(-0.0012694, 0.001534, -0.83, 0.408, -0.004276, 0.0017371), tol = 1e-3, label = "dydx year")

  expect_manual_num_approx(res, "EX1_MR_N", 26200, tol = 0)
  expect_manual_num_approx(res, "EX1_DYDX_AGE", 0.0028297, tol = 1e-4)
  expect_manual_num_approx(res, "EX1_DYDX_GRADE", 0.0101144, tol = 1e-4)
  expect_manual_num_approx(res, "EX1_DYDX_NOTSMSA", -0.0192384, tol = 1e-4)
  expect_manual_num_approx(res, "EX1_DYDX_SOUTH", -0.0913197, tol = 1e-4)
  expect_manual_num_approx(res, "EX1_DYDX_YEAR", -0.0012694, tol = 1e-4)
})

test_that("xtcloglog postestimation: predict, estat, margins, estimates, test, and lincom (PA and RE)", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      # PA postestimation
      "xtcloglog union age grade not_smsa south##c.year, pa",
      "estimates store pa_fit",
      "predict pa_mu",
      "predict pa_rate, rate",
      "predict pa_xb, xb",
      "predict pa_stdp, stdp",
      "predict pa_score, score",
      "gen double pa_diff_mr = abs(pa_mu - pa_rate)",
      "gen double pa_diff_inv = abs(pa_mu - (1 - exp(-exp(pa_xb))))",
      "quietly summarize pa_diff_mr",
      'display "PA_MAX_MR_DIFF=" r(max)',
      "quietly summarize pa_diff_inv",
      'display "PA_MAX_INV_DIFF=" r(max)',
      "quietly summarize pa_stdp",
      'display "PA_MIN_STDP=" r(min)',
      "quietly summarize pa_score",
      'display "PA_SCORE_N=" r(N)',
      "estat summarize",
      "estat vce",
      "capture estat ic",
      'display "PA_ESTAT_IC_RC=" _rc',
      "test age grade",
      'display "PA_TEST_DF=" r(df)',
      'display "PA_TEST_CHI2=" r(chi2)',
      "lincom grade - not_smsa",
      'display "PA_LINCOM_EST=" r(estimate)',
      # RE postestimation
      "xtcloglog union age grade not_smsa south##c.year",
      "estimates store re_fit",
      "predict re_xb",
      "predict re_pr, pr",
      "predict re_pu0, pu0",
      "predict re_stdp, stdp",
      "gen double re_diff_pu0 = abs(re_pu0 - (1 - exp(-exp(re_xb))))",
      "quietly summarize re_diff_pu0",
      'display "RE_MAX_PU0_DIFF=" r(max)',
      "quietly summarize re_pr",
      'display "RE_PR_MIN=" r(min)',
      'display "RE_PR_MAX=" r(max)',
      "quietly summarize re_stdp",
      'display "RE_MIN_STDP=" r(min)',
      "margins, predict(pu0)",
      "margins, predict(xb)",
      'display "RE_IC_START"',
      "estat ic",
      'display "RE_IC_END"',
      "estat summarize",
      "estat vce",
      "test age grade",
      'display "RE_TEST_DF=" r(df)',
      'display "RE_TEST_CHI2=" r(chi2)',
      "lincom grade - not_smsa",
      'display "RE_LINCOM_EST=" r(estimate)',
      "estimates table pa_fit re_fit"
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)

  # PA identities and documented restrictions
  expect_manual_num_approx(res, "PA_MAX_MR_DIFF", 0, tol = 1e-10)
  expect_manual_num_approx(res, "PA_MAX_INV_DIFF", 0, tol = 1e-7)
  expect_gt(manual_num(res, "PA_MIN_STDP"), 0)
  expect_manual_num_approx(res, "PA_SCORE_N", 26200, tol = 0)
  expect_true(manual_num(res, "PA_ESTAT_IC_RC") != 0,
              info = "estat ic is documented as not appropriate after xtcloglog, pa")
  expect_manual_num_approx(res, "PA_TEST_DF", 2, tol = 0)
  expect_gt(manual_num(res, "PA_TEST_CHI2"), 0)
  expect_manual_num_approx(res, "PA_LINCOM_EST", 0.0549518 - (-0.1045232), tol = 1e-4)

  # RE identities and estat ic
  expect_manual_num_approx(res, "RE_MAX_PU0_DIFF", 0, tol = 1e-7)
  expect_gt(manual_num(res, "RE_PR_MIN"), 0)
  expect_lt(manual_num(res, "RE_PR_MAX"), 1)
  expect_gt(manual_num(res, "RE_MIN_STDP"), 0)
  re_ic <- manual_section(res, "RE_IC_START", "RE_IC_END")
  expect_manual_output_match(re_ic, "26,200")
  # Exact 12-pt Naylor-Smith gives -10535.9504 (R oracle -10535.9507; Stata mecloglog -10535.941, xtcloglog -10535.928).
  expect_manual_output_match(re_ic, "-10535\\.9[235]")
  expect_manual_num_approx(res, "RE_TEST_DF", 2, tol = 0)
  expect_gt(manual_num(res, "RE_TEST_CHI2"), 0)
  expect_manual_num_approx(res, "RE_LINCOM_EST", 0.06985 - (-0.198416), tol = 1e-4)
  expect_manual_output_match(res, "pa_fit")
  expect_manual_output_match(res, "re_fit")
})
