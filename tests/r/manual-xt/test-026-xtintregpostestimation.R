# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtintreg postestimation
# https://www.stata.com/manuals/xtxtintregpostestimation.pdf
#
# Example 1 (nlswork5.dta):
#   use https://www.stata-press.com/data/r19/nlswork5
#   xtintreg ln_wage1 ln_wage2 i.union age grade not_smsa south##c.year, intreg
#   centile ln_wage, centile(20)
#   margins, dydx(union) predict(pr(.,1.30)) ///
#       at(age=30 south=1 year=88 grade=12 union=0) ///
#       at(age=30 south=1 year=88 grade=16 union=0)
#
# Additional coverage of documented postestimation commands:
#   predict (xb, stdp, stdf, pr(a,b), e(a,b), ystar(a,b)), estat ic,
#   estat summarize, estat vce, test, lincom, estimates.

test_that("xtintreg postestimation: manual example 1 centile and marginal probabilities", {
  res <- run_manual_example(
    c(
      'use "nlswork5.dta", clear',
      "quietly xtintreg ln_wage1 ln_wage2 i.union age grade not_smsa south##c.year, intreg",
      'display "CENT_START"',
      "centile ln_wage, centile(20)",
      'display "CENT_END"',
      'display "CENT_N=" r(N)',
      'display "CENT_C1=" r(c_1)',
      'display "CENT_LB1=" r(lb_1)',
      'display "CENT_UB1=" r(ub_1)',
      'display "MARG_START"',
      "margins, dydx(union) predict(pr(.,1.30)) at(age=30 south=1 year=88 grade=12 union=0) at(age=30 south=1 year=88 grade=16 union=0)",
      'display "MARG_END"'
    ),
    data = "nlswork5"
  )

  expect_identical(res$status, 0L, info = res$output)

  ct <- manual_section(res, "CENT_START", "CENT_END")
  expect_manual_row_approx(ct, "^\\s*ln_wage\\s+", c(28534, 20, 1.301507, 1.297063, 1.308635), tol = 1e-4, label = "centile ln_wage")
  expect_manual_num_approx(res, "CENT_N", 28534, tol = 0)
  expect_manual_num_approx(res, "CENT_C1", 1.301507, tol = 1e-4)
  expect_manual_num_approx(res, "CENT_LB1", 1.297063, tol = 1e-4)
  expect_manual_num_approx(res, "CENT_UB1", 1.308635, tol = 1e-4)

  mg <- manual_section(res, "MARG_START", "MARG_END")
  expect_manual_output_match(mg, "Average marginal effects")
  expect_manual_output_match(mg, "Number of obs\\s*=\\s*19,224")
  expect_manual_output_match(mg, "Model VCE:\\s*OIM")
  expect_manual_output_match(mg, "Expression:\\s*Pr\\(ln_wage1<1\\.30\\), predict\\(pr\\(\\.,1\\.30\\)\\)")
  expect_manual_output_match(mg, "dy/dx wrt:\\s*1\\.union")
  expect_manual_output_match(mg, "0\\.union\\s+\\(base outcome\\)")

  ci_tol <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(mg, "^\\s*1\\s+", c(-0.0755536, 0.0058942, -12.82, 0.000, -0.0871059, -0.0640012), tol = ci_tol, label = "margins _at 1")
  expect_manual_row_approx(mg, "^\\s*2\\s+", c(-0.0368238, 0.0034632, -10.63, 0.000, -0.0436114, -0.0300361), tol = ci_tol, label = "margins _at 2")
})

test_that("xtintreg postestimation: predict, estat, test, lincom, and estimates", {
  res <- run_manual_example(
    c(
      'use "nlswork5.dta", clear',
      "quietly xtintreg ln_wage1 ln_wage2 i.union age grade not_smsa south##c.year, intreg",
      "estimates store m_int",
      "predict p_xb, xb",
      "predict p_stdp, stdp",
      "predict p_stdf, stdf",
      "predict p_pr, pr(1.3,2.0)",
      "predict p_e, e(1.3,2.0)",
      "predict p_ystar, ystar(1.3,2.0)",
      "quietly summarize p_xb if e(sample)",
      'display "N_XB=" r(N)',
      "gen double d_stdf = p_stdf - p_stdp",
      "quietly summarize d_stdf if e(sample)",
      'display "MIN_STDF_DIFF=" r(min)',
      "quietly summarize p_pr if e(sample)",
      'display "MIN_PR=" r(min)',
      'display "MAX_PR=" r(max)',
      "quietly summarize p_e if e(sample)",
      'display "MIN_E=" r(min)',
      'display "MAX_E=" r(max)',
      "quietly summarize p_ystar if e(sample)",
      'display "MIN_YSTAR=" r(min)',
      'display "MAX_YSTAR=" r(max)',
      'display "EIC_START"',
      "estat ic",
      'display "EIC_END"',
      'display "ESUM_START"',
      "estat summarize",
      'display "ESUM_END"',
      'display "EVCE_START"',
      "estat vce",
      'display "EVCE_END"',
      'display "TEST_START"',
      "test 1.south 1.south#c.year",
      'display "TEST_END"',
      'display "TEST_DF=" r(df)',
      'display "TEST_CHI2=" r(chi2)',
      "lincom age + grade",
      'display "LC_EST=" r(estimate)',
      'display "LC_EXPECTED=" (_b[age] + _b[grade])'
    ),
    data = "nlswork5"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "N_XB", 19224, tol = 0)
  expect_gt(manual_num(res, "MIN_STDF_DIFF"), 0)
  expect_gte(manual_num(res, "MIN_PR"), 0)
  expect_lte(manual_num(res, "MAX_PR"), 1)
  expect_gte(manual_num(res, "MIN_E"), 1.3)
  expect_lte(manual_num(res, "MAX_E"), 2.0)
  expect_gte(manual_num(res, "MIN_YSTAR"), 1.3)
  expect_lte(manual_num(res, "MAX_YSTAR"), 2.0)

  eic <- manual_section(res, "EIC_START", "EIC_END")
  expect_manual_output_match(eic, "AIC")
  expect_manual_output_match(eic, "BIC")

  es <- manual_section(res, "ESUM_START", "ESUM_END")
  expect_manual_output_match(es, "grade")
  ev <- manual_section(res, "EVCE_START", "EVCE_END")
  expect_manual_output_match(ev, "grade")

  expect_manual_num_approx(res, "TEST_DF", 2, tol = 0)
  expect_gt(manual_num(res, "TEST_CHI2"), 0)
  expect_equal(manual_num(res, "LC_EST"), manual_num(res, "LC_EXPECTED"), tolerance = 1e-8)
})
