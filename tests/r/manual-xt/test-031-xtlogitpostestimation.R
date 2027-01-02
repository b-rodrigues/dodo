# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtlogit postestimation
# https://www.stata.com/manuals/xtxtlogitpostestimation.pdf
#
# Example 1 (union.dta):
#   use https://www.stata-press.com/data/r19/union
#   xtlogit union age grade not_smsa south##c.year
#   estimates store fullmodel
#   test 1.south 1.south#c.year
#   xtlogit union age grade not_smsa
#   lrtest fullmodel .
#
# Additional coverage of documented postestimation commands across RE, FE, PA:
#   predict (RE: xb, pr, pu0, stdp; FE: pc1, pu0, xb, stdp, score;
#            PA: mu, rate, xb, stdp, score), margins, estat ic (RE/FE),
#   estat summarize, estat vce, lincom.

test_that("xtlogit postestimation: manual example 1 Wald and likelihood-ratio tests", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      "quietly xtlogit union age grade not_smsa south##c.year",
      "estimates store fullmodel",
      'display "TEST_START"',
      "test 1.south 1.south#c.year",
      'display "TEST_END"',
      'display "TEST_CHI2=" r(chi2)',
      'display "TEST_DF=" r(df)',
      'display "TEST_P=" r(p)',
      "quietly xtlogit union age grade not_smsa",
      'display "LR_START"',
      "lrtest fullmodel .",
      'display "LR_END"',
      'display "LR_CHI2=" r(chi2)',
      'display "LR_DF=" r(df)',
      'display "LR_P=" r(p)'
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)

  ts <- manual_section(res, "TEST_START", "TEST_END")
  expect_manual_output_match(ts, "\\[union\\]1\\.south\\s*=\\s*0")
  expect_manual_output_match(ts, "\\[union\\]1\\.south#c\\.year\\s*=\\s*0")
  expect_manual_output_match(ts, "chi2\\(\\s*2\\)\\s*=\\s*143\\.93")
  expect_manual_output_match(ts, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_num_approx(res, "TEST_CHI2", 143.93, tol = 1e-2)
  expect_manual_num_approx(res, "TEST_DF", 2, tol = 0)
  expect_lt(manual_num(res, "TEST_P"), 1e-4)

  lr <- manual_section(res, "LR_START", "LR_END")
  expect_manual_output_match(lr, "Likelihood-ratio test")
  expect_manual_output_match(lr, "Assumption:\\s*\\.\\s*nested within fullmodel")
  # Independent R 12-pt Naylor-Smith oracle gives LR chi2(3) = 146.58 (true 60-pt integral 146.90) vs Stata manual 146.55.
  expect_manual_row_approx(lr, "LR chi2\\(3\\)\\s*=\\s*", 146.55, tol = 0.05, label = "LR chi2(3)")
  expect_manual_output_match(lr, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_num_approx(res, "LR_CHI2", 146.55, tol = 0.05)
  expect_manual_num_approx(res, "LR_DF", 3, tol = 0)
  expect_lt(manual_num(res, "LR_P"), 1e-4)
})

test_that("xtlogit postestimation: predict, margins, estat, and lincom for RE, FE, and PA", {
  res <- run_manual_example(
    c(
      'use "union.dta", clear',
      # RE model
      "quietly xtlogit union age grade not_smsa south##c.year",
      "predict re_xb, xb",
      "predict re_pr, pr",
      "predict re_pu0, pu0",
      "predict re_stdp, stdp",
      "gen double re_pu0_diff = abs(re_pu0 - invlogit(re_xb))",
      "quietly summarize re_pu0_diff if e(sample)",
      'display "RE_PU0_DIFF=" r(max)',
      "quietly summarize re_pr if e(sample)",
      'display "RE_PR_MIN=" r(min)',
      'display "RE_PR_MAX=" r(max)',
      'display "RE_PR_MEAN=" r(mean)',
      "quietly summarize re_stdp if e(sample)",
      'display "RE_STDP_MIN=" r(min)',
      "margins, predict(pr)",
      'display "RE_MARG_PR=" r(b)[1,1]',
      "capture noisily margins, predict(stdp)",
      'display "RE_MARG_STDP_RC=" _rc',
      'display "RE_EIC_START"',
      "estat ic",
      'display "RE_EIC_END"',
      'display "RE_ESUM_START"',
      "estat summarize",
      'display "RE_ESUM_END"',
      'display "RE_EVCE_START"',
      "estat vce",
      'display "RE_EVCE_END"',
      "lincom age + grade",
      'display "RE_LC_EST=" r(estimate)',
      'display "RE_LC_EXP=" (_b[age] + _b[grade])',
      # FE model
      "quietly xtlogit union age grade not_smsa south##c.year, fe",
      "predict fe_pc1, pc1",
      "predict fe_pu0, pu0",
      "predict fe_xb, xb",
      "predict fe_stdp, stdp",
      "predict fe_score, score",
      "gen double fe_pu0_diff = abs(fe_pu0 - invlogit(fe_xb))",
      "quietly summarize fe_pu0_diff if e(sample)",
      'display "FE_PU0_DIFF=" r(max)',
      "quietly summarize fe_pc1 if e(sample)",
      'display "FE_PC1_MIN=" r(min)',
      'display "FE_PC1_MAX=" r(max)',
      "quietly summarize fe_score if e(sample)",
      'display "FE_SCORE_N=" r(N)',
      "capture noisily margins, predict(pc1)",
      'display "FE_MARG_PC1_RC=" _rc',
      # PA model
      "quietly xtlogit union age grade not_smsa south##c.year, pa nolog",
      "predict pa_mu, mu",
      "predict pa_rate, rate",
      "predict pa_xb, xb",
      "predict pa_stdp, stdp",
      "predict pa_score, score",
      "gen double pa_mr_diff = abs(pa_mu - pa_rate)",
      "gen double pa_mu_diff = abs(pa_mu - invlogit(pa_xb))",
      "quietly summarize pa_mr_diff if e(sample)",
      'display "PA_MR_DIFF=" r(max)',
      "quietly summarize pa_mu_diff if e(sample)",
      'display "PA_MU_DIFF=" r(max)',
      "quietly summarize pa_mu if e(sample)",
      'display "PA_MU_MEAN=" r(mean)',
      "margins, predict(mu)",
      'display "PA_MARG_MU=" r(b)[1,1]',
      "capture noisily estat ic",
      'display "PA_EIC_RC=" _rc'
    ),
    data = "union"
  )

  expect_identical(res$status, 0L, info = res$output)

  # RE checks
  expect_manual_num_approx(res, "RE_PU0_DIFF", 0, tol = 1e-8)
  expect_gte(manual_num(res, "RE_PR_MIN"), 0)
  expect_lte(manual_num(res, "RE_PR_MAX"), 1)
  expect_gt(manual_num(res, "RE_STDP_MIN"), 0)
  expect_equal(manual_num(res, "RE_MARG_PR"), manual_num(res, "RE_PR_MEAN"), tolerance = 1e-6)
  expect_true(manual_num(res, "RE_MARG_STDP_RC") != 0)
  expect_manual_output_match(manual_section(res, "RE_EIC_START", "RE_EIC_END"), "AIC")
  expect_manual_output_match(manual_section(res, "RE_ESUM_START", "RE_ESUM_END"), "grade")
  expect_manual_output_match(manual_section(res, "RE_EVCE_START", "RE_EVCE_END"), "grade")
  expect_equal(manual_num(res, "RE_LC_EST"), manual_num(res, "RE_LC_EXP"), tolerance = 1e-8)

  # FE checks
  expect_manual_num_approx(res, "FE_PU0_DIFF", 0, tol = 1e-8)
  expect_gte(manual_num(res, "FE_PC1_MIN"), 0)
  expect_lte(manual_num(res, "FE_PC1_MAX"), 1)
  expect_manual_num_approx(res, "FE_SCORE_N", 12035, tol = 0)
  expect_true(manual_num(res, "FE_MARG_PC1_RC") != 0)

  # PA checks
  expect_manual_num_approx(res, "PA_MR_DIFF", 0, tol = 1e-8)
  expect_manual_num_approx(res, "PA_MU_DIFF", 0, tol = 1e-8)
  expect_equal(manual_num(res, "PA_MARG_MU"), manual_num(res, "PA_MU_MEAN"), tolerance = 1e-6)
  expect_true(manual_num(res, "PA_EIC_RC") != 0)
})
