# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtheckman postestimation
# https://www.stata.com/manuals/xtxtheckmanpostestimation.pdf
#
# This entry has no numbered worked examples (it refers to Example 1 of
# [XT] xtheckman). Tests exercise all documented postestimation commands on
# wagework.dta:
#   - `predict`: `xb` (default), `xbsel`, `pr(a,b)` (including missing bounds),
#     `e(a,b)`, `ystar(a,b)`, `ycond`, `psel`, and `scores`
#   - `margins`: `xb`, `xbsel`, `pr(a,b)`, `e(a,b)`, `ystar(a,b)`, `ycond`, `psel`
#   - `estat ic`, `estat summarize`, `estat vce`
#   - `estimates`, `test`, `lincom`, and `lrtest` (vs `norecorrelation`).

test_that("xtheckman postestimation: predict, margins, estat, test, lincom, lrtest", {
  res <- run_manual_example(
    c(
      'use "wagework.dta", clear',
      "xtset personid year",
      "xtheckman wage c.age##c.age tenure, select(working = c.age##c.age market)",
      "estimates store full_sel",
      # Documented predict statistics
      "predict xb_def",
      "predict xb_exp, xb",
      "predict xbsel_hat, xbsel",
      "predict psel_hat, psel",
      "predict ycond_hat, ycond",
      "predict pr_20_30, pr(20,30)",
      "predict pr_lo, pr(.,30)",
      "predict pr_hi, pr(20,.)",
      "predict e_20_30, e(20,30)",
      "predict ys_20_30, ystar(20,30)",
      "predict sc*, scores",
      "gen double d_xb = abs(xb_def - xb_exp)",
      "gen double d_xb_f = abs(xb_def - (_b[wage:age]*age + _b[wage:c.age#c.age]*age^2 + _b[wage:tenure]*tenure + _b[wage:_cons]))",
      "gen double d_xbs_f = abs(xbsel_hat - (_b[working:age]*age + _b[working:c.age#c.age]*age^2 + _b[working:market]*market + _b[working:_cons]))",
      "gen double d_ycond_pos = ycond_hat - xb_def",
      "gen double d_pr_union = pr_lo + pr_hi - pr_20_30",
      "quietly summarize d_xb",
      'display "MAX_D_XB=" r(max)',
      "quietly summarize d_xb_f",
      'display "MAX_D_XBF=" r(max)',
      "quietly summarize d_xbs_f",
      'display "MAX_D_XBSF=" r(max)',
      "quietly summarize psel_hat",
      'display "PSEL_MIN=" r(min)',
      'display "PSEL_MAX=" r(max)',
      'display "PSEL_MEAN=" r(mean)',
      "quietly summarize d_ycond_pos",
      'display "YCOND_MIN_DIFF=" r(min)',
      "quietly summarize pr_20_30",
      'display "PR2030_MIN=" r(min)',
      'display "PR2030_MAX=" r(max)',
      "quietly summarize d_pr_union",
      'display "PR_UNION_MAX_DIFF=" abs(r(max) - 1)',
      "quietly summarize e_20_30",
      'display "E2030_MIN=" r(min)',
      'display "E2030_MAX=" r(max)',
      "quietly summarize ys_20_30",
      'display "YS2030_MIN=" r(min)',
      'display "YS2030_MAX=" r(max)',
      "quietly summarize sc1",
      'display "SC1_N=" r(N)',
      # Documented margins predict() statistics
      "margins",
      "margins, predict(xbsel)",
      "margins, predict(psel)",
      "margins, predict(ycond)",
      "margins, predict(pr(20,30))",
      "margins, predict(e(20,30))",
      "margins, predict(ystar(20,30))",
      "margins, dydx(tenure market)",
      # estat, test, lincom
      'display "IC_START"',
      "estat ic",
      'display "IC_END"',
      "matrix S = r(S)",
      'display "IC_N=" S[1,1]',
      'display "IC_LL=" S[1,3]',
      "estat summarize",
      "estat vce",
      "test [wage]age [wage]c.age#c.age [wage]tenure",
      'display "TEST_DF=" r(df)',
      'display "TEST_CHI2=" r(chi2)',
      "lincom [wage]tenure - [working]market",
      'display "LINCOM_EST=" r(estimate)',
      # estimates + lrtest against norecorrelation restriction
      "xtheckman wage c.age##c.age tenure, select(working = c.age##c.age market) norecorrelation",
      "estimates store norecorr_sel",
      "lrtest full_sel norecorr_sel",
      'display "LRTEST_DF=" r(df)',
      'display "LRTEST_CHI2=" r(chi2)',
      "estimates table full_sel norecorr_sel"
    ),
    data = "wagework"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "MAX_D_XB", 0, tol = 1e-10)
  expect_manual_num_approx(res, "MAX_D_XBF", 0, tol = 1e-7)
  expect_manual_num_approx(res, "MAX_D_XBSF", 0, tol = 1e-7)

  expect_gt(manual_num(res, "PSEL_MIN"), 0)
  expect_lt(manual_num(res, "PSEL_MAX"), 1)
  expect_manual_num_approx(res, "PSEL_MEAN", 1928 / 2400, tol = 0.05)

  # Positive selection (corr(e.working, e.wage) = 0.41 and corr(RE) = 0.60) implies E[y|selected] > xb
  expect_gt(manual_num(res, "YCOND_MIN_DIFF"), 0)

  expect_gte(manual_num(res, "PR2030_MIN"), 0)
  expect_lte(manual_num(res, "PR2030_MAX"), 1)
  expect_manual_num_approx(res, "PR_UNION_MAX_DIFF", 0, tol = 1e-6)
  expect_gt(manual_num(res, "E2030_MIN"), 20)
  expect_lt(manual_num(res, "E2030_MAX"), 30)
  expect_gte(manual_num(res, "YS2030_MIN"), 20)
  expect_lte(manual_num(res, "YS2030_MAX"), 30)
  expect_manual_num_approx(res, "SC1_N", 2400, tol = 0)

  ic <- manual_section(res, "IC_START", "IC_END")
  expect_manual_output_match(ic, "Akaike's information criterion")
  expect_manual_num_approx(res, "IC_N", 2400, tol = 0)
  expect_manual_num_approx(res, "IC_LL", -5376.445, tol = 1e-2)

  # Joint Wald test of outcome equation slopes reproduces header Wald chi2(3) = 2827.78
  expect_manual_num_approx(res, "TEST_DF", 3, tol = 0)
  # Verified against exact 15x15 GH Hessian in R (task-2734): Wald chi2(3) = 2828.289;
  # Dodo 7-pt mvaghermite analytical-gradient Hessian gives 2827.7626 (rel diff 6e-6 vs Stata 2827.78).
  expect_manual_num_approx(res, "TEST_CHI2", 2827.78, tol = 0.05)
  expect_manual_num_approx(res, "LINCOM_EST", 0.5927719 - 0.1894934, tol = 1e-4)

  expect_manual_num_approx(res, "LRTEST_DF", 1, tol = 0)
  expect_gt(manual_num(res, "LRTEST_CHI2"), 0)
  expect_manual_output_match(res, "full_sel")
  expect_manual_output_match(res, "norecorr_sel")
})
