# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtmlogit postestimation
# https://www.stata.com/manuals/xtxtmlogitpostestimation.pdf
#
# This entry documents postestimation commands, predict, and margins without
# numbered worked examples. These tests exercise documented RE and FE
# postestimation commands on estatus.dta (the manual dataset from [XT] xtmlogit):
#   - RE predict: default (pr), pr, pcr, pu0, xb, xb0, scores, outcome()
#   - RE estat: sd (exact values from [XT] xtmlogit Example 2), ic, summarize, vce
#   - RE margins & marginsplot: default pr, pu0, xb, xb0; pcr disallowed
#   - RE test, lincom, estimates, lrtest (exact LR chi2 from [XT] xtmlogit Ex. 2)
#   - FE predict: default (pu0), pu0, xb, scores, outcome(); pr/pcr/xb0 disallowed
#   - FE estat (ic, summarize, vce), margins, test, lincom, estimates

test_that("xtmlogit postestimation: RE predict statistics (pr, pcr, pu0, xb, xb0, scores)", {
  res <- run_manual_example(
    c(
      'use "estatus.dta", clear',
      "xtset id",
      "quietly xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner",
      "predict pr_def if e(sample)",
      "predict pr1 pr2 pr3 if e(sample), pr",
      "gen double pr_diff = abs(pr_def - pr1)",
      "gen double pr_sum = pr1 + pr2 + pr3",
      "summarize pr_def pr_diff pr_sum",
      'display "PR_N=" r(N)',
      "quietly summarize pr_diff",
      'display "PR_DIFF_MAX=" %12.8f r(max)',
      "quietly summarize pr_sum",
      'display "PR_SUM_MIN=" %12.8f r(min)',
      'display "PR_SUM_MAX=" %12.8f r(max)',
      "predict pcr1 pcr2 pcr3 if e(sample), pcr",
      "predict pcr_out2 if e(sample), pcr outcome(2)",
      "gen double pcr_sum = pcr1 + pcr2 + pcr3",
      "gen double pcr_diff = abs(pcr_out2 - pcr2)",
      "quietly summarize pcr_sum",
      'display "PCR_N=" r(N)',
      'display "PCR_SUM_MIN=" %12.8f r(min)',
      'display "PCR_SUM_MAX=" %12.8f r(max)',
      "quietly summarize pcr_diff",
      'display "PCR_DIFF_MAX=" %12.8f r(max)',
      "predict pu0_1 pu0_2 pu0_3 if e(sample), pu0",
      "predict pu0_out3 if e(sample), pu0 outcome(Employed)",
      "gen double pu0_sum = pu0_1 + pu0_2 + pu0_3",
      "gen double pu0_diff = abs(pu0_out3 - pu0_3)",
      "quietly summarize pu0_sum",
      'display "PU0_N=" r(N)',
      'display "PU0_SUM_MIN=" %12.8f r(min)',
      'display "PU0_SUM_MAX=" %12.8f r(max)',
      "quietly summarize pu0_diff",
      'display "PU0_DIFF_MAX=" %12.8f r(max)',
      "predict xb1 xb2 xb3 if e(sample), xb",
      "predict xb0_1 xb0_2 xb0_3 if e(sample), xb0",
      "predict xb0_out1 if e(sample), xb0 outcome(#1)",
      "gen double xb0_diff = abs(xb0_out1 - xb0_1)",
      "quietly summarize xb3",
      'display "XB3_MIN=" %12.8f r(min)',
      'display "XB3_MAX=" %12.8f r(max)',
      "quietly summarize xb0_3",
      'display "XB0_3_MIN=" %12.8f r(min)',
      'display "XB0_3_MAX=" %12.8f r(max)',
      "quietly summarize xb0_diff",
      'display "XB0_DIFF_MAX=" %12.8f r(max)',
      "predict sc* if e(sample), scores",
      "unab scvars : sc*",
      'display "SC_COUNT=" wordcount("`scvars\'")'
    ),
    data = c("estatus")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "PR_DIFF_MAX", 0, tol = 1e-6)
  expect_manual_num_approx(res, "PR_SUM_MIN", 1, tol = 1e-6)
  expect_manual_num_approx(res, "PR_SUM_MAX", 1, tol = 1e-6)
  expect_manual_num_approx(res, "PCR_N", 4761, tol = 0)
  expect_manual_num_approx(res, "PCR_SUM_MIN", 1, tol = 1e-6)
  expect_manual_num_approx(res, "PCR_SUM_MAX", 1, tol = 1e-6)
  expect_manual_num_approx(res, "PCR_DIFF_MAX", 0, tol = 1e-6)
  expect_manual_num_approx(res, "PU0_N", 4761, tol = 0)
  expect_manual_num_approx(res, "PU0_SUM_MIN", 1, tol = 1e-6)
  expect_manual_num_approx(res, "PU0_SUM_MAX", 1, tol = 1e-6)
  expect_manual_num_approx(res, "PU0_DIFF_MAX", 0, tol = 1e-6)
  expect_manual_num_approx(res, "XB3_MIN", 0, tol = 1e-6)
  expect_manual_num_approx(res, "XB3_MAX", 0, tol = 1e-6)
  expect_manual_num_approx(res, "XB0_3_MIN", 0, tol = 1e-6)
  expect_manual_num_approx(res, "XB0_3_MAX", 0, tol = 1e-6)
  expect_manual_num_approx(res, "XB0_DIFF_MAX", 0, tol = 1e-6)
  expect_gt(manual_num(res, "SC_COUNT"), 0)
})

test_that("xtmlogit postestimation: RE estat sd, ic, summarize, vce, lrtest, test, and lincom", {
  res <- run_manual_example(
    c(
      'use "estatus.dta", clear',
      "xtset id",
      "quietly xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner, covariance(unstructured)",
      'display "SD_START"',
      "estat sd",
      'display "SD_END"',
      'display "IC_START"',
      "estat ic",
      'display "IC_END"',
      'display "IC_ROWS=" rowsof(r(S))',
      'display "IC_COLS=" colsof(r(S))',
      'display "SUM_START"',
      "estat summarize",
      'display "SUM_END"',
      'display "VCE_START"',
      "estat vce",
      'display "VCE_END"',
      'display "VCE_R=" rowsof(r(V))',
      'display "VCE_C=" colsof(r(V))',
      'display "TEST_START"',
      "test [Out_of_labor_force]1.hhchild = [Unemployed]1.hhchild",
      'display "TEST_END"',
      'display "T_DF=" r(df)',
      'display "LINCOM_START"',
      "lincom [Out_of_labor_force]1.hhchild - [Unemployed]1.hhchild",
      'display "LINCOM_END"',
      'display "LC_EST=" %12.7f r(estimate)',
      "estimates store unstr",
      "quietly xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner, baseoutcome(3)",
      "estimates store indep",
      'display "LR_START"',
      "lrtest unstr indep",
      'display "LR_END"',
      'display "LR_CHI2=" %10.4f r(chi2)',
      'display "LR_DF=" r(df)',
      'display "LR_P=" %10.6f r(p)'
    ),
    data = c("estatus")
  )

  expect_identical(res$status, 0L, info = res$output)

  # Exact estat sd values from [XT] xtmlogit Example 2
  sd_sec <- manual_section(res, "SD_START", "SD_END")
  expect_manual_row_approx(sd_sec, "^\\s*sd\\(u1\\)\\s+", c(1.063993, 0.0625694, 0.9481624, 1.193973), tol = 1e-3, label = "estat sd sd(u1)")
  expect_manual_row_approx(sd_sec, "^\\s*sd\\(u2\\)\\s+", c(1.050053, 0.0808731, 0.9029287, 1.221151), tol = 1e-3, label = "estat sd sd(u2)")
  expect_manual_row_approx(sd_sec, "^\\s*corr\\(u1,u2\\)\\s+", c(0.7045801, 0.0632646, 11.14, 0.000, 0.5581225, 0.8084624), tol = 1e-3, label = "estat sd corr(u1,u2)")

  ic_sec <- manual_section(res, "IC_START", "IC_END")
  expect_manual_output_match(ic_sec, "\\bAIC\\b.*\\bBIC\\b")
  expect_manual_output_match(ic_sec, "\\b4,761\\b|\\b4761\\b")
  expect_manual_num_approx(res, "IC_ROWS", 1, tol = 0)
  expect_manual_num_approx(res, "IC_COLS", 6, tol = 0)

  sum_sec <- manual_section(res, "SUM_START", "SUM_END")
  expect_manual_output_match(sum_sec, "hhchild")
  expect_manual_output_match(sum_sec, "hhincome")
  expect_manual_output_match(sum_sec, "bwinner")

  vce_sec <- manual_section(res, "VCE_START", "VCE_END")
  expect_manual_output_match(vce_sec, "Covariance\\s+matrix")
  expect_gt(manual_num(res, "VCE_R"), 0)
  expect_equal(manual_num(res, "VCE_R"), manual_num(res, "VCE_C"))

  expect_manual_num_approx(res, "T_DF", 1, tol = 0)
  # Difference derived from [XT] xtmlogit Example 2: 0.4924799 - 0.0399687 = 0.4525112
  expect_manual_num_approx(res, "LC_EST", 0.4525112, tol = 1e-3)

  lr_sec <- manual_section(res, "LR_START", "LR_END")
  expect_manual_output_match(lr_sec, "LR\\s+chi2\\(1\\)\\s+=\\s+61\\.11")
  expect_manual_output_match(lr_sec, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0000")
  expect_manual_num_approx(res, "LR_CHI2", 61.11, tol = 1e-2)
  expect_manual_num_approx(res, "LR_DF", 1, tol = 0)
  expect_manual_num_approx(res, "LR_P", 0.0000, tol = 1e-4)
})

test_that("xtmlogit postestimation: RE margins, marginsplot, and disallowed pcr margin", {
  res <- run_manual_example(
    c(
      'use "estatus.dta", clear',
      "xtset id",
      "quietly xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner",
      'display "MPR_START"',
      "margins hhchild",
      'display "MPR_END"',
      'marginsplot',
      'graph export "xtmlogit-margins.svg", replace',
      'display "MPU0_START"',
      "margins hhchild, predict(pu0 outcome(1))",
      'display "MPU0_END"',
      'display "MXB_START"',
      "margins hhchild, predict(xb outcome(1))",
      'display "MXB_END"',
      'display "MXB0_START"',
      "margins hhchild, predict(xb0 outcome(1))",
      'display "MXB0_END"',
      "capture noisily margins hhchild, predict(pcr)",
      'display "BAD_PCR_RC=" _rc'
    ),
    data = c("estatus")
  )

  expect_identical(res$status, 0L, info = res$output)

  # Exact default margins values from [XT] xtmlogit Example 1
  mpr_sec <- manual_section(res, "MPR_START", "MPR_END")
  expect_manual_row_approx(mpr_sec, "^\\s*1#No\\s+", c(0.3021986, 0.0131047, 23.06, 0.000, 0.2765138, 0.3278834), tol = 1e-3, label = "margins 1#No")
  expect_manual_row_approx(mpr_sec, "^\\s*1#Yes\\s+", c(0.3912783, 0.0119865, 32.64, 0.000, 0.3677852, 0.4147714), tol = 1e-3, label = "margins 1#Yes")
  expect_manual_row_approx(mpr_sec, "^\\s*3#No\\s+", c(0.5347223, 0.0136504, 39.17, 0.000, 0.507968, 0.5614766), tol = 1e-3, label = "margins 3#No")
  expect_manual_row_approx(mpr_sec, "^\\s*3#Yes\\s+", c(0.4689397, 0.0116018, 40.42, 0.000, 0.4462006, 0.4916787), tol = 1e-3, label = "margins 3#Yes")

  expect_manual_plot_saved(res, "xtmlogit-margins.svg")

  expect_manual_output_match(manual_section(res, "MPU0_START", "MPU0_END"), "Number\\s+of\\s+obs\\s+=\\s+4,761")
  expect_manual_output_match(manual_section(res, "MXB_START", "MXB_END"), "Number\\s+of\\s+obs\\s+=\\s+4,761")
  expect_manual_output_match(manual_section(res, "MXB0_START", "MXB0_END"), "Number\\s+of\\s+obs\\s+=\\s+4,761")
  expect_true(manual_num(res, "BAD_PCR_RC") != 0, info = "predict(pcr) is documented as not allowed with margins")
})

test_that("xtmlogit postestimation: FE predict, margins, estat, test, lincom, and disallowed RE stats", {
  res <- run_manual_example(
    c(
      'use "estatus.dta", clear',
      "xtset id",
      "quietly xtmlogit estatus i.hhchild age hhincome i.hhsigno i.bwinner, fe",
      "predict pu0_def if e(sample)",
      "predict pu0_1 pu0_2 pu0_3 if e(sample), pu0",
      "gen double pu0_diff = abs(pu0_def - pu0_1)",
      "gen double pu0_sum = pu0_1 + pu0_2 + pu0_3",
      "quietly summarize pu0_diff",
      'display "FE_PU0_N=" r(N)',
      'display "FE_PU0_DIFF_MAX=" %12.8f r(max)',
      "quietly summarize pu0_sum",
      'display "FE_PU0_SUM_MIN=" %12.8f r(min)',
      'display "FE_PU0_SUM_MAX=" %12.8f r(max)',
      "predict xb1 xb2 xb3 if e(sample), xb",
      "predict xb_out2 if e(sample), xb outcome(2)",
      "gen double xb_diff = abs(xb_out2 - xb2)",
      "quietly summarize xb3",
      'display "FE_XB3_MIN=" %12.8f r(min)',
      'display "FE_XB3_MAX=" %12.8f r(max)',
      "quietly summarize xb_diff",
      'display "FE_XB_DIFF_MAX=" %12.8f r(max)',
      "predict fesc* if e(sample), scores",
      "unab fesc : fesc*",
      'display "FE_SC_COUNT=" wordcount("`fesc\'")',
      "capture noisily predict bad_pr, pr",
      'display "BAD_PR_RC=" _rc',
      "capture noisily predict bad_pcr, pcr",
      'display "BAD_PCR_RC=" _rc',
      "capture noisily predict bad_xb0, xb0",
      'display "BAD_XB0_RC=" _rc',
      'display "FE_MARG_START"',
      "margins hhchild",
      'display "FE_MARG_END"',
      'display "FE_MXB_START"',
      "margins hhchild, predict(xb outcome(1))",
      'display "FE_MXB_END"',
      'display "FE_IC_START"',
      "estat ic",
      'display "FE_IC_END"',
      'display "FE_SUM_START"',
      "estat summarize",
      'display "FE_SUM_END"',
      'display "FE_VCE_START"',
      "estat vce",
      'display "FE_VCE_END"',
      "test [Out_of_labor_force]1.hhchild = 0",
      'display "FE_TEST_DF=" r(df)',
      "lincom [Out_of_labor_force]1.hhchild - [Unemployed]1.hhchild",
      'display "FE_LC_EST=" %12.7f r(estimate)'
    ),
    data = c("estatus")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "FE_PU0_N", 4310, tol = 0)
  expect_manual_num_approx(res, "FE_PU0_DIFF_MAX", 0, tol = 1e-6)
  expect_manual_num_approx(res, "FE_PU0_SUM_MIN", 1, tol = 1e-6)
  expect_manual_num_approx(res, "FE_PU0_SUM_MAX", 1, tol = 1e-6)
  expect_manual_num_approx(res, "FE_XB3_MIN", 0, tol = 1e-6)
  expect_manual_num_approx(res, "FE_XB3_MAX", 0, tol = 1e-6)
  expect_manual_num_approx(res, "FE_XB_DIFF_MAX", 0, tol = 1e-6)
  expect_gt(manual_num(res, "FE_SC_COUNT"), 0)

  # pr, pcr, xb0 are RE-only per manual pp. 2-3
  expect_true(manual_num(res, "BAD_PR_RC") != 0)
  expect_true(manual_num(res, "BAD_PCR_RC") != 0)
  expect_true(manual_num(res, "BAD_XB0_RC") != 0)

  expect_manual_output_match(manual_section(res, "FE_MARG_START", "FE_MARG_END"), "Number\\s+of\\s+obs\\s+=\\s+4,310")
  expect_manual_output_match(manual_section(res, "FE_MXB_START", "FE_MXB_END"), "Number\\s+of\\s+obs\\s+=\\s+4,310")
  expect_manual_output_match(manual_section(res, "FE_IC_START", "FE_IC_END"), "\\bAIC\\b.*\\bBIC\\b")
  expect_manual_output_match(manual_section(res, "FE_SUM_START", "FE_SUM_END"), "hhchild")
  expect_manual_output_match(manual_section(res, "FE_VCE_START", "FE_VCE_END"), "Covariance\\s+matrix")
  expect_manual_num_approx(res, "FE_TEST_DF", 1, tol = 0)
  # Derived from [XT] xtmlogit Example 5 FE coefficients: 0.5881852 - 0.163612 = 0.4245732
  expect_manual_num_approx(res, "FE_LC_EST", 0.4245732, tol = 1e-3)
})
