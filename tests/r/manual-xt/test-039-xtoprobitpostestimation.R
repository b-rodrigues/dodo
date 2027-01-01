# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtoprobit postestimation
# https://www.stata.com/manuals/xtxtoprobitpostestimation.pdf
#
# Worked example on tvsfpors.dta:
#   - Example 1: Predicted marginal probabilities (predict pr*, pr;
#     list thk pr1-pr4 in 1/10)
#   - Additional documented postestimation commands: predict (xb, pu0, stdp,
#     outcome()), estat (ic, summarize, vce), margins & marginsplot (stdp
#     disallowed), test, lincom, estimates

test_that("xtoprobit postestimation: Example 1 predicted marginal probabilities", {
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      "xtset school",
      "quietly xtoprobit thk prethk cc##tv",
      'display "PRED_START"',
      "predict pr*, pr",
      'display "PRED_END"',
      'display "LIST_START"',
      "list thk pr1-pr4 in 1/10",
      'display "LIST_END"'
    ),
    data = c("tvsfpors")
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(manual_section(res, "PRED_START", "PRED_END"), "\\(using\\s+12\\s+quadrature\\s+points\\)")

  ls_sec <- manual_section(res, "LIST_START", "LIST_END")
  expect_manual_row_approx(ls_sec, "^\\s*1\\.\\s+", c(3, 0.1409978, 0.2254197, 0.2750568, 0.3585258), tol = 1e-3, label = "row 1")
  expect_manual_row_approx(ls_sec, "^\\s*2\\.\\s+", c(4, 0.0614014, 0.1479641, 0.2488757, 0.5417588), tol = 1e-3, label = "row 2")
  expect_manual_row_approx(ls_sec, "^\\s*3\\.\\s+", c(3, 0.0614014, 0.1479641, 0.2488757, 0.5417588), tol = 1e-3, label = "row 3")
  expect_manual_row_approx(ls_sec, "^\\s*4\\.\\s+", c(4, 0.0951857, 0.187463, 0.2685807, 0.4487706), tol = 1e-3, label = "row 4")
  expect_manual_row_approx(ls_sec, "^\\s*5\\.\\s+", c(4, 0.0951857, 0.187463, 0.2685807, 0.4487706), tol = 1e-3, label = "row 5")
  expect_manual_row_approx(ls_sec, "^\\s*6\\.\\s+", c(3, 0.0614014, 0.1479641, 0.2488757, 0.5417588), tol = 1e-3, label = "row 6")
  expect_manual_row_approx(ls_sec, "^\\s*7\\.\\s+", c(2, 0.1409978, 0.2254197, 0.2750568, 0.3585258), tol = 1e-3, label = "row 7")
  expect_manual_row_approx(ls_sec, "^\\s*8\\.\\s+", c(4, 0.0614014, 0.1479641, 0.2488757, 0.5417588), tol = 1e-3, label = "row 8")
  expect_manual_row_approx(ls_sec, "^\\s*9\\.\\s+", c(4, 0.0378048, 0.1108411, 0.2188475, 0.6325067), tol = 1e-3, label = "row 9")
  expect_manual_row_approx(ls_sec, "^\\s*10\\.\\s+", c(4, 0.0951857, 0.187463, 0.2685807, 0.4487706), tol = 1e-3, label = "row 10")
})

test_that("xtoprobit postestimation: predict (xb, pu0, stdp, outcome), estat, margins, marginsplot, test, lincom", {
  res <- run_manual_example(
    c(
      'use "tvsfpors.dta", clear',
      "xtset school",
      "quietly xtoprobit thk prethk cc##tv",
      "predict pr1 pr2 pr3 pr4, pr",
      "predict pr_out2, pr outcome(2)",
      "predict pu0_1 pu0_2 pu0_3 pu0_4, pu0",
      "predict pu0_out4, pu0 outcome(#4)",
      "predict xb_hat",
      "predict stdp_hat, stdp",
      "gen double pu0_sum = pu0_1 + pu0_2 + pu0_3 + pu0_4",
      "gen double pr_diff = abs(pr_out2 - pr2)",
      "gen double pu0_diff = abs(pu0_out4 - pu0_4)",
      "quietly summarize xb_hat",
      'display "XB_N=" r(N)',
      "quietly summarize stdp_hat",
      'display "STDP_MIN=" %12.8f r(min)',
      "quietly summarize pu0_sum",
      'display "PU0_SUM_MIN=" %12.8f r(min)',
      'display "PU0_SUM_MAX=" %12.8f r(max)',
      "quietly summarize pr_diff",
      'display "PR_DIFF_MAX=" %12.8f r(max)',
      "quietly summarize pu0_diff",
      'display "PU0_DIFF_MAX=" %12.8f r(max)',
      'display "IC_START"',
      "estat ic",
      'display "IC_END"',
      'display "SUM_START"',
      "estat summarize",
      'display "SUM_END"',
      'display "VCE_START"',
      "estat vce",
      'display "VCE_END"',
      'display "MPR_START"',
      "margins cc",
      'display "MPR_END"',
      "marginsplot",
      'graph export "xtoprobit-margins.svg", replace',
      'display "MPU0_START"',
      "margins cc, predict(pu0 outcome(4))",
      'display "MPU0_END"',
      'display "MXB_START"',
      "margins cc, predict(xb)",
      'display "MXB_END"',
      "capture noisily margins cc, predict(stdp)",
      'display "BAD_STDP_RC=" _rc',
      "test 1.cc 1.tv 1.cc#1.tv",
      'display "T_DF=" r(df)',
      "lincom 1.cc + 1.cc#1.tv",
      'display "LC_EST=" %12.7f r(estimate)',
      "estimates store re_oprobit"
    ),
    data = c("tvsfpors")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "XB_N", 1600, tol = 0)
  expect_gte(manual_num(res, "STDP_MIN"), 0)
  expect_manual_num_approx(res, "PU0_SUM_MIN", 1, tol = 1e-6)
  expect_manual_num_approx(res, "PU0_SUM_MAX", 1, tol = 1e-6)
  expect_manual_num_approx(res, "PR_DIFF_MAX", 0, tol = 1e-6)
  expect_manual_num_approx(res, "PU0_DIFF_MAX", 0, tol = 1e-6)

  expect_manual_output_match(manual_section(res, "IC_START", "IC_END"), "\\bAIC\\b.*\\bBIC\\b")
  expect_manual_output_match(manual_section(res, "SUM_START", "SUM_END"), "prethk")
  expect_manual_output_match(manual_section(res, "VCE_START", "VCE_END"), "Covariance\\s+matrix")
  expect_manual_output_match(manual_section(res, "MPR_START", "MPR_END"), "Number\\s+of\\s+obs\\s+=\\s+1,600")
  expect_manual_output_match(manual_section(res, "MPU0_START", "MPU0_END"), "Number\\s+of\\s+obs\\s+=\\s+1,600")
  expect_manual_output_match(manual_section(res, "MXB_START", "MXB_END"), "Number\\s+of\\s+obs\\s+=\\s+1,600")
  expect_manual_plot_saved(res, "xtoprobit-margins.svg")
  expect_true(manual_num(res, "BAD_STDP_RC") != 0, info = "stdp is not allowed with margins")
  expect_manual_num_approx(res, "T_DF", 3, tol = 0)
  # Derived from [XT] xtoprobit Example 1: 0.5490957 + (-0.2951837) = 0.253912
  expect_manual_num_approx(res, "LC_EST", 0.253912, tol = 1e-3)
})
