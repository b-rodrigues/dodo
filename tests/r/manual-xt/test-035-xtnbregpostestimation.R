# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtnbreg postestimation
# https://www.stata.com/manuals/xtxtnbregpostestimation.pdf
#
# This entry documents postestimation commands, predict, margins, and the
# pr0(n) formula without numbered worked examples. These tests exercise
# documented RE, FE, and PA postestimation commands on airacc.dta (from
# [XT] xtnbreg):
#   - RE: predict (default xb, nooffset, stdp, nu0, iru0, pr0(n), pr0(a,b)),
#     estat (ic, summarize, vce), margins & marginsplot, test, lincom, estimates
#   - FE: predict (xb, nooffset, stdp, nu0, iru0; pr0 disallowed), estat,
#     margins, test, lincom, estimates, hausman
#   - PA: predict (default mu, rate, xb, nooffset, stdp, score), estat
#     (summarize, vce; ic disallowed), margins (stdp disallowed), test, lincom

test_that("xtnbreg postestimation: RE predict, estat, margins, marginsplot, test, and lincom", {
  res <- run_manual_example(
    c(
      'use "airacc.dta", clear',
      "quietly xtnbreg i_cnt inprog, exposure(pmiles)",
      "predict xb_def",
      "predict xb_nooff, xb nooffset",
      "predict stdp_hat, stdp",
      "predict nu0_hat, nu0",
      "predict iru0_hat, iru0",
      "predict pr0_0, pr0(0)",
      "predict pr0_1, pr0(1)",
      "predict pr0_0_1, pr0(0,1)",
      "predict pr0_ge2, pr0(2,.)",
      "gen double nu_diff = abs(nu0_hat - exp(xb_def))",
      "gen double iru_diff = abs(iru0_hat - exp(xb_nooff))",
      "gen double pr_part_diff = abs(pr0_0 + pr0_1 - pr0_0_1)",
      "gen double pr_tot_diff = abs(pr0_0_1 + pr0_ge2 - 1)",
      "quietly summarize xb_def",
      'display "XB_N=" r(N)',
      "quietly summarize stdp_hat",
      'display "STDP_MIN=" %12.8f r(min)',
      "quietly summarize nu_diff",
      'display "NU_DIFF_MAX=" %12.8f r(max)',
      "quietly summarize iru_diff",
      'display "IRU_DIFF_MAX=" %12.8f r(max)',
      "quietly summarize pr_part_diff",
      'display "PR_PART_MAX=" %12.8f r(max)',
      "quietly summarize pr_tot_diff",
      'display "PR_TOT_MAX=" %12.8f r(max)',
      'display "IC_START"',
      "estat ic",
      'display "IC_END"',
      'display "SUM_START"',
      "estat summarize",
      'display "SUM_END"',
      'display "VCE_START"',
      "estat vce",
      'display "VCE_END"',
      'display "MXB_START"',
      "margins, at(inprog=(0 1))",
      'display "MXB_END"',
      "marginsplot",
      'graph export "xtnbreg-re-margins.svg", replace',
      'display "MNU_START"',
      "margins, at(inprog=(0 1)) predict(nu0)",
      'display "MNU_END"',
      'display "MIRU_START"',
      "margins, at(inprog=(0 1)) predict(iru0)",
      'display "MIRU_END"',
      'display "MPR0_START"',
      "margins, at(inprog=(0 1)) predict(pr0(0))",
      'display "MPR0_END"',
      "capture noisily margins, at(inprog=(0 1)) predict(stdp)",
      'display "BAD_STDP_RC=" _rc',
      "test inprog = 0",
      'display "T_CHI2=" %10.4f r(chi2)',
      'display "T_DF=" r(df)',
      'display "T_P=" %10.6f r(p)',
      "lincom inprog, irr",
      'display "LC_EST=" %12.7f r(estimate)',
      'display "LC_SE=" %12.7f r(se)',
      'display "LC_P=" %10.6f r(p)'
    ),
    data = c("airacc")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "XB_N", 80, tol = 0)
  expect_gte(manual_num(res, "STDP_MIN"), 0)
  expect_manual_num_approx(res, "NU_DIFF_MAX", 0, tol = 1e-6)
  expect_manual_num_approx(res, "IRU_DIFF_MAX", 0, tol = 1e-6)
  expect_manual_num_approx(res, "PR_PART_MAX", 0, tol = 1e-6)
  expect_manual_num_approx(res, "PR_TOT_MAX", 0, tol = 1e-6)

  expect_manual_output_match(manual_section(res, "IC_START", "IC_END"), "\\bAIC\\b.*\\bBIC\\b")
  expect_manual_output_match(manual_section(res, "SUM_START", "SUM_END"), "inprog")
  expect_manual_output_match(manual_section(res, "VCE_START", "VCE_END"), "Covariance\\s+matrix")
  expect_manual_output_match(manual_section(res, "MXB_START", "MXB_END"), "Number\\s+of\\s+obs\\s+=\\s+80")
  expect_manual_output_match(manual_section(res, "MNU_START", "MNU_END"), "Number\\s+of\\s+obs\\s+=\\s+80")
  expect_manual_output_match(manual_section(res, "MIRU_START", "MIRU_END"), "Number\\s+of\\s+obs\\s+=\\s+80")
  expect_manual_output_match(manual_section(res, "MPR0_START", "MPR0_END"), "Number\\s+of\\s+obs\\s+=\\s+80")
  expect_manual_plot_saved(res, "xtnbreg-re-margins.svg")
  expect_true(manual_num(res, "BAD_STDP_RC") != 0, info = "stdp is not allowed with margins")

  # Matches [XT] xtnbreg Example 1 RE test/IRR statistics
  expect_manual_num_approx(res, "T_CHI2", 2.04, tol = 1e-2)
  expect_manual_num_approx(res, "T_DF", 1, tol = 0)
  expect_manual_num_approx(res, "T_P", 0.1532, tol = 1e-3)
  expect_manual_num_approx(res, "LC_EST", 0.911673, tol = 1e-3)
  expect_manual_num_approx(res, "LC_SE", 0.0590277, tol = 1e-3)
  expect_manual_num_approx(res, "LC_P", 0.153, tol = 1e-3)
})

test_that("xtnbreg postestimation: FE predict, estat, margins, test, lincom, and hausman", {
  res <- run_manual_example(
    c(
      'use "airacc.dta", clear',
      "quietly xtnbreg i_cnt inprog, exposure(pmiles)",
      "estimates store re_mod",
      "quietly xtnbreg i_cnt inprog, exposure(pmiles) fe",
      "estimates store fe_mod",
      "predict fe_xb",
      "predict fe_xb_nooff, xb nooffset",
      "predict fe_stdp, stdp",
      "predict fe_nu0, nu0",
      "predict fe_iru0, iru0",
      "gen double fe_nu_diff = abs(fe_nu0 - exp(fe_xb))",
      "gen double fe_iru_diff = abs(fe_iru0 - exp(fe_xb_nooff))",
      "quietly summarize fe_xb",
      'display "FE_N=" r(N)',
      "quietly summarize fe_nu_diff",
      'display "FE_NU_DIFF_MAX=" %12.8f r(max)',
      "quietly summarize fe_iru_diff",
      'display "FE_IRU_DIFF_MAX=" %12.8f r(max)',
      "capture noisily predict fe_pr0, pr0(0)",
      'display "BAD_FE_PR0_RC=" _rc',
      'display "FE_IC_START"',
      "estat ic",
      'display "FE_IC_END"',
      'display "FE_SUM_START"',
      "estat summarize",
      'display "FE_SUM_END"',
      'display "FE_VCE_START"',
      "estat vce",
      'display "FE_VCE_END"',
      'display "FE_M_START"',
      "margins, at(inprog=(0 1)) predict(nu0)",
      'display "FE_M_END"',
      'display "FE_MIRU_START"',
      "margins, at(inprog=(0 1)) predict(iru0)",
      'display "FE_MIRU_END"',
      "test inprog = 0",
      'display "FE_T_CHI2=" %10.4f r(chi2)',
      'display "FE_T_P=" %10.6f r(p)',
      "lincom inprog, irr",
      'display "FE_LC_EST=" %12.7f r(estimate)',
      'display "FE_LC_SE=" %12.7f r(se)',
      'display "H_START"',
      "hausman fe_mod re_mod",
      'display "H_END"',
      'display "H_DF=" r(df)'
    ),
    data = c("airacc")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "FE_N", 80, tol = 0)
  expect_manual_num_approx(res, "FE_NU_DIFF_MAX", 0, tol = 1e-6)
  expect_manual_num_approx(res, "FE_IRU_DIFF_MAX", 0, tol = 1e-6)
  expect_true(manual_num(res, "BAD_FE_PR0_RC") != 0, info = "pr0() is RE-only")

  expect_manual_output_match(manual_section(res, "FE_IC_START", "FE_IC_END"), "\\bAIC\\b.*\\bBIC\\b")
  expect_manual_output_match(manual_section(res, "FE_SUM_START", "FE_SUM_END"), "inprog")
  expect_manual_output_match(manual_section(res, "FE_VCE_START", "FE_VCE_END"), "Covariance\\s+matrix")
  expect_manual_output_match(manual_section(res, "FE_M_START", "FE_M_END"), "Number\\s+of\\s+obs\\s+=\\s+80")
  expect_manual_output_match(manual_section(res, "FE_MIRU_START", "FE_MIRU_END"), "Number\\s+of\\s+obs\\s+=\\s+80")

  # Matches [XT] xtnbreg Example 1 FE test/IRR statistics
  expect_manual_num_approx(res, "FE_T_CHI2", 2.11, tol = 1e-2)
  expect_manual_num_approx(res, "FE_T_P", 0.1463, tol = 1e-3)
  expect_manual_num_approx(res, "FE_LC_EST", 0.9062669, tol = 1e-3)
  expect_manual_num_approx(res, "FE_LC_SE", 0.0613917, tol = 1e-3)
  expect_manual_num_approx(res, "H_DF", 1, tol = 0)
})

test_that("xtnbreg postestimation: PA predict (mu, rate, xb, stdp, score), estat, margins, test, lincom", {
  res <- run_manual_example(
    c(
      'use "airacc.dta", clear',
      "quietly xtnbreg i_cnt inprog, exposure(pmiles) vce(robust) pa",
      "predict pa_mu",
      "predict pa_rate, rate",
      "predict pa_xb, xb",
      "predict pa_xb_nooff, xb nooffset",
      "predict pa_stdp, stdp",
      "predict pa_score, score",
      "gen double mu_diff = abs(pa_mu - exp(pa_xb))",
      "gen double rate_diff = abs(pa_rate - exp(pa_xb_nooff))",
      "quietly summarize pa_mu",
      'display "PA_N=" r(N)',
      "quietly summarize mu_diff",
      'display "PA_MU_DIFF_MAX=" %12.8f r(max)',
      "quietly summarize rate_diff",
      'display "PA_RATE_DIFF_MAX=" %12.8f r(max)',
      "quietly summarize pa_stdp",
      'display "PA_STDP_MIN=" %12.8f r(min)',
      "quietly summarize pa_score",
      'display "PA_SC_N=" r(N)',
      "capture noisily estat ic",
      'display "PA_IC_RC=" _rc',
      'display "PA_SUM_START"',
      "estat summarize",
      'display "PA_SUM_END"',
      'display "PA_VCE_START"',
      "estat vce",
      'display "PA_VCE_END"',
      'display "PA_MMU_START"',
      "margins, at(inprog=(0 1))",
      'display "PA_MMU_END"',
      'display "PA_MR_START"',
      "margins, at(inprog=(0 1)) predict(rate)",
      'display "PA_MR_END"',
      'display "PA_MXB_START"',
      "margins, at(inprog=(0 1)) predict(xb)",
      'display "PA_MXB_END"',
      "capture noisily margins, at(inprog=(0 1)) predict(stdp)",
      'display "PA_BAD_STDP_RC=" _rc',
      "capture noisily margins, at(inprog=(0 1)) predict(score)",
      'display "PA_BAD_SC_RC=" _rc',
      "test inprog = 0",
      'display "PA_T_CHI2=" %10.4f r(chi2)',
      'display "PA_T_P=" %10.6f r(p)',
      "lincom inprog, irr",
      'display "PA_LC_EST=" %12.7f r(estimate)',
      'display "PA_LC_SE=" %12.7f r(se)'
    ),
    data = c("airacc")
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "PA_N", 80, tol = 0)
  expect_manual_num_approx(res, "PA_MU_DIFF_MAX", 0, tol = 1e-6)
  expect_manual_num_approx(res, "PA_RATE_DIFF_MAX", 0, tol = 1e-6)
  expect_gte(manual_num(res, "PA_STDP_MIN"), 0)
  expect_manual_num_approx(res, "PA_SC_N", 80, tol = 0)
  expect_true(manual_num(res, "PA_IC_RC") != 0, info = "estat ic is not appropriate after xtnbreg, pa")

  expect_manual_output_match(manual_section(res, "PA_SUM_START", "PA_SUM_END"), "inprog")
  expect_manual_output_match(manual_section(res, "PA_VCE_START", "PA_VCE_END"), "Covariance\\s+matrix")
  expect_manual_output_match(manual_section(res, "PA_MMU_START", "PA_MMU_END"), "Number\\s+of\\s+obs\\s+=\\s+80")
  expect_manual_output_match(manual_section(res, "PA_MR_START", "PA_MR_END"), "Number\\s+of\\s+obs\\s+=\\s+80")
  expect_manual_output_match(manual_section(res, "PA_MXB_START", "PA_MXB_END"), "Number\\s+of\\s+obs\\s+=\\s+80")
  expect_true(manual_num(res, "PA_BAD_STDP_RC") != 0)
  expect_true(manual_num(res, "PA_BAD_SC_RC") != 0)

  # Matches [XT] xtnbreg Example 2 PA test/IRR statistics
  expect_manual_num_approx(res, "PA_T_CHI2", 1.28, tol = 1e-2)
  expect_manual_num_approx(res, "PA_T_P", 0.2571, tol = 1e-3)
  expect_manual_num_approx(res, "PA_LC_EST", 0.927275, tol = 1e-3)
  expect_manual_num_approx(res, "PA_LC_SE", 0.0617857, tol = 1e-3)
})
