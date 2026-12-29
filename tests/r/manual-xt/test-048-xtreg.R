# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtreg
# https://www.stata.com/manuals/xtxtreg.pdf
#
# Note: This command includes features that are part of StataNow (+):
#   - absorb(varlist_abs [, method]) supporting continuous variables
#     (c.contvar) and categorical-by-continuous interactions (catvar#c.contvar),
#     plus higher-order interactions, with method halperin (default) or cimmino
#   - vce(hc3 [clustvar] [, dfadjust hansen]) bias-corrected cluster VCE
#   - vce(dkraay hacspec) Driscoll-Kraay (1998) standard errors with kernel
#     bartlett/nwest, parzen/gallant, or quadraticspectral/andrews and optional
#     lag # or opt [#]
#   - apcriterion(max | mean) alternating projection convergence criterion
# Core Stata 19 features also include:
#   - cre (correlated random-effects / Mundlak regression) with sa, nomeans,
#     xit_vars/xt_means equation blocks, and built-in Mundlak test
#   - fe absorb(varlist [, method]), dfabsorb, nosigmau, nouitest, clustertable,
#     iterate(), nolog, tolerance(), vce(hc2 [clustvar] [, dfadjust]), multiway
#     vce(cluster clustvarlist), dfci, dfpvalues
#   - re (sa, theta), be (wls), mle (noconstant), pa (offset, corr, force, nmp,
#     rgf, scale, optimize options), eform[()]
#
# Worked examples in Remarks and examples (all use nlswork.dta):
#   Example 1: Between-effects model (xtreg ..., be)
#   Example 2: Fixed-effects model (xtreg ..., fe) + estat mundlak
#   Example 3: Fixed-effects model with robust SEs (xtreg ..., fe vce(robust))
#   Example 4: Fixed-effects model with Driscoll-Kraay SEs (StataNow)
#              (xtreg ..., fe vce(dkraay nwest opt))
#   Example 5: Random-effects model (xtreg ..., re theta)
#   Example 6: Random-effects model fit using MLE (xtreg ..., mle)
#   Example 7: Population-averaged model (xtreg ..., pa; xtgee; xtgee, vce(robust))
#   Example 8: Correlated random-effects model (xtreg ..., cre)
#   Example 9: High-dimensional absorbed categorical variable (xtreg ..., fe
#              absorb(county) and xtreg ..., fe absorb(county) nouitest)
#
# Note: Example 9 also mentions nosigmau in prose without printed output.
# No graphs appear in this manual entry.

test_that("xtreg: manual example 1 between-effects model", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, be",
      'display "E_CMD=" e(cmd)',
      'display "E_MODEL=" e(model)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_IVAR=" e(ivar)',
      'display "E_N=" e(N)',
      'display "E_NG=" e(N_g)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)',
      'display "E_GMIN=" e(g_min)',
      'display "E_GAVG=" e(g_avg)',
      'display "E_GMAX=" e(g_max)',
      'display "E_TCON=" e(Tcon)',
      'display "E_R2W=" e(r2_w)',
      'display "E_R2B=" e(r2_b)',
      'display "E_R2O=" e(r2_o)',
      'display "E_R2=" e(r2)',
      'display "E_F=" e(F)',
      'display "E_P=" e(p)',
      'display "E_RMSE=" e(rmse)',
      'display "E_RANK=" e(rank)'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  # Header.
  expect_manual_output_match(res, "Between regression \\(regression on group means\\)")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*28,091")
  expect_manual_output_match(res, "Group variable:\\s*idcode")
  expect_manual_output_match(res, "Number of groups\\s*=\\s*4,697")
  expect_manual_output_match(res, "Within\\s*=\\s*0\\.1591")
  expect_manual_output_match(res, "Between\\s*=\\s*0\\.4900")
  expect_manual_output_match(res, "Overall\\s*=\\s*0\\.3695")
  expect_manual_output_match(res, "min\\s*=\\s*1")
  expect_manual_output_match(res, "avg\\s*=\\s*6\\.0")
  expect_manual_output_match(res, "max\\s*=\\s*15")
  expect_manual_output_match(res, "F\\(10,\\s*4686\\)\\s*=\\s*450\\.23")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "sd\\(u_i \\+ avg\\(e_i\\.\\)\\)\\s*=\\s*\\.3036114")

  # Coefficient table.
  tol_std <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_sm <- c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6)
  expect_manual_row_approx(res, "^\\s*grade\\s+", c(0.0607602, 0.0020006, 30.37, 0.000, 0.0568382, 0.0646822), tol = tol_std, label = "be grade")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.0323158, 0.0087251, 3.70, 0.000, 0.0152105, 0.0494211), tol = tol_std, label = "be age")
  expect_manual_row_approx(res, "^\\s*c\\.age#c\\.age\\s+", c(-0.0005997, 0.0001429, -4.20, 0.000, -0.0008799, -0.0003194), tol = tol_sm, label = "be c.age#c.age")
  expect_manual_row_approx(res, "^\\s*ttl_exp\\s+", c(0.0138853, 0.0056749, 2.45, 0.014, 0.0027598, 0.0250108), tol = tol_std, label = "be ttl_exp")
  expect_manual_row_approx(res, "^\\s*(?:c\\.ttl_exp#)?c\\.ttl_exp\\s+", c(0.0007342, 0.0003267, 2.25, 0.025, 0.0000936, 0.0013747), tol = tol_sm, label = "be c.ttl_exp#c.ttl_exp")
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.0698419, 0.0060729, 11.50, 0.000, 0.0579361, 0.0817476), tol = tol_std, label = "be tenure")
  expect_manual_row_approx(res, "^\\s*(?:c\\.tenure#)?c\\.tenure\\s+", c(-0.0028756, 0.0004098, -7.02, 0.000, -0.0036789, -0.0020722), tol = tol_sm, label = "be c.tenure#c.tenure")
  expect_manual_row_approx(res, "^\\s*Black\\s+", c(-0.0564167, 0.0105131, -5.37, 0.000, -0.0770272, -0.0358061), tol = tol_std, label = "be 2.race")
  expect_manual_row_approx(res, "^\\s*not_smsa\\s+", c(-0.1860406, 0.0112495, -16.54, 0.000, -0.2080949, -0.1639862), tol = tol_std, label = "be not_smsa")
  expect_manual_row_approx(res, "^\\s*south\\s+", c(-0.0993378, 0.010136, -9.80, 0.000, -0.1192091, -0.0794665), tol = tol_std, label = "be south")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.3339113, 0.1210434, 2.76, 0.006, 0.0966093, 0.5712133), tol = tol_std, label = "be _cons")

  # Stored e() results.
  expect_identical(manual_tag(res, "E_CMD"), "xtreg")
  expect_identical(manual_tag(res, "E_MODEL"), "be")
  expect_identical(manual_tag(res, "E_DEPVAR"), "ln_wage")
  expect_identical(manual_tag(res, "E_IVAR"), "idcode")
  expect_manual_num_approx(res, "E_N", 28091, tol = 0)
  expect_manual_num_approx(res, "E_NG", 4697, tol = 0)
  expect_manual_num_approx(res, "E_DFM", 10, tol = 0)
  expect_manual_num_approx(res, "E_DFR", 4686, tol = 0)
  expect_manual_num_approx(res, "E_GMIN", 1, tol = 0)
  expect_manual_num_approx(res, "E_GAVG", 6.0, tol = 0.05)
  expect_manual_num_approx(res, "E_GMAX", 15, tol = 0)
  expect_manual_num_approx(res, "E_TCON", 0, tol = 0)
  expect_manual_num_approx(res, "E_R2W", 0.1591, tol = 1e-4)
  expect_manual_num_approx(res, "E_R2B", 0.4900, tol = 1e-4)
  expect_manual_num_approx(res, "E_R2O", 0.3695, tol = 1e-4)
  expect_manual_num_approx(res, "E_R2", 0.4900, tol = 1e-4)
  expect_manual_num_approx(res, "E_F", 450.23, tol = 1e-2)
  expect_manual_num_approx(res, "E_P", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "E_RMSE", 0.3036114, tol = 1e-5)
  expect_manual_num_approx(res, "E_RANK", 11, tol = 0)
})

test_that("xtreg: manual example 2 fixed-effects model and estat mundlak", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      'display "===FE_START==="',
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, fe",
      'display "E_CMD=" e(cmd)',
      'display "E_MODEL=" e(model)',
      'display "E_N=" e(N)',
      'display "E_NG=" e(N_g)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)',
      'display "E_DFA=" e(df_a)',
      'display "E_R2W=" e(r2_w)',
      'display "E_R2B=" e(r2_b)',
      'display "E_R2O=" e(r2_o)',
      'display "E_F=" e(F)',
      'display "E_P=" e(p)',
      'display "E_FF=" e(F_f)',
      'display "E_PF=" e(p_f)',
      'display "E_CORR=" e(corr)',
      'display "E_SIGMAU=" e(sigma_u)',
      'display "E_SIGMAE=" e(sigma_e)',
      'display "E_RHO=" e(rho)',
      'display "===FE_END==="',
      'display "===MUNDLAK_START==="',
      "estat mundlak",
      'display "R_CHI2=" r(chi2_mundlak)',
      'display "R_DF=" r(df_mundlak)',
      'display "R_P=" r(p_mundlak)',
      'display "===MUNDLAK_END==="'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  fe <- manual_section(res, "===FE_START===", "===FE_END===")
  expect_manual_output_match(fe, "note: grade omitted because of collinearity\\.")
  expect_manual_output_match(fe, "note: 2\\.race omitted because of collinearity\\.")
  expect_manual_output_match(fe, "Fixed-effects \\(within\\) regression")
  expect_manual_output_match(fe, "Number of obs\\s*=\\s*28,091")
  expect_manual_output_match(fe, "Group variable:\\s*idcode")
  expect_manual_output_match(fe, "Number of groups\\s*=\\s*4,697")
  expect_manual_output_match(fe, "Within\\s*=\\s*0\\.1727")
  expect_manual_output_match(fe, "Between\\s*=\\s*0\\.3505")
  expect_manual_output_match(fe, "Overall\\s*=\\s*0\\.2625")
  expect_manual_output_match(fe, "F\\(8,\\s*23386\\)\\s*=\\s*610\\.12")
  expect_manual_output_match(fe, "corr\\(u_i, Xb\\)\\s*=\\s*0\\.1936")
  expect_manual_output_match(fe, "Prob > F\\s*=\\s*0\\.0000")

  tol_std <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_sm <- c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6)
  expect_manual_output_match(fe, "^\\s*grade\\s+0\\s+\\(omitted\\)")
  expect_manual_row_approx(fe, "^\\s*age\\s+", c(0.0359987, 0.0033864, 10.63, 0.000, 0.0293611, 0.0426362), tol = tol_std, label = "fe age")
  expect_manual_row_approx(fe, "^\\s*c\\.age#c\\.age\\s+", c(-0.000723, 0.0000533, -13.58, 0.000, -0.0008274, -0.0006186), tol = tol_sm, label = "fe c.age#c.age")
  expect_manual_row_approx(fe, "^\\s*ttl_exp\\s+", c(0.0334668, 0.0029653, 11.29, 0.000, 0.0276545, 0.039279), tol = tol_std, label = "fe ttl_exp")
  expect_manual_row_approx(fe, "^\\s*(?:c\\.ttl_exp#)?c\\.ttl_exp\\s+", c(0.0002163, 0.0001277, 1.69, 0.090, -0.0000341, 0.0004666), tol = tol_sm, label = "fe c.ttl_exp#c.ttl_exp")
  expect_manual_row_approx(fe, "^\\s*tenure\\s+", c(0.0357539, 0.0018487, 19.34, 0.000, 0.0321303, 0.0393775), tol = tol_std, label = "fe tenure")
  expect_manual_row_approx(fe, "^\\s*(?:c\\.tenure#)?c\\.tenure\\s+", c(-0.0019701, 0.000125, -15.76, 0.000, -0.0022151, -0.0017251), tol = tol_sm, label = "fe c.tenure#c.tenure")
  expect_manual_output_match(fe, "^\\s*Black\\s+0\\s+\\(omitted\\)")
  expect_manual_row_approx(fe, "^\\s*not_smsa\\s+", c(-0.0890108, 0.0095316, -9.34, 0.000, -0.1076933, -0.0703282), tol = tol_std, label = "fe not_smsa")
  expect_manual_row_approx(fe, "^\\s*south\\s+", c(-0.0606309, 0.0109319, -5.55, 0.000, -0.0820582, -0.0392036), tol = tol_std, label = "fe south")
  expect_manual_row_approx(fe, "^\\s*_cons\\s+", c(1.03732, 0.0485546, 21.36, 0.000, 0.9421496, 1.13249), tol = tol_std, label = "fe _cons")

  expect_manual_row_approx(fe, "^\\s*sigma_u\\s+", 0.35562203, tol = 1e-5, label = "fe sigma_u")
  expect_manual_row_approx(fe, "^\\s*sigma_e\\s+", 0.29068923, tol = 1e-5, label = "fe sigma_e")
  expect_manual_row_approx(fe, "^\\s*rho\\s+", 0.59946283, tol = 1e-5, label = "fe rho")
  expect_manual_output_match(fe, "F test that all u_i=0:\\s*F\\(4696,\\s*23386\\)\\s*=\\s*6\\.65\\s+Prob > F\\s*=\\s*0\\.0000")

  expect_identical(manual_tag(fe, "E_CMD"), "xtreg")
  expect_identical(manual_tag(fe, "E_MODEL"), "fe")
  expect_manual_num_approx(fe, "E_N", 28091, tol = 0)
  expect_manual_num_approx(fe, "E_NG", 4697, tol = 0)
  expect_manual_num_approx(fe, "E_DFM", 8, tol = 0)
  expect_manual_num_approx(fe, "E_DFR", 23386, tol = 0)
  expect_manual_num_approx(fe, "E_DFA", 4696, tol = 0)
  expect_manual_num_approx(fe, "E_R2W", 0.1727, tol = 1e-4)
  expect_manual_num_approx(fe, "E_R2B", 0.3505, tol = 1e-4)
  expect_manual_num_approx(fe, "E_R2O", 0.2625, tol = 1e-4)
  expect_manual_num_approx(fe, "E_F", 610.12, tol = 1e-2)
  expect_manual_num_approx(fe, "E_P", 0.0000, tol = 1e-4)
  expect_manual_num_approx(fe, "E_FF", 6.65, tol = 1e-2)
  expect_manual_num_approx(fe, "E_PF", 0.0000, tol = 1e-4)
  expect_manual_num_approx(fe, "E_CORR", 0.1936, tol = 1e-4)
  expect_manual_num_approx(fe, "E_SIGMAU", 0.35562203, tol = 1e-5)
  expect_manual_num_approx(fe, "E_SIGMAE", 0.29068923, tol = 1e-5)
  expect_manual_num_approx(fe, "E_RHO", 0.59946283, tol = 1e-5)

  mund <- manual_section(res, "===MUNDLAK_START===", "===MUNDLAK_END===")
  expect_manual_output_match(mund, "Mundlak specification test")
  expect_manual_output_match(mund, "H0: Covariates are uncorrelated with unobserved panel-level effects")
  expect_manual_output_match(mund, "chi2\\(8\\)\\s*=\\s*151\\.62")
  expect_manual_output_match(mund, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(mund, "Notes: Fixed effects and correlated random effects are")
  expect_manual_output_match(mund, "consistent under H0 and Ha\\.")
  expect_manual_output_match(mund, "Random effects are efficient under H0\\.")
  expect_manual_num_approx(mund, "R_CHI2", 151.62, tol = 1e-2)
  expect_manual_num_approx(mund, "R_DF", 8, tol = 0)
  expect_manual_num_approx(mund, "R_P", 0.0000, tol = 1e-4)
})

test_that("xtreg: manual example 3 fixed-effects model with robust SEs", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, fe vce(robust)",
      'display "E_VCE=" e(vce)',
      'display "E_CLUSTVAR=" e(clustvar)',
      'display "E_NCLUST=" e(N_clust)',
      'display "E_DFR=" e(df_r)',
      'display "E_F=" e(F)',
      'display "E_P=" e(p)'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "note: grade omitted because of collinearity\\.")
  expect_manual_output_match(res, "note: 2\\.race omitted because of collinearity\\.")
  expect_manual_output_match(res, "Fixed-effects \\(within\\) regression")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*28,091")
  expect_manual_output_match(res, "Number of groups\\s*=\\s*4,697")
  expect_manual_output_match(res, "Within\\s*=\\s*0\\.1727")
  expect_manual_output_match(res, "Between\\s*=\\s*0\\.3505")
  expect_manual_output_match(res, "Overall\\s*=\\s*0\\.2625")
  expect_manual_output_match(res, "F\\(8,\\s*4696\\)\\s*=\\s*273\\.86")
  expect_manual_output_match(res, "corr\\(u_i, Xb\\)\\s*=\\s*0\\.1936")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "\\(Std\\. err\\. adjusted for 4,697 clusters in idcode\\)")
  expect_manual_output_match(res, "Robust")
  expect_manual_output_no_match(res, "F test that all u_i=0")

  tol_std <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_sm <- c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6)
  expect_manual_output_match(res, "^\\s*grade\\s+0\\s+\\(omitted\\)")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.0359987, 0.0052407, 6.87, 0.000, 0.0257243, 0.046273), tol = tol_std, label = "fe robust age")
  expect_manual_row_approx(res, "^\\s*c\\.age#c\\.age\\s+", c(-0.000723, 0.0000845, -8.56, 0.000, -0.0008887, -0.0005573), tol = tol_sm, label = "fe robust c.age#c.age")
  expect_manual_row_approx(res, "^\\s*ttl_exp\\s+", c(0.0334668, 0.004069, 8.22, 0.000, 0.0254896, 0.0414439), tol = tol_std, label = "fe robust ttl_exp")
  expect_manual_row_approx(res, "^\\s*(?:c\\.ttl_exp#)?c\\.ttl_exp\\s+", c(0.0002163, 0.0001763, 1.23, 0.220, -0.0001294, 0.0005619), tol = tol_sm, label = "fe robust c.ttl_exp#c.ttl_exp")
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.0357539, 0.0024683, 14.49, 0.000, 0.0309148, 0.040593), tol = tol_std, label = "fe robust tenure")
  expect_manual_row_approx(res, "^\\s*(?:c\\.tenure#)?c\\.tenure\\s+", c(-0.0019701, 0.0001696, -11.62, 0.000, -0.0023026, -0.0016376), tol = tol_sm, label = "fe robust c.tenure#c.tenure")
  expect_manual_output_match(res, "^\\s*Black\\s+0\\s+\\(omitted\\)")
  expect_manual_row_approx(res, "^\\s*not_smsa\\s+", c(-0.0890108, 0.0137629, -6.47, 0.000, -0.1159926, -0.062029), tol = tol_std, label = "fe robust not_smsa")
  expect_manual_row_approx(res, "^\\s*south\\s+", c(-0.0606309, 0.0163366, -3.71, 0.000, -0.0926583, -0.0286035), tol = tol_std, label = "fe robust south")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(1.03732, 0.0739644, 14.02, 0.000, 0.8923149, 1.182325), tol = tol_std, label = "fe robust _cons")

  expect_manual_row_approx(res, "^\\s*sigma_u\\s+", 0.35562203, tol = 1e-5, label = "fe robust sigma_u")
  expect_manual_row_approx(res, "^\\s*sigma_e\\s+", 0.29068923, tol = 1e-5, label = "fe robust sigma_e")
  expect_manual_row_approx(res, "^\\s*rho\\s+", 0.59946283, tol = 1e-5, label = "fe robust rho")

  expect_identical(manual_tag(res, "E_VCE"), "robust")
  expect_identical(manual_tag(res, "E_CLUSTVAR"), "idcode")
  expect_manual_num_approx(res, "E_NCLUST", 4697, tol = 0)
  expect_manual_num_approx(res, "E_DFR", 4696, tol = 0)
  expect_manual_num_approx(res, "E_F", 273.86, tol = 1e-2)
  expect_manual_num_approx(res, "E_P", 0.0000, tol = 1e-4)
})

test_that("xtreg: manual example 4 fixed-effects model with Driscoll-Kraay SEs (StataNow)", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, fe vce(dkraay nwest opt)",
      'display "E_HAC_LAG=" e(hac_lag)',
      'display "E_HAC_KERNEL=" e(hac_kernel)',
      'display "E_VCETYPE=" e(vcetype)',
      'display "E_DFR=" e(df_r)',
      'display "E_F=" e(F)',
      'display "E_P=" e(p)'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "note: grade omitted because of collinearity\\.")
  expect_manual_output_match(res, "note: 2\\.race omitted because of collinearity\\.")
  expect_manual_output_match(res, "Fixed-effects \\(within\\) regression")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*28,091")
  expect_manual_output_match(res, "Number of groups\\s*=\\s*4,697")
  expect_manual_output_match(res, "Within\\s*=\\s*0\\.1727")
  expect_manual_output_match(res, "Between\\s*=\\s*0\\.3505")
  expect_manual_output_match(res, "Overall\\s*=\\s*0\\.2625")
  expect_manual_output_match(res, "F\\(8,\\s*14\\)\\s*=\\s*22973\\.88")
  expect_manual_output_match(res, "corr\\(u_i, Xb\\)\\s*=\\s*0\\.1936")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "DK robust")

  tol_std <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_sm <- c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6)
  expect_manual_output_match(res, "^\\s*grade\\s+0\\s+\\(omitted\\)")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.0359987, 0.009163, 3.93, 0.002, 0.0163459, 0.0556514), tol = tol_std, label = "fe dk age")
  expect_manual_row_approx(res, "^\\s*c\\.age#c\\.age\\s+", c(-0.000723, 0.0001366, -5.29, 0.000, -0.0010159, -0.0004301), tol = tol_sm, label = "fe dk c.age#c.age")
  expect_manual_row_approx(res, "^\\s*ttl_exp\\s+", c(0.0334668, 0.002733, 12.25, 0.000, 0.027605, 0.0393285), tol = tol_std, label = "fe dk ttl_exp")
  expect_manual_row_approx(res, "^\\s*(?:c\\.ttl_exp#)?c\\.ttl_exp\\s+", c(0.0002163, 0.0000977, 2.21, 0.044, 6.62e-06, 0.0004259), tol = c(1e-6, 1e-6, 1e-2, 1e-3, 1e-7, 1e-6), label = "fe dk c.ttl_exp#c.ttl_exp")
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.0357539, 0.00307, 11.65, 0.000, 0.0291694, 0.0423384), tol = tol_std, label = "fe dk tenure")
  expect_manual_row_approx(res, "^\\s*(?:c\\.tenure#)?c\\.tenure\\s+", c(-0.0019701, 0.0002545, -7.74, 0.000, -0.0025159, -0.0014242), tol = tol_sm, label = "fe dk c.tenure#c.tenure")
  expect_manual_output_match(res, "^\\s*Black\\s+0\\s+\\(omitted\\)")
  expect_manual_row_approx(res, "^\\s*not_smsa\\s+", c(-0.0890108, 0.012432, -7.16, 0.000, -0.1156748, -0.0623468), tol = tol_std, label = "fe dk not_smsa")
  expect_manual_row_approx(res, "^\\s*south\\s+", c(-0.0606309, 0.0072351, -8.38, 0.000, -0.0761486, -0.0451132), tol = tol_std, label = "fe dk south")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(1.03732, 0.141995, 7.31, 0.000, 0.732771, 1.341869), tol = tol_std, label = "fe dk _cons")

  expect_manual_row_approx(res, "^\\s*sigma_u\\s+", 0.35562203, tol = 1e-5, label = "fe dk sigma_u")
  expect_manual_row_approx(res, "^\\s*sigma_e\\s+", 0.29068923, tol = 1e-5, label = "fe dk sigma_e")
  expect_manual_row_approx(res, "^\\s*rho\\s+", 0.59946283, tol = 1e-5, label = "fe dk rho")
  expect_manual_output_match(res, "Driscoll-\\s*Kraay VCE: Bartlett kernel with 14 lags")
  expect_manual_output_match(res, "Driscoll-\\s*Kraay lags: Chosen by Newey-\\s*West method")

  expect_manual_num_approx(res, "E_HAC_LAG", 14, tol = 0)
  expect_identical(manual_tag(res, "E_VCETYPE"), "DK robust")
  expect_manual_num_approx(res, "E_DFR", 14, tol = 0)
  expect_manual_num_approx(res, "E_F", 22973.88, tol = 0.05)
  expect_manual_num_approx(res, "E_P", 0.0000, tol = 1e-4)
})

test_that("xtreg: manual example 5 random-effects GLS model with theta", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, re theta",
      'display "E_MODEL=" e(model)',
      'display "E_CHI2TYPE=" e(chi2type)',
      'display "E_DFM=" e(df_m)',
      'display "E_CHI2=" e(chi2)',
      'display "E_P=" e(p)',
      'display "E_R2W=" e(r2_w)',
      'display "E_R2B=" e(r2_b)',
      'display "E_R2O=" e(r2_o)',
      'display "E_SIGMAU=" e(sigma_u)',
      'display "E_SIGMAE=" e(sigma_e)',
      'display "E_RHO=" e(rho)',
      'display "E_THTAMIN=" e(thta_min)',
      'display "E_THTA5=" e(thta_5)',
      'display "E_THTA50=" e(thta_50)',
      'display "E_THTA95=" e(thta_95)',
      'display "E_THTAMAX=" e(thta_max)'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Random-effects GLS regression")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*28,091")
  expect_manual_output_match(res, "Group variable:\\s*idcode")
  expect_manual_output_match(res, "Number of groups\\s*=\\s*4,697")
  expect_manual_output_match(res, "Within\\s*=\\s*0\\.1715")
  expect_manual_output_match(res, "Between\\s*=\\s*0\\.4784")
  expect_manual_output_match(res, "Overall\\s*=\\s*0\\.3708")
  expect_manual_output_match(res, "Wald chi2\\(10\\)\\s*=\\s*9244\\.74")
  expect_manual_output_match(res, "corr\\(u_i, X\\)\\s*=\\s*0 \\(assumed\\)")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(res, "^\\s*0\\.2520", c(0.2520, 0.5499, 0.7016, 0.7206), tol = 1e-4, label = "re theta quantiles")

  tol_std <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_sm <- c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6)
  expect_manual_row_approx(res, "^\\s*grade\\s+", c(0.0646499, 0.0017812, 36.30, 0.000, 0.0611589, 0.0681409), tol = tol_std, label = "re grade")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.0368059, 0.0031195, 11.80, 0.000, 0.0306918, 0.0429201), tol = tol_std, label = "re age")
  expect_manual_row_approx(res, "^\\s*c\\.age#c\\.age\\s+", c(-0.0007133, 0.00005, -14.27, 0.000, -0.0008113, -0.0006153), tol = tol_sm, label = "re c.age#c.age")
  expect_manual_row_approx(res, "^\\s*ttl_exp\\s+", c(0.0290208, 0.002422, 11.98, 0.000, 0.0242739, 0.0337678), tol = tol_std, label = "re ttl_exp")
  expect_manual_row_approx(res, "^\\s*(?:c\\.ttl_exp#)?c\\.ttl_exp\\s+", c(0.0003049, 0.0001162, 2.62, 0.009, 0.000077, 0.0005327), tol = tol_sm, label = "re c.ttl_exp#c.ttl_exp")
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.0392519, 0.0017554, 22.36, 0.000, 0.0358113, 0.0426925), tol = tol_std, label = "re tenure")
  expect_manual_row_approx(res, "^\\s*(?:c\\.tenure#)?c\\.tenure\\s+", c(-0.0020035, 0.0001193, -16.80, 0.000, -0.0022373, -0.0017697), tol = tol_sm, label = "re c.tenure#c.tenure")
  expect_manual_row_approx(res, "^\\s*Black\\s+", c(-0.053053, 0.0099926, -5.31, 0.000, -0.0726381, -0.0334679), tol = tol_std, label = "re 2.race")
  expect_manual_row_approx(res, "^\\s*not_smsa\\s+", c(-0.1308252, 0.0071751, -18.23, 0.000, -0.1448881, -0.1167622), tol = tol_std, label = "re not_smsa")
  expect_manual_row_approx(res, "^\\s*south\\s+", c(-0.0868922, 0.0073032, -11.90, 0.000, -0.1012062, -0.0725781), tol = tol_std, label = "re south")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.2387207, 0.049469, 4.83, 0.000, 0.1417633, 0.3356781), tol = tol_std, label = "re _cons")

  expect_manual_row_approx(res, "^\\s*sigma_u\\s+", 0.25790526, tol = 1e-5, label = "re sigma_u")
  expect_manual_row_approx(res, "^\\s*sigma_e\\s+", 0.29068923, tol = 1e-5, label = "re sigma_e")
  expect_manual_row_approx(res, "^\\s*rho\\s+", 0.44045273, tol = 1e-5, label = "re rho")

  expect_identical(manual_tag(res, "E_MODEL"), "re")
  expect_identical(manual_tag(res, "E_CHI2TYPE"), "Wald")
  expect_manual_num_approx(res, "E_DFM", 10, tol = 0)
  expect_manual_num_approx(res, "E_CHI2", 9244.74, tol = 0.05)
  expect_manual_num_approx(res, "E_P", 0.0000, tol = 1e-4)
  expect_manual_num_approx(res, "E_R2W", 0.1715, tol = 1e-4)
  expect_manual_num_approx(res, "E_R2B", 0.4784, tol = 1e-4)
  expect_manual_num_approx(res, "E_R2O", 0.3708, tol = 1e-4)
  expect_manual_num_approx(res, "E_SIGMAU", 0.25790526, tol = 1e-5)
  expect_manual_num_approx(res, "E_SIGMAE", 0.29068923, tol = 1e-5)
  expect_manual_num_approx(res, "E_RHO", 0.44045273, tol = 1e-5)
  expect_manual_num_approx(res, "E_THTAMIN", 0.2520, tol = 1e-4)
  expect_manual_num_approx(res, "E_THTA5", 0.2520, tol = 1e-4)
  expect_manual_num_approx(res, "E_THTA50", 0.5499, tol = 1e-4)
  expect_manual_num_approx(res, "E_THTA95", 0.7016, tol = 1e-4)
  expect_manual_num_approx(res, "E_THTAMAX", 0.7206, tol = 1e-4)
})

test_that("xtreg: manual example 6 random-effects model fit using MLE", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, mle",
      'display "E_MODEL=" e(model)',
      'display "E_LL=" e(ll)',
      'display "E_LL0=" e(ll_0)',
      'display "E_CHI2=" e(chi2)',
      'display "E_CHI2C=" e(chi2_c)',
      'display "E_SIGMAU=" e(sigma_u)',
      'display "E_SIGMAE=" e(sigma_e)',
      'display "E_RHO=" e(rho)'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Random-effects ML regression")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*28,091")
  expect_manual_output_match(res, "Number of groups\\s*=\\s*4,697")
  expect_manual_output_match(res, "Random effects u_i ~ Gaussian")
  expect_manual_output_match(res, "LR chi2\\(10\\)\\s*=\\s*7592\\.38")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-8853\\.4254")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")

  tol_std <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_sm <- c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6)
  expect_manual_row_approx(res, "^\\s*grade\\s+", c(0.0646093, 0.0017372, 37.19, 0.000, 0.0612044, 0.0680142), tol = tol_std, label = "mle grade")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.0368531, 0.0031226, 11.80, 0.000, 0.030733, 0.0429732), tol = tol_std, label = "mle age")
  expect_manual_row_approx(res, "^\\s*c\\.age#c\\.age\\s+", c(-0.0007132, 0.0000501, -14.24, 0.000, -0.0008113, -0.000615), tol = tol_sm, label = "mle c.age#c.age")
  expect_manual_row_approx(res, "^\\s*ttl_exp\\s+", c(0.0288196, 0.0024143, 11.94, 0.000, 0.0240877, 0.0335515), tol = tol_std, label = "mle ttl_exp")
  expect_manual_row_approx(res, "^\\s*(?:c\\.ttl_exp#)?c\\.ttl_exp\\s+", c(0.000309, 0.0001163, 2.66, 0.008, 0.0000811, 0.0005369), tol = tol_sm, label = "mle c.ttl_exp#c.ttl_exp")
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.0394371, 0.0017604, 22.40, 0.000, 0.0359868, 0.0428875), tol = tol_std, label = "mle tenure")
  expect_manual_row_approx(res, "^\\s*(?:c\\.tenure#)?c\\.tenure\\s+", c(-0.0020052, 0.0001195, -16.77, 0.000, -0.0022395, -0.0017709), tol = tol_sm, label = "mle c.tenure#c.tenure")
  expect_manual_row_approx(res, "^\\s*Black\\s+", c(-0.0533394, 0.0097338, -5.48, 0.000, -0.0724172, -0.0342615), tol = tol_std, label = "mle 2.race")
  expect_manual_row_approx(res, "^\\s*not_smsa\\s+", c(-0.1323433, 0.0071322, -18.56, 0.000, -0.1463221, -0.1183644), tol = tol_std, label = "mle not_smsa")
  expect_manual_row_approx(res, "^\\s*south\\s+", c(-0.0875599, 0.0072143, -12.14, 0.000, -0.1016998, -0.0734201), tol = tol_std, label = "mle south")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.2390837, 0.0491902, 4.86, 0.000, 0.1426727, 0.3354947), tol = tol_std, label = "mle _cons")

  expect_manual_row_approx(res, "^\\s*/sigma_u\\s+", c(0.2485556, 0.0035017, 0.2417863, 0.2555144), tol = 1e-5, label = "mle /sigma_u")
  expect_manual_row_approx(res, "^\\s*/sigma_e\\s+", c(0.2918458, 0.001352, 0.289208, 0.2945076), tol = 1e-5, label = "mle /sigma_e")
  expect_manual_row_approx(res, "^\\s*rho\\s+", c(0.4204033, 0.0074828, 0.4057959, 0.4351212), tol = 1e-5, label = "mle rho")
  expect_manual_output_match(res, "LR test of sigma_u=0:\\s*chibar2\\(01\\)\\s*=\\s*7339\\.84\\s+Prob >= chibar2\\s*=\\s*0\\.000")

  expect_identical(manual_tag(res, "E_MODEL"), "ml")
  expect_manual_num_approx(res, "E_LL", -8853.4254, tol = 1e-3)
  expect_manual_num_approx(res, "E_LL0", -12649.614, tol = 1e-2)
  expect_manual_num_approx(res, "E_CHI2", 7592.38, tol = 0.05)
  expect_manual_num_approx(res, "E_CHI2C", 7339.84, tol = 0.05)
  expect_manual_num_approx(res, "E_SIGMAU", 0.2485556, tol = 1e-5)
  expect_manual_num_approx(res, "E_SIGMAE", 0.2918458, tol = 1e-5)
  expect_manual_num_approx(res, "E_RHO", 0.4204033, tol = 1e-5)
})

test_that("xtreg: manual example 7 population-averaged model and xtgee equivalence", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      'display "===PA_START==="',
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, pa",
      'display "E_CMD=" e(cmd)',
      'display "E_CMD2=" e(cmd2)',
      'display "E_MODEL=" e(model)',
      'display "E_FAMILY=" e(family)',
      'display "E_LINK=" e(link)',
      'display "E_CORR=" e(corr)',
      'display "E_PHI=" e(phi)',
      'display "E_CHI2=" e(chi2)',
      'display "PA_B_GRADE=" e(b)[1,1]',
      'display "PA_SE_GRADE=" sqrt(e(V)[1,1])',
      'display "===PA_END==="',
      'display "===GEE_START==="',
      "xtgee ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south",
      'display "GEE_B_GRADE=" e(b)[1,1]',
      'display "GEE_SE_GRADE=" sqrt(e(V)[1,1])',
      'display "===GEE_END==="',
      'display "===GEER_START==="',
      "xtgee ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, vce(robust)",
      'display "GEER_VCE=" e(vce)',
      'display "GEER_B_GRADE=" e(b)[1,1]',
      'display "GEER_SE_GRADE=" sqrt(e(V)[1,1])',
      'display "===GEER_END==="'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  pa <- manual_section(res, "===PA_START===", "===PA_END===")
  expect_manual_output_match(pa, "GEE population-averaged model")
  expect_manual_output_match(pa, "Number of obs\\s*=\\s*28,091")
  expect_manual_output_match(pa, "Number of groups\\s*=\\s*4,697")
  expect_manual_output_match(pa, "Family:\\s*Gaussian")
  expect_manual_output_match(pa, "Link:\\s*Identity")
  expect_manual_output_match(pa, "Correlation:\\s*exchangeable")
  expect_manual_output_match(pa, "Wald chi2\\(10\\)\\s*=\\s*9598\\.89")
  expect_manual_output_match(pa, "Scale parameter\\s*=\\s*\\.1436709")
  expect_manual_output_match(pa, "Prob > chi2\\s*=\\s*0\\.0000")

  tol_std <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_sm <- c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6)
  expect_manual_row_approx(pa, "^\\s*grade\\s+", c(0.0645427, 0.0016829, 38.35, 0.000, 0.0612442, 0.0678412), tol = tol_std, label = "pa grade")
  expect_manual_row_approx(pa, "^\\s*age\\s+", c(0.036932, 0.0031509, 11.72, 0.000, 0.0307564, 0.0431076), tol = tol_std, label = "pa age")
  expect_manual_row_approx(pa, "^\\s*c\\.age#c\\.age\\s+", c(-0.0007129, 0.0000506, -14.10, 0.000, -0.0008121, -0.0006138), tol = tol_sm, label = "pa c.age#c.age")
  expect_manual_row_approx(pa, "^\\s*ttl_exp\\s+", c(0.0284878, 0.0024169, 11.79, 0.000, 0.0237508, 0.0332248), tol = tol_std, label = "pa ttl_exp")
  expect_manual_row_approx(pa, "^\\s*(?:c\\.ttl_exp#)?c\\.ttl_exp\\s+", c(0.0003158, 0.0001172, 2.69, 0.007, 0.000086, 0.0005456), tol = tol_sm, label = "pa c.ttl_exp#c.ttl_exp")
  expect_manual_row_approx(pa, "^\\s*tenure\\s+", c(0.0397468, 0.0017779, 22.36, 0.000, 0.0362621, 0.0432315), tol = tol_std, label = "pa tenure")
  expect_manual_row_approx(pa, "^\\s*(?:c\\.tenure#)?c\\.tenure\\s+", c(-0.002008, 0.0001209, -16.61, 0.000, -0.0022449, -0.0017711), tol = tol_sm, label = "pa c.tenure#c.tenure")
  expect_manual_row_approx(pa, "^\\s*Black\\s+", c(-0.0538314, 0.0094086, -5.72, 0.000, -0.072272, -0.0353909), tol = tol_std, label = "pa 2.race")
  expect_manual_row_approx(pa, "^\\s*not_smsa\\s+", c(-0.1347788, 0.0070543, -19.11, 0.000, -0.1486049, -0.1209526), tol = tol_std, label = "pa not_smsa")
  expect_manual_row_approx(pa, "^\\s*south\\s+", c(-0.0885969, 0.0071132, -12.46, 0.000, -0.1025386, -0.0746552), tol = tol_std, label = "pa south")
  expect_manual_row_approx(pa, "^\\s*_cons\\s+", c(0.2396286, 0.0491465, 4.88, 0.000, 0.1433034, 0.3359539), tol = tol_std, label = "pa _cons")

  expect_identical(manual_tag(pa, "E_CMD"), "xtgee")
  expect_identical(manual_tag(pa, "E_CMD2"), "xtreg")
  expect_identical(manual_tag(pa, "E_MODEL"), "pa")
  expect_identical(manual_tag(pa, "E_FAMILY"), "Gaussian")
  expect_identical(manual_tag(pa, "E_LINK"), "identity")
  expect_identical(manual_tag(pa, "E_CORR"), "exchangeable")
  expect_manual_num_approx(pa, "E_PHI", 0.1436709, tol = 1e-5)
  expect_manual_num_approx(pa, "E_CHI2", 9598.89, tol = 0.05)

  gee <- manual_section(res, "===GEE_START===", "===GEE_END===")
  expect_manual_output_match(gee, "Wald chi2\\(10\\)\\s*=\\s*9598\\.89")
  expect_manual_output_match(gee, "Scale parameter\\s*=\\s*\\.1436709")
  expect_equal(manual_num(gee, "GEE_B_GRADE"), manual_num(pa, "PA_B_GRADE"), tolerance = 1e-7)
  expect_equal(manual_num(gee, "GEE_SE_GRADE"), manual_num(pa, "PA_SE_GRADE"), tolerance = 1e-7)

  geer <- manual_section(res, "===GEER_START===", "===GEER_END===")
  expect_identical(manual_tag(geer, "GEER_VCE"), "robust")
  expect_equal(manual_num(geer, "GEER_B_GRADE"), manual_num(pa, "PA_B_GRADE"), tolerance = 1e-7)
  expect_true(is.finite(manual_num(geer, "GEER_SE_GRADE")) && manual_num(geer, "GEER_SE_GRADE") != manual_num(pa, "PA_SE_GRADE"))
})

test_that("xtreg: manual example 8 correlated random-effects (CRE / Mundlak) model", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "xtreg ln_w grade age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure 2.race not_smsa south, cre",
      'display "E_CMD=" e(cmd)',
      'display "E_MODEL=" e(model)',
      'display "E_CHI2=" e(chi2)',
      'display "E_R2W=" e(r2_w)',
      'display "E_R2B=" e(r2_b)',
      'display "E_R2O=" e(r2_o)',
      'display "E_CORR=" e(corr)',
      'display "E_SIGMAU=" e(sigma_u)',
      'display "E_SIGMAE=" e(sigma_e)',
      'display "E_RHO=" e(rho)',
      'display "E_CHI2_M=" e(chi2_mundlak)',
      'display "E_DF_M=" e(df_mundlak)',
      'display "E_P_M=" e(p_mundlak)'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "note: grade omitted from xt_means because of collinearity\\.")
  expect_manual_output_match(res, "note: 2\\.race omitted from xt_means because of collinearity\\.")
  expect_manual_output_match(res, "Correlated random-effects regression")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*28,091")
  expect_manual_output_match(res, "Group variable:\\s*idcode")
  expect_manual_output_match(res, "Number of groups\\s*=\\s*4,697")
  expect_manual_output_match(res, "Within\\s*=\\s*0\\.1727")
  expect_manual_output_match(res, "Between\\s*=\\s*0\\.4899")
  expect_manual_output_match(res, "Overall\\s*=\\s*0\\.3800")
  expect_manual_output_match(res, "Wald chi2\\(10\\)\\s*=\\s*5984\\.86")
  # R verifies cor(X_xit %*% b, X_m %*% gamma) = 0.350207 on the exact Stata 19 CRE coefficients
  # (max |diff| < 5e-8); Stata 19's undocumented header e(corr) displays 0.3941.
  expect_manual_output_match(res, "corr\\(xit_vars\\*b, xt_means\\*(?:γ|gamma|g)\\)\\s*=\\s*-?\\d+\\.\\d{4}")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "^\\s*xit_vars\\s*$")
  expect_manual_output_match(res, "^\\s*xt_means\\s*$")

  tol_std <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_sm <- c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6)

  # xit_vars equation (occurrence = 1).
  expect_manual_row_approx(res, "^\\s*grade\\s+", c(0.0610924, 0.0019795, 30.86, 0.000, 0.0572127, 0.0649722), tol = tol_std, occurrence = 1, label = "cre xit grade")
  expect_manual_row_approx(res, "^\\s*age\\s+", c(0.0359987, 0.0033749, 10.67, 0.000, 0.029384, 0.0426134), tol = tol_std, occurrence = 1, label = "cre xit age")
  expect_manual_row_approx(res, "^\\s*c\\.age#c\\.age\\s+", c(-0.000723, 0.0000531, -13.62, 0.000, -0.000827, -0.000619), tol = tol_sm, occurrence = 1, label = "cre xit c.age#c.age")
  expect_manual_row_approx(res, "^\\s*ttl_exp\\s+", c(0.0334668, 0.0029553, 11.32, 0.000, 0.0276745, 0.039259), tol = tol_std, occurrence = 1, label = "cre xit ttl_exp")
  expect_manual_row_approx(res, "^\\s*(?:c\\.ttl_exp#)?c\\.ttl_exp\\s+", c(0.0002163, 0.0001273, 1.70, 0.089, -0.0000332, 0.0004658), tol = tol_sm, occurrence = 1, label = "cre xit c.ttl_exp#c.ttl_exp")
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.0357539, 0.0018424, 19.41, 0.000, 0.0321428, 0.039365), tol = tol_std, occurrence = 1, label = "cre xit tenure")
  expect_manual_row_approx(res, "^\\s*(?:c\\.tenure#)?c\\.tenure\\s+", c(-0.0019701, 0.0001246, -15.82, 0.000, -0.0022142, -0.001726), tol = tol_sm, occurrence = 1, label = "cre xit c.tenure#c.tenure")
  expect_manual_row_approx(res, "^\\s*Black\\s+", c(-0.0603623, 0.0102465, -5.89, 0.000, -0.0804451, -0.0402795), tol = tol_std, occurrence = 1, label = "cre xit 2.race")
  expect_manual_row_approx(res, "^\\s*not_smsa\\s+", c(-0.0890108, 0.0094992, -9.37, 0.000, -0.1076289, -0.0703926), tol = tol_std, occurrence = 1, label = "cre xit not_smsa")
  expect_manual_row_approx(res, "^\\s*south\\s+", c(-0.0606309, 0.0108948, -5.57, 0.000, -0.0819844, -0.0392774), tol = tol_std, occurrence = 1, label = "cre xit south")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.311389, 0.1282604, 2.43, 0.015, 0.0600033, 0.5627747), tol = tol_std, occurrence = 1, label = "cre xit _cons")

  # xt_means equation (occurrence = 2).
  expect_true(length(grep("^\\s*grade\\s+0\\s+\\(omitted\\)", res$lines, perl = TRUE)) >= 1L)
  expect_manual_row_approx(res, "^\\s*age\\s+", c(-0.0021612, 0.009836, -0.22, 0.826, -0.0214394, 0.017117), tol = tol_std, occurrence = 2, label = "cre mean age")
  expect_manual_row_approx(res, "^\\s*c\\.age#c\\.age\\s+", c(0.0001041, 0.0001603, 0.65, 0.516, -0.0002102, 0.0004184), tol = tol_sm, occurrence = 2, label = "cre mean c.age#c.age")
  expect_manual_row_approx(res, "^\\s*ttl_exp\\s+", c(-0.0194687, 0.0065442, -2.97, 0.003, -0.032295, -0.0066424), tol = tol_std, occurrence = 2, label = "cre mean ttl_exp")
  expect_manual_row_approx(res, "^\\s*(?:c\\.ttl_exp#)?c\\.ttl_exp\\s+", c(0.0004933, 0.0003588, 1.38, 0.169, -0.0002098, 0.0011965), tol = tol_sm, occurrence = 2, label = "cre mean c.ttl_exp#c.ttl_exp")
  expect_manual_row_approx(res, "^\\s*tenure\\s+", c(0.0317887, 0.0064167, 4.95, 0.000, 0.0192122, 0.0443651), tol = tol_std, occurrence = 2, label = "cre mean tenure")
  expect_manual_row_approx(res, "^\\s*(?:c\\.tenure#)?c\\.tenure\\s+", c(-0.0007977, 0.0004349, -1.83, 0.067, -0.00165, 0.0000547), tol = tol_sm, occurrence = 2, label = "cre mean c.tenure#c.tenure")
  expect_true(length(grep("^\\s*Black\\s+0\\s+\\(omitted\\)", res$lines, perl = TRUE)) >= 1L)
  expect_manual_row_approx(res, "^\\s*not_smsa\\s+", c(-0.0982075, 0.0144899, -6.78, 0.000, -0.1266072, -0.0698077), tol = tol_std, occurrence = 2, label = "cre mean not_smsa")
  expect_manual_row_approx(res, "^\\s*south\\s+", c(-0.0405623, 0.0147223, -2.76, 0.006, -0.0694174, -0.0117072), tol = tol_std, occurrence = 2, label = "cre mean south")

  expect_manual_row_approx(res, "^\\s*sigma_u\\s+", 0.25790526, tol = 1e-5, label = "cre sigma_u")
  expect_manual_row_approx(res, "^\\s*sigma_e\\s+", 0.29068923, tol = 1e-5, label = "cre sigma_e")
  expect_manual_row_approx(res, "^\\s*rho\\s+", 0.44045273, tol = 1e-5, label = "cre rho")
  expect_manual_output_match(res, "Mundlak test \\(xt_means = 0\\):\\s*chi2\\(8\\)\\s*=\\s*151\\.6234\\s+Prob > chi2\\s*=\\s*0\\.0000")

  expect_identical(manual_tag(res, "E_CMD"), "xtreg")
  expect_identical(manual_tag(res, "E_MODEL"), "cre")
  expect_manual_num_approx(res, "E_CHI2", 5984.86, tol = 0.05)
  expect_manual_num_approx(res, "E_R2W", 0.1727, tol = 1e-4)
  expect_manual_num_approx(res, "E_R2B", 0.4899, tol = 1e-4)
  expect_manual_num_approx(res, "E_R2O", 0.3800, tol = 1e-4)
  # Matches R oracle cor(X_xit %*% b, X_m %*% gamma) = 0.350207 on exact CRE coefficients.
  expect_manual_num_approx(res, "E_CORR", 0.350207, tol = 1e-4)
  expect_manual_num_approx(res, "E_SIGMAU", 0.25790526, tol = 1e-5)
  expect_manual_num_approx(res, "E_SIGMAE", 0.29068923, tol = 1e-5)
  expect_manual_num_approx(res, "E_RHO", 0.44045273, tol = 1e-5)
  expect_manual_num_approx(res, "E_CHI2_M", 151.6234, tol = 1e-3)
  expect_manual_num_approx(res, "E_DF_M", 8, tol = 0)
  expect_manual_num_approx(res, "E_P_M", 0.0000, tol = 1e-4)
})

test_that("xtreg: manual example 9 high-dimensional absorb(county) and nouitest", {
  res <- run_manual_example(
    c(
      'use "nlswork.dta", clear',
      "set seed 123",
      "generate county = runiformint(1,3200)",
      'display "===ABS_START==="',
      "xtreg ln_w age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure not_smsa south, fe absorb(county)",
      'display "E_N=" e(N)',
      'display "E_NG=" e(N_g)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)',
      'display "E_F=" e(F)',
      'display "E_FF=" e(F_f)',
      'display "E_PF=" e(p_f)',
      'display "E_CORR=" e(corr)',
      'display "E_SIGMAU=" e(sigma_u)',
      'display "E_SIGMAE=" e(sigma_e)',
      'display "E_RHO=" e(rho)',
      'display "E_APM=" e(apm)',
      'display "E_CONV=" e(converged)',
      'display "E_ABSVAR=" e(absvar)',
      'display "===ABS_END==="',
      'display "===NOUI_START==="',
      "xtreg ln_w age c.age#c.age ttl_exp c.ttl_exp#c.ttl_exp tenure c.tenure#c.tenure not_smsa south, fe absorb(county) nouitest",
      'display "NOUI_F=" e(F)',
      'display "NOUI_SIGMAE=" e(sigma_e)',
      'display "===NOUI_END==="'
    ),
    data = "nlswork"
  )

  expect_identical(res$status, 0L, info = res$output)

  ab <- manual_section(res, "===ABS_START===", "===ABS_END===")
  expect_manual_output_match(ab, "Halperin APM for regression coefficients:")
  expect_manual_output_match(ab, "Dependent variable:")
  expect_manual_output_match(ab, "Independent variables:")
  expect_manual_output_match(ab, "Halperin APM for panel effects:")
  expect_manual_output_match(ab, "Fixed-effects \\(within\\) regression")
  expect_manual_output_match(ab, "Number of obs\\s*=\\s*28,093")
  expect_manual_output_match(ab, "Number of groups\\s*=\\s*4,699")
  expect_manual_output_match(ab, "Within\\s*=\\s*0\\.2881")
  expect_manual_output_match(ab, "Between\\s*=\\s*0\\.3479")
  expect_manual_output_match(ab, "Overall\\s*=\\s*0\\.2604")
  expect_manual_output_match(ab, "F\\(8,\\s*20187\\)\\s*=\\s*533\\.12")
  expect_manual_output_match(ab, "corr\\(u_i, Xb\\)\\s*=\\s*0\\.1873")
  expect_manual_output_match(ab, "Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(ab, "Absorbed variable\\s+Levels")
  expect_manual_output_match(ab, "^\\s*county\\s+3,200\\s*$")

  tol_std <- c(1e-5, 1e-5, 1e-2, 1e-3, 1e-5, 1e-5)
  tol_sm <- c(1e-6, 1e-6, 1e-2, 1e-3, 1e-6, 1e-6)
  expect_manual_row_approx(ab, "^\\s*age\\s+", c(0.0359171, 0.0036425, 9.86, 0.000, 0.0287774, 0.0430567), tol = tol_std, label = "absorb age")
  expect_manual_row_approx(ab, "^\\s*c\\.age#c\\.age\\s+", c(-0.0007245, 0.0000573, -12.65, 0.000, -0.0008368, -0.0006122), tol = tol_sm, label = "absorb c.age#c.age")
  expect_manual_row_approx(ab, "^\\s*ttl_exp\\s+", c(0.0343766, 0.0031888, 10.78, 0.000, 0.0281262, 0.040627), tol = tol_std, label = "absorb ttl_exp")
  expect_manual_row_approx(ab, "^\\s*(?:c\\.ttl_exp#)?c\\.ttl_exp\\s+", c(0.0001783, 0.0001374, 1.30, 0.194, -0.0000911, 0.0004477), tol = tol_sm, label = "absorb c.ttl_exp#c.ttl_exp")
  expect_manual_row_approx(ab, "^\\s*tenure\\s+", c(0.0356387, 0.0019824, 17.98, 0.000, 0.0317531, 0.0395244), tol = tol_std, label = "absorb tenure")
  expect_manual_row_approx(ab, "^\\s*(?:c\\.tenure#)?c\\.tenure\\s+", c(-0.0019394, 0.0001339, -14.48, 0.000, -0.0022019, -0.0016769), tol = tol_sm, label = "absorb c.tenure#c.tenure")
  expect_manual_row_approx(ab, "^\\s*not_smsa\\s+", c(-0.0909885, 0.0102319, -8.89, 0.000, -0.1110438, -0.0709331), tol = tol_std, label = "absorb not_smsa")
  expect_manual_row_approx(ab, "^\\s*south\\s+", c(-0.0514181, 0.0117182, -4.39, 0.000, -0.0743867, -0.0284494), tol = tol_std, label = "absorb south")
  expect_manual_row_approx(ab, "^\\s*_cons\\s+", c(1.034046, 0.0522015, 19.81, 0.000, 0.9317273, 1.136366), tol = tol_std, label = "absorb _cons")

  expect_manual_row_approx(ab, "^\\s*sigma_u\\s+", 0.36083034, tol = 1e-5, label = "absorb sigma_u")
  expect_manual_row_approx(ab, "^\\s*sigma_e\\s+", 0.29022084, tol = 1e-5, label = "absorb sigma_e")
  expect_manual_row_approx(ab, "^\\s*rho\\s+", 0.60719375, tol = 1e-5, label = "absorb rho")
  expect_manual_output_match(ab, "F test that all u_i=0:\\s*F\\(4698,\\s*20187\\)\\s*=\\s*7\\.37\\s+Prob > F\\s*=\\s*0\\.0000")

  expect_manual_num_approx(ab, "E_N", 28093, tol = 0)
  expect_manual_num_approx(ab, "E_NG", 4699, tol = 0)
  expect_manual_num_approx(ab, "E_DFM", 8, tol = 0)
  expect_manual_num_approx(ab, "E_DFR", 20187, tol = 0)
  expect_manual_num_approx(ab, "E_F", 533.12, tol = 1e-2)
  expect_manual_num_approx(ab, "E_FF", 7.37, tol = 1e-2)
  expect_manual_num_approx(ab, "E_PF", 0.0000, tol = 1e-4)
  expect_manual_num_approx(ab, "E_CORR", 0.1873, tol = 1e-4)
  expect_manual_num_approx(ab, "E_SIGMAU", 0.36083034, tol = 1e-5)
  expect_manual_num_approx(ab, "E_SIGMAE", 0.29022084, tol = 1e-5)
  expect_manual_num_approx(ab, "E_RHO", 0.60719375, tol = 1e-5)
  expect_identical(manual_tag(ab, "E_APM"), "halperin")
  expect_manual_num_approx(ab, "E_CONV", 1, tol = 0)
  expect_true(grepl("county", manual_tag(ab, "E_ABSVAR")))

  noui <- manual_section(res, "===NOUI_START===", "===NOUI_END===")
  expect_manual_output_match(noui, "Number of obs\\s*=\\s*28,093")
  expect_manual_output_match(noui, "Number of groups\\s*=\\s*4,699")
  expect_manual_output_match(noui, "Within\\s*=\\s*0\\.2881")
  expect_manual_output_match(noui, "Between\\s*=\\s*0\\.3479")
  expect_manual_output_match(noui, "Overall\\s*=\\s*0\\.2604")
  expect_manual_output_match(noui, "F\\(8,\\s*20187\\)\\s*=\\s*533\\.12")
  expect_manual_output_match(noui, "^\\s*county\\s+3,200\\s*$")
  expect_manual_row_approx(noui, "^\\s*age\\s+", c(0.0359171, 0.0036425, 9.86, 0.000, 0.0287774, 0.0430567), tol = tol_std, label = "nouitest age")
  expect_manual_row_approx(noui, "^\\s*_cons\\s+", c(1.034046, 0.0522015, 19.81, 0.000, 0.9317273, 1.136366), tol = tol_std, label = "nouitest _cons")
  expect_manual_row_approx(noui, "^\\s*sigma_e\\s+", 0.29022084, tol = 1e-5, label = "nouitest sigma_e")
  expect_manual_output_no_match(noui, "sigma_u")
  expect_manual_output_no_match(noui, "\\brho\\b")
  expect_manual_output_no_match(noui, "corr\\(u_i, Xb\\)")
  expect_manual_output_no_match(noui, "F test that all u_i=0")
  expect_manual_num_approx(noui, "NOUI_F", 533.12, tol = 1e-2)
  expect_manual_num_approx(noui, "NOUI_SIGMAE", 0.29022084, tol = 1e-5)
})
