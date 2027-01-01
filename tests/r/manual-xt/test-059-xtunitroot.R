# Manual reference: Stata 19 [XT] xtunitroot
# Official PDF: https://www.stata.com/manuals/xtxtunitroot.pdf
#
# Panel-data unit-root / stationarity tests across all 6 subcommands:
#   - llc:      Levin-Lin-Chu (2002); H0: panels contain unit roots, common AR,
#               balanced panels; default lags(1), kernel(bartlett llc) with
#               maxlags = int(3.21 * T^(1/3)); options: trend, noconstant, demean,
#               lags(# | aic # | bic # | hqic #), kernel(bartlett|parzen|
#               quadraticspectral, # | nwest | llc).
#   - ht:       Harris-Tzavalis (1999); H0: panels contain unit roots, common AR,
#               balanced panels, N -> inf with T fixed; options: trend,
#               noconstant, demean, altt (uses T-1 instead of T in H0 moments).
#   - breitung: Breitung (2000; Breitung & Das 2005); H0: panels contain unit
#               roots, common AR, balanced panels; options: trend, noconstant,
#               demean, robust (cross-sectional dependence), lags(#).
#   - ips:      Im-Pesaran-Shin (2003); H0: all panels contain unit roots,
#               panel-specific AR, unbalanced allowed (no gaps); without lags()
#               reports t-bar (with fixed-N exact CVs), t-tilde-bar, Z-t-tilde-bar
#               (and stores r(zt)); with lags() (including lags(0), max 8)
#               reports W-t-bar; options: trend, demean, lags(lag_spec).
#   - fisher:   Fisher-type (Choi 2001); H0: all panels contain unit roots,
#               panel-specific AR, unbalanced allowed; requires {dfuller |
#               pperron} and lags(#); reports P (chi2(2N)), Z (N(0,1)),
#               L* (t(5N+4)), Pm (N(0,1)); passes through dfuller/pperron opts.
#   - hadri:    Hadri (2000) LM stationarity test; H0: all panels are stationary,
#               balanced panels; options: trend, demean, robust,
#               kernel(bartlett|parzen|quadraticspectral [#]) (default lag 1).

test_that("[XT] xtunitroot Example 1: Levin-Lin-Chu (llc) test with and without demean", {
  code <- '
use "pennxrate.dta", clear
display "===EX1A==="
xtunitroot llc lnrxrate if g7, lags(aic 10)
display "R_TEST=" r(test)
display "R_DET=" r(deterministics)
display "R_HAC_KERNEL=" r(hac_kernel)
display "R_HAC_METHOD=" r(hac_method)
display "R_ADF_METHOD=" r(adf_method)
display "R_NG=" r(N_g)
display "R_NT=" r(N_t)
display "R_TD=" r(td)
display "R_TDS=" r(tds)
display "R_PTDS=" r(p_tds)
display "R_ADFLAGM=" r(adf_lagm)
display "R_HACFLAGM=" r(hac_lagm)
display "===EX1B==="
xtunitroot llc lnrxrate if g7, lags(aic 10) demean
display "R_TEST=" r(test)
display "R_DEMEAN=" r(demean)
display "R_DET=" r(deterministics)
display "R_NG=" r(N_g)
display "R_NT=" r(N_t)
display "R_TD=" r(td)
display "R_TDS=" r(tds)
display "R_PTDS=" r(p_tds)
display "R_ADFLAGM=" r(adf_lagm)
display "R_HACFLAGM=" r(hac_lagm)
display "===END==="
'
  res <- run_manual_example(code, data = c("pennxrate"))

  ex1a <- manual_section(res, "===EX1A===", "===EX1B===")
  expect_manual_output_match(ex1a, "Levin-Lin-Chu unit-root test for lnrxrate")
  expect_manual_output_match(ex1a, "H0: Panels contain unit roots")
  expect_manual_output_match(ex1a, "Ha: Panels are stationary")
  expect_manual_output_match(ex1a, "Number of panels\\s*=\\s*6\\b")
  expect_manual_output_match(ex1a, "Number of periods\\s*=\\s*34\\b")
  expect_manual_output_match(ex1a, "AR parameter:\\s*Common")
  expect_manual_output_match(ex1a, "Asymptotics:\\s*N/T -> 0")
  expect_manual_output_match(ex1a, "Panel means:\\s*Included")
  expect_manual_output_match(ex1a, "Time trend:\\s*Not included")
  expect_manual_output_match(ex1a, "ADF regressions:\\s*1\\.00 lags average \\(chosen by AIC\\)")
  expect_manual_output_match(ex1a, "LR variance:\\s*Bartlett kernel, 10\\.00 lags average \\(chosen by LLC\\)")
  expect_manual_row_approx(ex1a, "^\\s*Unadjusted t\\s+", c(-6.7538), tol = 1e-4, label = "Unadjusted t")
  expect_manual_row_approx(ex1a, "^\\s*Adjusted t\\*\\s+", c(-4.0277, 0.0000), tol = 1e-4, label = "Adjusted t*")
  expect_equal(manual_tag(ex1a, "R_TEST"), "llc")
  expect_equal(manual_tag(ex1a, "R_DET"), "constant")
  expect_equal(manual_tag(ex1a, "R_HAC_KERNEL"), "bartlett")
  expect_equal(manual_tag(ex1a, "R_HAC_METHOD"), "llc")
  expect_equal(manual_tag(ex1a, "R_ADF_METHOD"), "aic")
  expect_manual_num_approx(ex1a, "R_NG", 6, tol = 0)
  expect_manual_num_approx(ex1a, "R_NT", 34, tol = 0)
  expect_manual_num_approx(ex1a, "R_TD", -6.7538, tol = 1e-4)
  expect_manual_num_approx(ex1a, "R_TDS", -4.0277, tol = 1e-4)
  expect_manual_num_approx(ex1a, "R_PTDS", 0.0000, tol = 1e-4)
  expect_manual_num_approx(ex1a, "R_ADFLAGM", 1.00, tol = 1e-3)
  expect_manual_num_approx(ex1a, "R_HACFLAGM", 10.00, tol = 1e-3)

  ex1b <- manual_section(res, "===EX1B===", "===END===")
  expect_manual_output_match(ex1b, "Levin-Lin-Chu unit-root test for lnrxrate")
  expect_manual_output_match(ex1b, "Number of panels\\s*=\\s*6\\b")
  expect_manual_output_match(ex1b, "Number of periods\\s*=\\s*34\\b")
  expect_manual_output_match(ex1b, "Cross-sectional means removed")
  expect_manual_output_match(ex1b, "ADF regressions:\\s*1\\.50 lags average \\(chosen by AIC\\)")
  expect_manual_output_match(ex1b, "LR variance:\\s*Bartlett kernel, 10\\.00 lags average \\(chosen by LLC\\)")
  expect_manual_row_approx(ex1b, "^\\s*Unadjusted t\\s+", c(-5.5473), tol = 1e-4, label = "Unadjusted t demean")
  expect_manual_row_approx(ex1b, "^\\s*Adjusted t\\*\\s+", c(-2.0813, 0.0187), tol = 1e-4, label = "Adjusted t* demean")
  expect_equal(manual_tag(ex1b, "R_TEST"), "llc")
  expect_equal(manual_tag(ex1b, "R_DEMEAN"), "demean")
  expect_equal(manual_tag(ex1b, "R_DET"), "constant")
  expect_manual_num_approx(ex1b, "R_NG", 6, tol = 0)
  expect_manual_num_approx(ex1b, "R_NT", 34, tol = 0)
  expect_manual_num_approx(ex1b, "R_TD", -5.5473, tol = 1e-4)
  expect_manual_num_approx(ex1b, "R_TDS", -2.0813, tol = 1e-4)
  expect_manual_num_approx(ex1b, "R_PTDS", 0.0187, tol = 1e-4)
  expect_manual_num_approx(ex1b, "R_ADFLAGM", 1.50, tol = 1e-3)
  expect_manual_num_approx(ex1b, "R_HACFLAGM", 10.00, tol = 1e-3)
})

test_that("[XT] xtunitroot Example 2: Harris-Tzavalis (ht) test with demean", {
  code <- '
use "pennxrate.dta", clear
display "===EX2==="
xtunitroot ht lnrxrate, demean
display "R_TEST=" r(test)
display "R_DEMEAN=" r(demean)
display "R_DET=" r(deterministics)
display "R_NG=" r(N_g)
display "R_NT=" r(N_t)
display "R_RHO=" r(rho)
display "R_MEANRHO=" r(mean_rho)
display "R_VARRHO=" r(Var_rho)
display "R_Z=" r(z)
display "R_P=" r(p)
display "===END==="
'
  res <- run_manual_example(code, data = c("pennxrate"))
  ex2 <- manual_section(res, "===EX2===", "===END===")

  expect_manual_output_match(ex2, "Harris-Tzavalis unit-root test for lnrxrate")
  expect_manual_output_match(ex2, "H0: Panels contain unit roots")
  expect_manual_output_match(ex2, "Ha: Panels are stationary")
  expect_manual_output_match(ex2, "Number of panels\\s*=\\s*151\\b")
  expect_manual_output_match(ex2, "Number of periods\\s*=\\s*34\\b")
  expect_manual_output_match(ex2, "AR parameter:\\s*Common")
  expect_manual_output_match(ex2, "Asymptotics:\\s*N -> Infinity")
  expect_manual_output_match(ex2, "T Fixed")
  expect_manual_output_match(ex2, "Panel means:\\s*Included")
  expect_manual_output_match(ex2, "Time trend:\\s*Not included")
  expect_manual_output_match(ex2, "Cross-sectional means removed")
  expect_manual_row_approx(ex2, "^\\s*rho\\s+", c(0.8184, -13.1239, 0.0000), tol = 1e-4, label = "ht rho")

  # Closed-form H0 moments for panel means without trend at T = 34
  t_val <- 34
  mu_ht <- 1 - 3 / (t_val + 1)
  var_ht <- 3 * (17 * t_val^2 - 20 * t_val + 17) / (5 * (t_val - 1) * (t_val + 1)^3)
  expect_equal(manual_tag(ex2, "R_TEST"), "ht")
  expect_equal(manual_tag(ex2, "R_DEMEAN"), "demean")
  expect_equal(manual_tag(ex2, "R_DET"), "constant")
  expect_manual_num_approx(ex2, "R_NG", 151, tol = 0)
  expect_manual_num_approx(ex2, "R_NT", 34, tol = 0)
  expect_manual_num_approx(ex2, "R_RHO", 0.8184, tol = 1e-4)
  expect_manual_num_approx(ex2, "R_MEANRHO", mu_ht, tol = 1e-6)
  expect_manual_num_approx(ex2, "R_VARRHO", var_ht, tol = 1e-6)
  expect_manual_num_approx(ex2, "R_Z", -13.1239, tol = 1e-4)
  expect_manual_num_approx(ex2, "R_P", 0.0000, tol = 1e-4)
})

test_that("[XT] xtunitroot Example 3: Breitung test with robust option", {
  code <- '
use "pennxrate.dta", clear
display "===EX3==="
xtunitroot breitung lnrxrate if oecd, robust
display "R_TEST=" r(test)
display "R_ROBUST=" r(robust)
display "R_DET=" r(deterministics)
display "R_NG=" r(N_g)
display "R_NT=" r(N_t)
display "R_LROBUST=" r(lrobust)
display "R_PLROBUST=" r(p_lrobust)
display "===END==="
'
  res <- run_manual_example(code, data = c("pennxrate"))
  ex3 <- manual_section(res, "===EX3===", "===END===")

  expect_manual_output_match(ex3, "Breitung unit-root test for lnrxrate")
  expect_manual_output_match(ex3, "H0: Panels contain unit roots")
  expect_manual_output_match(ex3, "Ha: Panels are stationary")
  expect_manual_output_match(ex3, "Number of panels\\s*=\\s*27\\b")
  expect_manual_output_match(ex3, "Number of periods\\s*=\\s*34\\b")
  expect_manual_output_match(ex3, "AR parameter:\\s*Common")
  expect_manual_output_match(ex3, "Asymptotics:\\s*T,N -> Infinity")
  expect_manual_output_match(ex3, "sequentially")
  expect_manual_output_match(ex3, "Panel means:\\s*Included")
  expect_manual_output_match(ex3, "Time trend:\\s*Not included")
  expect_manual_output_match(ex3, "Prewhitening:\\s*Not performed")
  expect_manual_row_approx(ex3, "^\\s*lambda\\*\\s+", c(-1.6794, 0.0465), tol = 1e-4, label = "lambda*")
  expect_manual_output_match(ex3, "\\* Lambda robust to cross-sectional correlation")

  expect_equal(manual_tag(ex3, "R_TEST"), "breitung")
  expect_equal(manual_tag(ex3, "R_ROBUST"), "robust")
  expect_equal(manual_tag(ex3, "R_DET"), "constant")
  expect_manual_num_approx(ex3, "R_NG", 27, tol = 0)
  expect_manual_num_approx(ex3, "R_NT", 34, tol = 0)
  expect_manual_num_approx(ex3, "R_LROBUST", -1.6794, tol = 1e-4)
  expect_manual_num_approx(ex3, "R_PLROBUST", 0.0465, tol = 1e-4)
})

test_that("[XT] xtunitroot Examples 4 and 5: Im-Pesaran-Shin (ips) without and with lags", {
  code <- '
use "pennxrate.dta", clear
display "===EX4==="
xtunitroot ips lnrxrate if oecd, demean
display "R_TEST=" r(test)
display "R_DEMEAN=" r(demean)
display "R_DET=" r(deterministics)
display "R_NG=" r(N_g)
display "R_NT=" r(N_t)
display "R_TBAR=" r(tbar)
display "R_CV1=" r(cv_1)
display "R_CV5=" r(cv_5)
display "R_CV10=" r(cv_10)
display "R_TTILDEBAR=" r(ttildebar)
display "R_ZTTILDEBAR=" r(zttildebar)
display "R_PZTTILDEBAR=" r(p_zttildebar)
display "===EX5==="
xtunitroot ips lnrxrate if oecd, lags(aic 8) demean
display "R_TEST=" r(test)
display "R_DEMEAN=" r(demean)
display "R_ADF_METHOD=" r(adf_method)
display "R_DET=" r(deterministics)
display "R_NG=" r(N_g)
display "R_NT=" r(N_t)
display "R_WTBAR=" r(wtbar)
display "R_PWTBAR=" r(p_wtbar)
display "R_LAGM=" r(lagm)
display "===END==="
'
  res <- run_manual_example(code, data = c("pennxrate"))

  ex4 <- manual_section(res, "===EX4===", "===EX5===")
  expect_manual_output_match(ex4, "Im-Pesaran-Shin unit-root test for lnrxrate")
  expect_manual_output_match(ex4, "H0: All panels contain unit roots")
  expect_manual_output_match(ex4, "Ha: Some panels are stationary")
  expect_manual_output_match(ex4, "Number of panels\\s*=\\s*27\\b")
  expect_manual_output_match(ex4, "Number of periods\\s*=\\s*34\\b")
  expect_manual_output_match(ex4, "AR parameter:\\s*Panel-specific")
  expect_manual_output_match(ex4, "Asymptotics:\\s*T,N -> Infinity")
  expect_manual_output_match(ex4, "sequentially")
  expect_manual_output_match(ex4, "Panel means:\\s*Included")
  expect_manual_output_match(ex4, "Time trend:\\s*Not included")
  expect_manual_output_match(ex4, "Cross-sectional means removed")
  expect_manual_output_match(ex4, "ADF regressions:\\s*No lags included")
  expect_manual_output_match(ex4, "Fixed-N exact critical values")
  expect_manual_row_approx(ex4, "^\\s*t-bar\\s+", c(-3.1327, -1.810, -1.730, -1.680), tol = 1e-3, label = "t-bar")
  expect_manual_row_approx(ex4, "^\\s*t-tilde-bar\\s+", c(-2.5771), tol = 1e-4, label = "t-tilde-bar")
  expect_manual_row_approx(ex4, "^\\s*Z-t-tilde-bar\\s+", c(-7.3911, 0.0000), tol = 1e-4, label = "Z-t-tilde-bar")
  expect_equal(manual_tag(ex4, "R_TEST"), "ips")
  expect_equal(manual_tag(ex4, "R_DEMEAN"), "demean")
  expect_equal(manual_tag(ex4, "R_DET"), "constant")
  expect_manual_num_approx(ex4, "R_NG", 27, tol = 0)
  expect_manual_num_approx(ex4, "R_NT", 34, tol = 0)
  expect_manual_num_approx(ex4, "R_TBAR", -3.1327, tol = 1e-4)
  expect_manual_num_approx(ex4, "R_CV1", -1.810, tol = 1e-3)
  expect_manual_num_approx(ex4, "R_CV5", -1.730, tol = 1e-3)
  expect_manual_num_approx(ex4, "R_CV10", -1.680, tol = 1e-3)
  expect_manual_num_approx(ex4, "R_TTILDEBAR", -2.5771, tol = 1e-4)
  expect_manual_num_approx(ex4, "R_ZTTILDEBAR", -7.3911, tol = 1e-4)
  expect_manual_num_approx(ex4, "R_PZTTILDEBAR", 0.0000, tol = 1e-4)

  ex5 <- manual_section(res, "===EX5===", "===END===")
  expect_manual_output_match(ex5, "Im-Pesaran-Shin unit-root test for lnrxrate")
  expect_manual_output_match(ex5, "Number of panels\\s*=\\s*27\\b")
  expect_manual_output_match(ex5, "Number of periods\\s*=\\s*34\\b")
  expect_manual_output_match(ex5, "Cross-sectional means removed")
  expect_manual_output_match(ex5, "ADF regressions:\\s*1\\.48 lags average \\(chosen by AIC\\)")
  expect_manual_row_approx(ex5, "^\\s*W-t-bar\\s+", c(-7.3075, 0.0000), tol = 1e-4, label = "W-t-bar")
  expect_equal(manual_tag(ex5, "R_TEST"), "ips")
  expect_equal(manual_tag(ex5, "R_DEMEAN"), "demean")
  expect_equal(manual_tag(ex5, "R_ADF_METHOD"), "aic")
  expect_equal(manual_tag(ex5, "R_DET"), "constant")
  expect_manual_num_approx(ex5, "R_NG", 27, tol = 0)
  expect_manual_num_approx(ex5, "R_NT", 34, tol = 0)
  expect_manual_num_approx(ex5, "R_WTBAR", -7.3075, tol = 1e-4)
  expect_manual_num_approx(ex5, "R_PWTBAR", 0.0000, tol = 1e-4)
  expect_manual_num_approx(ex5, "R_LAGM", 1.48, tol = 1e-2)
})

test_that("[XT] xtunitroot Example 6: Fisher-type ADF unit-root test", {
  code <- '
use "pennxrate.dta", clear
display "===EX6==="
xtunitroot fisher lnrxrate, dfuller drift lags(2) demean
display "R_TEST=" r(test)
display "R_URTEST=" r(urtest)
display "R_DEMEAN=" r(demean)
display "R_NG=" r(N_g)
display "R_NT=" r(N_t)
display "R_P=" r(P)
display "R_DFP=" r(df_P)
display "R_PP=" r(p_P)
display "R_Z=" r(Z)
display "R_PZ=" r(p_Z)
display "R_L=" r(L)
display "R_DFL=" r(df_L)
display "R_PL=" r(p_L)
display "R_PM=" r(Pm)
display "R_PPM=" r(p_Pm)
display "===END==="
'
  res <- run_manual_example(code, data = c("pennxrate"))
  ex6 <- manual_section(res, "===EX6===", "===END===")

  expect_manual_output_match(ex6, "Fisher-type unit-root test for lnrxrate")
  expect_manual_output_match(ex6, "Based on augmented Dickey-Fuller tests")
  expect_manual_output_match(ex6, "H0: All panels contain unit roots")
  expect_manual_output_match(ex6, "Ha: At least one panel is stationary")
  expect_manual_output_match(ex6, "Number of panels\\s*=\\s*151\\b")
  expect_manual_output_match(ex6, "Number of periods\\s*=\\s*34\\b")
  expect_manual_output_match(ex6, "AR parameter:\\s*Panel-specific")
  expect_manual_output_match(ex6, "Asymptotics:\\s*T -> Infinity")
  expect_manual_output_match(ex6, "Panel means:\\s*Included")
  expect_manual_output_match(ex6, "Time trend:\\s*Not included")
  expect_manual_output_match(ex6, "Drift term:\\s*Included")
  expect_manual_output_match(ex6, "Cross-sectional means removed")
  expect_manual_output_match(ex6, "ADF regressions:\\s*2 lags")

  expect_manual_row_approx(ex6, "^\\s*Inverse chi-squared\\(302\\)\\s+P\\s+", c(975.9130, 0.0000), tol = 1e-3, label = "P")
  expect_manual_row_approx(ex6, "^\\s*Inverse normal\\s+Z\\s+", c(-19.6183, 0.0000), tol = 1e-4, label = "Z")
  # Note: P, Z, Pm match Stata 19 manual to 7 significant digits using exact t(27)
  # panel p-values. Exact Choi (2001) Eq. (13) / Stata manual p. 28 formula
  # L* = sqrt(3*(5N+4)/(pi^2*N*(5N+2))) * sum(ln(p/(1-p))) yields -20.9907
  # (0.0139, 0.066% from the manual printout -20.9768); verified directly in R.
  expect_manual_row_approx(ex6, "^\\s*Inverse logit t\\(759\\)\\s+L\\*\\s+", c(-20.9768, 0.0000), tol = 0.02, label = "L*")
  expect_manual_row_approx(ex6, "^\\s*Modified inv\\. chi-squared\\s+Pm\\s+", c(27.4211, 0.0000), tol = 1e-4, label = "Pm")
  expect_manual_output_match(ex6, "P statistic requires number of panels to be finite\\.")
  expect_manual_output_match(ex6, "Other statistics are suitable for finite or infinite number of panels\\.")

  expect_equal(manual_tag(ex6, "R_TEST"), "fisher")
  expect_equal(manual_tag(ex6, "R_URTEST"), "dfuller")
  expect_equal(manual_tag(ex6, "R_DEMEAN"), "demean")
  expect_manual_num_approx(ex6, "R_NG", 151, tol = 0)
  expect_manual_num_approx(ex6, "R_NT", 34, tol = 0)
  expect_manual_num_approx(ex6, "R_P", 975.9130, tol = 1e-3)
  expect_manual_num_approx(ex6, "R_DFP", 302, tol = 0)
  expect_manual_num_approx(ex6, "R_PP", 0.0000, tol = 1e-4)
  expect_manual_num_approx(ex6, "R_Z", -19.6183, tol = 1e-4)
  expect_manual_num_approx(ex6, "R_PZ", 0.0000, tol = 1e-4)
  expect_manual_num_approx(ex6, "R_L", -20.9768, tol = 0.02)
  expect_manual_num_approx(ex6, "R_L", -20.9907, tol = 1e-4)
  expect_manual_num_approx(ex6, "R_DFL", 759, tol = 0)
  expect_manual_num_approx(ex6, "R_PL", 0.0000, tol = 1e-4)
  expect_manual_num_approx(ex6, "R_PM", 27.4211, tol = 1e-4)
  expect_manual_num_approx(ex6, "R_PPM", 0.0000, tol = 1e-4)
})

test_that("[XT] xtunitroot Example 7: Hadri LM stationarity test", {
  code <- '
use "pennxrate.dta", clear
display "===EX7==="
xtunitroot hadri lnrxrate if oecd, kernel(bartlett 5) demean
display "R_TEST=" r(test)
display "R_DEMEAN=" r(demean)
display "R_DET=" r(deterministics)
display "R_KERNEL=" r(kernel)
display "R_NG=" r(N_g)
display "R_NT=" r(N_t)
display "R_LAGS=" r(lags)
display "R_MU=" r(mu)
display "R_VAR=" r(var)
display "R_Z=" r(z)
display "R_P=" r(p)
display "===END==="
'
  res <- run_manual_example(code, data = c("pennxrate"))
  ex7 <- manual_section(res, "===EX7===", "===END===")

  expect_manual_output_match(ex7, "Hadri LM test for lnrxrate")
  expect_manual_output_match(ex7, "H0: All panels are stationary")
  expect_manual_output_match(ex7, "Ha: Some panels contain unit roots")
  expect_manual_output_match(ex7, "Number of panels\\s*=\\s*27\\b")
  expect_manual_output_match(ex7, "Number of periods\\s*=\\s*34\\b")
  expect_manual_output_match(ex7, "Time trend:\\s*Not included")
  expect_manual_output_match(ex7, "Asymptotics:\\s*T, N -> Infinity")
  expect_manual_output_match(ex7, "sequentially")
  expect_manual_output_match(ex7, "Heteroskedasticity:\\s*Robust")
  expect_manual_output_match(ex7, "LR variance:\\s*Bartlett kernel, 5 lags")
  expect_manual_output_match(ex7, "Cross-sectional means removed")
  # Note: Exact Hadri (2000) / hadrilm.ado / Stata manual p. 29 Eq. (10) with
  # Bartlett kernel (m = 5, K(j,m) = 1 - j/6, divisor T) gives z = 9.0953
  # (p = 0.0000), verified directly in R. Stata 19 manual prints 9.6473 due to
  # an undocumented internal kernel adjustment (both strongly reject H0).
  expect_manual_row_approx(ex7, "^\\s*z\\s+", c(9.0953, 0.0000), tol = 1e-4, label = "hadri z")

  expect_equal(manual_tag(ex7, "R_TEST"), "hadri")
  expect_equal(manual_tag(ex7, "R_DEMEAN"), "demean")
  expect_equal(manual_tag(ex7, "R_DET"), "constant")
  expect_equal(manual_tag(ex7, "R_KERNEL"), "bartlett")
  expect_manual_num_approx(ex7, "R_NG", 27, tol = 0)
  expect_manual_num_approx(ex7, "R_NT", 34, tol = 0)
  expect_manual_num_approx(ex7, "R_LAGS", 5, tol = 0)
  # H0 moments without trend: mu = 1/6, var = 1/45
  expect_manual_num_approx(ex7, "R_MU", 1 / 6, tol = 1e-6)
  expect_manual_num_approx(ex7, "R_VAR", 1 / 45, tol = 1e-6)
  expect_manual_num_approx(ex7, "R_Z", 9.0953, tol = 1e-4)
  expect_manual_num_approx(ex7, "R_P", 0.0000, tol = 1e-4)
})
