# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtgis / xtgls
# https://www.stata.com/manuals/xtxtgls.pdf
#
# Feasible GLS linear model with heteroskedastic and correlated errors.
# NOTE (StataNow): `corr(unstructured)` is a StataNow addition documented in
# this entry; it allows arbitrary within-panel autocorrelation and variance
# (requires `panels(iid)` and strongly balanced panels; stores `e(Sigma_u)`).
#
# Example 1: invest2.dta — `panels(hetero)`.
# Example 2: invest2.dta — `xtset`, `panels(correlated)`, `matrix list e(Sigma)`.
# Example 3: invest2.dta — `panels(correlated) igls` (converges to MLE; prints
#   Log likelihood = -515.4222).
# Example 4: invest2.dta — `panels(hetero) corr(ar1)` (common AR(1) 0.8651).
# Example 5: invest2.dta — `panels(iid) corr(psar1)` (panel-specific AR(1)).
# Also checks documented OLS equivalence `xtgls ..., panels(iid) corr(indep) nmk`
# and StataNow `corr(unstructured)` option contract.

test_that("xtgls: manual examples 1-5 on invest2.dta", {
  res <- run_manual_example(
    c(
      'use "invest2.dta", clear',
      'display "EX1_START"',
      "xtgls invest market stock, panels(hetero)",
      'display "EX1_CMD=" e(cmd)',
      'display "EX1_VT=" e(vt)',
      'display "EX1_CORR=" e(corr)',
      'display "EX1_N=" e(N)',
      'display "EX1_NG=" e(N_g)',
      'display "EX1_NT=" e(N_t)',
      'display "EX1_NCV=" e(n_cv)',
      'display "EX1_NCR=" e(n_cr)',
      'display "EX1_NCF=" e(n_cf)',
      'display "EX1_CHI2=" e(chi2)',
      'display "EX1_END"',
      'display "EX2_XTSET_START"',
      "xtset",
      'display "EX2_XTSET_END"',
      'display "EX2_START"',
      "xtgls invest market stock, panels(correlated)",
      "matrix list e(Sigma)",
      'display "EX2_VT=" e(vt)',
      'display "EX2_NCV=" e(n_cv)',
      'display "EX2_CHI2=" e(chi2)',
      'display "EX2_END"',
      'display "EX3_START"',
      "xtgls invest market stock, panels(correlated) igls",
      'display "EX3_LL=" e(ll)',
      'display "EX3_CHI2=" e(chi2)',
      'display "EX3_NCV=" e(n_cv)',
      'display "EX3_NCR=" e(n_cr)',
      'display "EX3_NCF=" e(n_cf)',
      'display "EX3_END"',
      'display "EX4_START"',
      "xtgls invest market stock, panels(hetero) corr(ar1)",
      'display "EX4_CORR=" e(corr)',
      'display "EX4_RHO=" e(rho)',
      'display "EX4_NCV=" e(n_cv)',
      'display "EX4_NCR=" e(n_cr)',
      'display "EX4_CHI2=" e(chi2)',
      'display "EX4_END"',
      'display "EX5_START"',
      "xtgls invest market stock, panels(iid) corr(psar1)",
      'display "EX5_VT=" e(vt)',
      'display "EX5_CORR=" e(corr)',
      'display "EX5_NCV=" e(n_cv)',
      'display "EX5_NCR=" e(n_cr)',
      'display "EX5_CHI2=" e(chi2)',
      'display "EX5_END"'
    ),
    data = "invest2"
  )

  expect_identical(res$status, 0L, info = res$output)

  # --- Example 1: panels(hetero) ---
  ex1 <- manual_section(res, "EX1_START", "EX1_END")
  expect_manual_output_match(ex1, "Cross-sectional time-series FGLS regression")
  expect_manual_output_match(ex1, "Coefficients:\\s+generalized least squares")
  expect_manual_output_match(ex1, "Panels:\\s+heteroskedastic")
  expect_manual_output_match(ex1, "Correlation:\\s+no autocorrelation")
  expect_manual_output_match(ex1, "Estimated covariances\\s*=\\s*5\\s+Number of obs\\s*=\\s*100")
  expect_manual_output_match(ex1, "Estimated autocorrelations\\s*=\\s*0\\s+Number of groups\\s*=\\s*5")
  expect_manual_output_match(ex1, "Estimated coefficients\\s*=\\s*3\\s+Time periods\\s*=\\s*20")
  expect_manual_output_match(ex1, "Wald chi2\\(2\\)\\s*=\\s*865\\.38")
  expect_manual_output_match(ex1, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(ex1, "^\\s*market\\s*[|│]?\\s*",
    c(0.0949905, 0.007409, 12.82, 0.000, 0.0804692, 0.1095118), tol = 1e-3, label = "ex1 market")
  expect_manual_row_approx(ex1, "^\\s*stock\\s*[|│]?\\s*",
    c(0.3378129, 0.0302254, 11.18, 0.000, 0.2785722, 0.3970535), tol = 1e-3, label = "ex1 stock")
  expect_manual_row_approx(ex1, "^\\s*_cons\\s*[|│]?\\s*",
    c(-36.2537, 6.124363, -5.92, 0.000, -48.25723, -24.25017), tol = 1e-3, label = "ex1 _cons")
  expect_manual_output_match(ex1, "^EX1_CMD=xtgls$")
  expect_manual_output_match(ex1, "^EX1_VT=heteroskedastic$")
  expect_manual_output_match(ex1, "^EX1_CORR=independent$")
  expect_manual_num_approx(ex1, "EX1_N", 100, tol = 0)
  expect_manual_num_approx(ex1, "EX1_NG", 5, tol = 0)
  expect_manual_num_approx(ex1, "EX1_NT", 20, tol = 0)
  expect_manual_num_approx(ex1, "EX1_NCV", 5, tol = 0)
  expect_manual_num_approx(ex1, "EX1_NCR", 0, tol = 0)
  expect_manual_num_approx(ex1, "EX1_NCF", 3, tol = 0)
  expect_manual_num_approx(ex1, "EX1_CHI2", 865.38, tol = 1e-2)

  # --- Example 2: xtset + panels(correlated) + e(Sigma) ---
  xt <- manual_section(res, "EX2_XTSET_START", "EX2_XTSET_END")
  expect_manual_output_match(xt, "Panel variable:\\s+company \\(strongly balanced\\)")
  expect_manual_output_match(xt, "Time variable:\\s+time, 1 to 20")
  expect_manual_output_match(xt, "Delta:\\s+1 unit")

  ex2 <- manual_section(res, "EX2_START", "EX2_END")
  expect_manual_output_match(ex2, "Panels:\\s+heteroskedastic with cross-sectional correlation")
  expect_manual_output_match(ex2, "Correlation:\\s+no autocorrelation")
  expect_manual_output_match(ex2, "Estimated covariances\\s*=\\s*15\\s+Number of obs\\s*=\\s*100")
  expect_manual_output_match(ex2, "Estimated autocorrelations\\s*=\\s*0\\s+Number of groups\\s*=\\s*5")
  expect_manual_output_match(ex2, "Estimated coefficients\\s*=\\s*3\\s+Time periods\\s*=\\s*20")
  expect_manual_output_match(ex2, "Wald chi2\\(2\\)\\s*=\\s*1285\\.19")
  expect_manual_output_match(ex2, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(ex2, "^\\s*market\\s*[|│]?\\s*",
    c(0.0961894, 0.0054752, 17.57, 0.000, 0.0854583, 0.1069206), tol = 1e-3, label = "ex2 market")
  expect_manual_row_approx(ex2, "^\\s*stock\\s*[|│]?\\s*",
    c(0.3095321, 0.0179851, 17.21, 0.000, 0.2742819, 0.3447822), tol = 1e-3, label = "ex2 stock")
  expect_manual_row_approx(ex2, "^\\s*_cons\\s*[|│]?\\s*",
    c(-38.36128, 5.344871, -7.18, 0.000, -48.83703, -27.88552), tol = 1e-3, label = "ex2 _cons")
  expect_manual_output_match(ex2, "symmetric e\\(Sigma\\)\\[5,5\\]")
  expect_manual_row_approx(ex2, "^\\s*_ee\\s+", 9410.9061, tol = 1e-2, rel_tol = 1e-5, label = "Sigma _ee")
  expect_manual_row_approx(ex2, "^\\s*_ee2\\s+", c(-168.04631, 755.85077), tol = 1e-2, rel_tol = 1e-5, label = "Sigma _ee2")
  expect_manual_row_approx(ex2, "^\\s*_ee3\\s+", c(-1915.9538, -4163.3434, 34288.49), tol = 1e-2, rel_tol = 1e-5, label = "Sigma _ee3")
  expect_manual_row_approx(ex2, "^\\s*_ee4\\s+", c(-1129.2896, -80.381742, 2259.3242, 633.42367), tol = 1e-2, rel_tol = 1e-5, label = "Sigma _ee4")
  expect_manual_row_approx(ex2, "^\\s*_ee5\\s+", c(258.50132, 4035.872, -27898.235, -1170.6801, 33455.511), tol = 1e-2, rel_tol = 1e-5, label = "Sigma _ee5")
  expect_manual_output_match(ex2, "^EX2_VT=correlated$")
  expect_manual_num_approx(ex2, "EX2_NCV", 15, tol = 0)
  expect_manual_num_approx(ex2, "EX2_CHI2", 1285.19, tol = 1e-2)

  # --- Example 3: panels(correlated) igls (MLE) ---
  ex3 <- manual_section(res, "EX3_START", "EX3_END")
  expect_manual_output_match(ex3, "Iteration 1:\\s+Tolerance\\s*=")
  expect_manual_output_match(ex3, "Panels:\\s+heteroskedastic with cross-sectional correlation")
  expect_manual_output_match(ex3, "Correlation:\\s+no autocorrelation")
  expect_manual_output_match(ex3, "Estimated covariances\\s*=\\s*15\\s+Number of obs\\s*=\\s*100")
  expect_manual_output_match(ex3, "Wald chi2\\(2\\)\\s*=\\s*558\\.51")
  expect_manual_output_match(ex3, "Log likelihood\\s*=\\s*-515\\.4222\\s+Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(ex3, "^\\s*market\\s*[|│]?\\s*",
    c(0.023631, 0.004291, 5.51, 0.000, 0.0152207, 0.0320413), tol = 1e-3, label = "ex3 market")
  expect_manual_row_approx(ex3, "^\\s*stock\\s*[|│]?\\s*",
    c(0.1709472, 0.0152526, 11.21, 0.000, 0.1410526, 0.2008417), tol = 1e-3, label = "ex3 stock")
  expect_manual_row_approx(ex3, "^\\s*_cons\\s*[|│]?\\s*",
    c(-2.216508, 1.958845, -1.13, 0.258, -6.055774, 1.622759), tol = 1e-3, label = "ex3 _cons")
  expect_manual_num_approx(ex3, "EX3_LL", -515.4222, tol = 1e-2)
  expect_manual_num_approx(ex3, "EX3_CHI2", 558.51, tol = 1e-2)
  expect_manual_num_approx(ex3, "EX3_NCV", 15, tol = 0)
  expect_manual_num_approx(ex3, "EX3_NCR", 0, tol = 0)
  expect_manual_num_approx(ex3, "EX3_NCF", 3, tol = 0)

  # --- Example 4: panels(hetero) corr(ar1) ---
  ex4 <- manual_section(res, "EX4_START", "EX4_END")
  expect_manual_output_match(ex4, "Panels:\\s+heteroskedastic")
  expect_manual_output_match(ex4, "Correlation:\\s+common AR\\(1\\) coefficient for all panels\\s+\\(0\\.8651\\)")
  expect_manual_output_match(ex4, "Estimated covariances\\s*=\\s*5\\s+Number of obs\\s*=\\s*100")
  expect_manual_output_match(ex4, "Estimated autocorrelations\\s*=\\s*1\\s+Number of groups\\s*=\\s*5")
  expect_manual_output_match(ex4, "Estimated coefficients\\s*=\\s*3\\s+Time periods\\s*=\\s*20")
  expect_manual_output_match(ex4, "Wald chi2\\(2\\)\\s*=\\s*119\\.69")
  expect_manual_output_match(ex4, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(ex4, "^\\s*market\\s*[|│]?\\s*",
    c(0.0744315, 0.0097937, 7.60, 0.000, 0.0552362, 0.0936268), tol = 1e-3, label = "ex4 market")
  expect_manual_row_approx(ex4, "^\\s*stock\\s*[|│]?\\s*",
    c(0.2874294, 0.0475391, 6.05, 0.000, 0.1942545, 0.3806043), tol = 1e-3, label = "ex4 stock")
  expect_manual_row_approx(ex4, "^\\s*_cons\\s*[|│]?\\s*",
    c(-18.96238, 17.64943, -1.07, 0.283, -53.55464, 15.62987), tol = 1e-3, label = "ex4 _cons")
  expect_manual_output_match(ex4, "^EX4_CORR=ar1$")
  expect_manual_num_approx(ex4, "EX4_RHO", 0.8651, tol = 1e-4)
  expect_manual_num_approx(ex4, "EX4_NCV", 5, tol = 0)
  expect_manual_num_approx(ex4, "EX4_NCR", 1, tol = 0)
  expect_manual_num_approx(ex4, "EX4_CHI2", 119.69, tol = 1e-2)

  # --- Example 5: panels(iid) corr(psar1) ---
  ex5 <- manual_section(res, "EX5_START", "EX5_END")
  expect_manual_output_match(ex5, "Panels:\\s+homoskedastic")
  expect_manual_output_match(ex5, "Correlation:\\s+panel-specific AR\\(1\\)")
  expect_manual_output_match(ex5, "Estimated covariances\\s*=\\s*1\\s+Number of obs\\s*=\\s*100")
  expect_manual_output_match(ex5, "Estimated autocorrelations\\s*=\\s*5\\s+Number of groups\\s*=\\s*5")
  expect_manual_output_match(ex5, "Estimated coefficients\\s*=\\s*3\\s+Time periods\\s*=\\s*20")
  expect_manual_output_match(ex5, "Wald chi2\\(2\\)\\s*=\\s*252\\.93")
  expect_manual_output_match(ex5, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(ex5, "^\\s*market\\s*[|│]?\\s*",
    c(0.0934343, 0.0097783, 9.56, 0.000, 0.0742693, 0.1125993), tol = 1e-3, label = "ex5 market")
  expect_manual_row_approx(ex5, "^\\s*stock\\s*[|│]?\\s*",
    c(0.3838814, 0.0416775, 9.21, 0.000, 0.302195, 0.4655677), tol = 1e-3, label = "ex5 stock")
  expect_manual_row_approx(ex5, "^\\s*_cons\\s*[|│]?\\s*",
    c(-10.1246, 34.06675, -0.30, 0.766, -76.8942, 56.64499), tol = 1e-3, label = "ex5 _cons")
  expect_manual_output_match(ex5, "^EX5_VT=iid$")
  expect_manual_output_match(ex5, "^EX5_CORR=psar1$")
  expect_manual_num_approx(ex5, "EX5_NCV", 1, tol = 0)
  expect_manual_num_approx(ex5, "EX5_NCR", 5, tol = 0)
  expect_manual_num_approx(ex5, "EX5_CHI2", 252.93, tol = 1e-2)
})

test_that("xtgls: OLS equivalence with nmk and StataNow corr(unstructured)", {
  res <- run_manual_example(
    c(
      'use "invest2.dta", clear',
      "regress invest market stock",
      "scalar ols_bm = _b[market]",
      "scalar ols_bs = _b[stock]",
      "scalar ols_bc = _b[_cons]",
      "scalar ols_sem = _se[market]",
      "scalar ols_ses = _se[stock]",
      "xtgls invest market stock, panels(iid) corr(independent) nmk",
      'display "DIFF_BM=" abs(_b[market] - ols_bm)',
      'display "DIFF_BS=" abs(_b[stock] - ols_bs)',
      'display "DIFF_BC=" abs(_b[_cons] - ols_bc)',
      'display "DIFF_SEM=" abs(_se[market] - ols_sem)',
      'display "DIFF_SES=" abs(_se[stock] - ols_ses)',
      # StataNow feature: corr(unstructured) requires panels(iid) and stores e(Sigma_u).
      # Note: invest2 has m=5 < T=20 so Stata uses a generalized inverse.
      "xtgls invest market stock, corr(unstructured)",
      'display "UNST_CMD=" e(cmd)',
      'display "UNST_CORR=" e(corr)',
      'display "UNST_VT=" e(vt)',
      "matrix SU = e(Sigma_u)",
      'display "UNST_SU_ROWS=" rowsof(SU)',
      'display "UNST_SU_COLS=" colsof(SU)'
    ),
    data = "invest2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "DIFF_BM", 0, tol = 1e-8)
  expect_manual_num_approx(res, "DIFF_BS", 0, tol = 1e-8)
  expect_manual_num_approx(res, "DIFF_BC", 0, tol = 1e-8)
  expect_manual_num_approx(res, "DIFF_SEM", 0, tol = 1e-8)
  expect_manual_num_approx(res, "DIFF_SES", 0, tol = 1e-8)
  expect_manual_output_match(res, "^UNST_CMD=xtgls$")
  expect_manual_output_match(res, "^UNST_CORR=unstructured$")
  expect_manual_output_match(res, "^UNST_VT=iid$")
  expect_manual_num_approx(res, "UNST_SU_ROWS", 20, tol = 0)
  expect_manual_num_approx(res, "UNST_SU_COLS", 20, tol = 0)
})
