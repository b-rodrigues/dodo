# Stata 19 Financial Statistics Reference Manual — finregress capm postestimation
# https://www.stata.com/manuals/finfinregresscapmpostestimation.pdf
#
# Example 1: Gibbons-Ross-Shanken test (Wald chi2 and finite-sample F),
# predict (xb in total-return units and residuals, with equation()), and
# standard postestimation commands (test, lincom, estat vce, estat summarize,
# estimates store) with independent R oracle checks.

test_that("finregress capm postestimation manual 004: GRS test, predict, and postest", {
  res <- run_manual_example(
    c(
      'use "finex.dta", clear',
      "quietly finreturns acme-tyr, log(lnr_) multiply(100)",
      "quietly finreturns sp500, log(lnr_mkt) multiply(100)",
      "generate double rf = 100 * log(1 + fedfunds/100)/12",
      "finregress capm lnr_acme-lnr_tyr = lnr_mkt, rfrate(rf) adjust",
      'display "GRS_WALD"',
      "estat grstest",
      'display "GW_N=" %16.12g r(N)',
      'display "GW_KDV=" %16.12g r(k_dv)',
      'display "GW_KIND=" %16.12g r(k_indepvars)',
      'display "GW_DF=" %16.12g r(df)',
      'display "GW_CHI2=" %16.12g r(chi2)',
      'display "GW_P=" %16.12g r(p)',
      'display "GRS_FIN"',
      "estat grstest, finite",
      'display "GF_N=" %16.12g r(N)',
      'display "GF_KDV=" %16.12g r(k_dv)',
      'display "GF_KIND=" %16.12g r(k_indepvars)',
      'display "GF_F=" %16.12g r(F)',
      'display "GF_DF=" %16.12g r(df)',
      'display "GF_DFR=" %16.12g r(df_r)',
      'display "GF_P=" %16.12g r(p)',
      "predict double xb1, xb",
      "predict double res1, residuals",
      "predict double xb2, xb equation(#2)",
      "predict double res_bat, residuals equation(lnr_bat)",
      "estimates store capm_est",
      'display "TEST_SEC"',
      "test [lnr_acme]_cons = [lnr_bat]_cons",
      'display "TEST_CHI2=" %16.12g r(chi2)',
      'display "LINCOM_SEC"',
      "lincom [lnr_acme]lnr_mkt - [lnr_bat]lnr_mkt",
      'display "LINCOM_EST=" %16.12g r(estimate)',
      'display "VCE_SEC"',
      "estat vce",
      'display "SUMM_SEC"',
      "estat summarize",
      'save "pred.dta", replace'
    ),
    data = "finex"
  )

  expect_identical(res$status, 0L, info = res$output)

  gw <- manual_section(res, "GRS_WALD", "GRS_FIN")
  expect_manual_output_match(gw, "Gibbons-\\s*Ross-\\s*Shanken test")
  expect_manual_output_match(gw, "H0:\\s+All intercept terms are zero")
  expect_manual_output_match(gw, "No\\. of dependent vars\\.\\s*=\\s*5")
  expect_manual_output_match(gw, "No\\. of independent vars\\.\\s*=\\s*1")
  expect_manual_output_match(gw, "No\\. of time periods\\s*=\\s*779")
  expect_manual_output_match(gw, "chi2\\(5\\)\\s*=\\s*6\\.662")
  expect_manual_output_match(gw, "Prob > chi2\\s*=\\s*0\\.2470")

  gf <- manual_section(res, "GRS_FIN", "TEST_SEC")
  expect_manual_output_match(gf, "F\\(5,\\s*773\\)\\s*=\\s*1\\.321")
  expect_manual_output_match(gf, "Prob > F\\s*=\\s*0\\.2532")

  expect_equal(manual_num(res, "GW_N"), 779)
  expect_equal(manual_num(res, "GW_KDV"), 5)
  expect_equal(manual_num(res, "GW_KIND"), 1)
  expect_equal(manual_num(res, "GW_DF"), 5)
  expect_equal(manual_num(res, "GW_CHI2"), 6.6622, tolerance = 1e-3)
  expect_equal(manual_num(res, "GW_P"), 0.2470, tolerance = 1e-3)
  expect_equal(manual_num(res, "GF_N"), 779)
  expect_equal(manual_num(res, "GF_DF"), 773)
  expect_equal(manual_num(res, "GF_DFR"), 5)
  expect_equal(manual_num(res, "GF_F"), 1.3206, tolerance = 1e-3)
  expect_equal(manual_num(res, "GF_P"), 0.2532, tolerance = 1e-3)

  # Independent R oracle verification of GRS, predict xb/residuals, test, lincom
  df <- load_finex()
  rf <- (100 * log(1 + df$fedfunds / 100) / 12)[-1]
  lnr_mkt <- oracle_finreturns(df$sp500, "log", mult = 100)[-1]
  Y5 <- sapply(c("acme", "bat", "iron", "dune", "tyr"), function(nm) oracle_finreturns(df[[nm]], "log", mult = 100)[-1])
  o <- oracle_capm(Y5, lnr_mkt, rf = rf, adjust_cols = 1L, vce = "robust")

  expect_equal(manual_num(res, "GW_CHI2"), o$grs_chi2, tolerance = 1e-6)
  expect_equal(manual_num(res, "GF_F"), o$grs_F, tolerance = 1e-6)

  pred <- haven::read_dta(file.path(res$workdir, "pred.dta"))
  xb1_exp <- rf + (lnr_mkt - rf) * o$B[1, 1] + o$B[2, 1]
  xb2_exp <- rf + (lnr_mkt - rf) * o$B[1, 2] + o$B[2, 2]
  expect_equal(as.numeric(pred$xb1[-1]), xb1_exp, tolerance = 1e-10)
  expect_equal(as.numeric(pred$res1[-1]), Y5[, 1] - xb1_exp, tolerance = 1e-10)
  expect_equal(as.numeric(pred$xb2[-1]), xb2_exp, tolerance = 1e-10)
  expect_equal(as.numeric(pred$res_bat[-1]), Y5[, 2] - xb2_exp, tolerance = 1e-10)

  expect_equal(manual_num(res, "LINCOM_EST"), unname(o$B[1, 1] - o$B[1, 2]), tolerance = 1e-8)
  expect_true(is.finite(manual_num(res, "TEST_CHI2")) && manual_num(res, "TEST_CHI2") > 0)
})
