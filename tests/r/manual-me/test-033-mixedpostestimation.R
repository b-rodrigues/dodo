# Stata 19 Multilevel Mixed-Effects Reference Manual — mixed postestimation
# https://www.stata.com/manuals/memixedpostestimation.pdf
#
# Worked examples:
# - Example 1: pig.dta predictions, estat sd, recovariance, wcorrelation, reffects, fitted, rstandard, plots
# - Example 2: pefrate.dta ICC
# - Example 3: productivity.dta 3-level estat group, predict fitted relevel(), estat icc
# - Example 4: veneer.dta Satterthwaite testparm/test, small
# - Example 5: vptscores.dta Kenward-Roger contrast/pwcompare, small

test_that("ME manual 033 mixed postestimation: Example 1 pig.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "pig.dta", clear',
      'display "FIT_BEGIN"',
      'mixed weight week || id: week, covariance(unstructured)',
      'display "SD_BEGIN"',
      'estat sd',
      'display "RECOV_BEGIN"',
      'estat recovariance, correlation',
      'display "WCORR_BEGIN"',
      'estat wcorrelation, format(%4.2g)',
      'display "REFF_BEGIN"',
      'predict u1 u0, reffects',
      'by id, sort: generate tolist = (_n==1)',
      'list id u0 u1 if id <= 10 & tolist',
      'display "DESC_BEGIN"',
      'describe u0 u1',
      'display "INTSLP_BEGIN"',
      'generate intercept = _b[_cons] + u0',
      'generate slope = _b[week] + u1',
      'list id intercept slope if id <= 10 & tolist',
      'predict fitweight, fitted',
      'twoway connected fitweight week if id<=10, connect(L)',
      'graph export "ex1_fit.svg", replace',
      'display "RS_BEGIN"',
      'predict rs, rstandard',
      'summarize rs',
      'qnorm rs',
      'graph export "ex1_qnorm.svg", replace'
    ),
    data = "pig"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "SD_BEGIN")
  expect_manual_output_match(fit, "Mixed-effects ML regression\\s+Number of obs\\s*=\\s*432")
  expect_manual_row_approx(fit, "Number of groups\\s*=", 48, tol = 0, label = "n groups")
  expect_manual_row_approx(fit, "Wald chi2\\(1\\)\\s*=", 4649.17, tol = 5.0, label = "Wald chi2")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -868.96185, tol = 1e-3, label = "ll")
  expect_manual_row_approx(fit, "^\\s*week\\s+", c(6.209896, 0.0910745, 68.18, 0.000), tol = 1e-3, label = "week")
  expect_manual_row_approx(fit, "^\\s*_cons\\s+", c(19.35561, 0.3996387, 48.43, 0.000), tol = 2e-3, label = "_cons")
  expect_manual_row_approx(fit, "var\\(week\\)", c(0.3715251, 0.0812958), tol = 2e-3, label = "var(week)")
  expect_manual_row_approx(fit, "var\\(_cons\\)", c(6.823363, 1.566194), tol = 1e-2, label = "var(_cons)")
  expect_manual_row_approx(fit, "cov\\(week,_cons\\)", c(-0.0984378, 0.2545767), tol = 2e-3, label = "cov")
  expect_manual_row_approx(fit, "var\\(Residual\\)", c(1.596829, 0.123198), tol = 2e-3, label = "var(Residual)")
  expect_manual_row_approx(fit, "chi2\\(3\\)\\s*=", 764.58, tol = 0.5, label = "LR chi2")

  sd <- manual_section(res, "SD_BEGIN", "RECOV_BEGIN")
  expect_manual_row_approx(sd, "sd\\(week\\)", c(0.6095286, 0.0666874), tol = 1e-3, label = "sd(week)")
  expect_manual_row_approx(sd, "sd\\(_cons\\)", c(2.612157, 0.2997895), tol = 2e-3, label = "sd(_cons)")
  expect_manual_row_approx(sd, "corr\\(week,_cons\\)", c(-0.0618257, 0.1575911), tol = 2e-3, label = "corr")
  expect_manual_row_approx(sd, "sd\\(Residual\\)", c(1.263657, 0.0487466), tol = 1e-3, label = "sd(Residual)")

  recov <- manual_section(res, "RECOV_BEGIN", "WCORR_BEGIN")
  expect_manual_row_approx(recov, "^\\s*_cons\\s+", c(-0.0618257, 1), tol = 1e-3, label = "recov _cons")

  wcorr <- manual_section(res, "WCORR_BEGIN", "REFF_BEGIN")
  expect_manual_output_match(wcorr, "Standard deviations and correlations for id = 1:")
  expect_manual_row_approx(wcorr, "^\\s*sd\\s+", c(2.9, 3.1, 3.3, 3.7, 4.1, 4.5, 5, 5.5, 6.1), tol = 0.1, label = "wcorr sd")

  reff <- manual_section(res, "REFF_BEGIN", "DESC_BEGIN")
  expect_manual_row_approx(reff, "^\\s*1\\.\\s+", c(1, 0.2369444, -0.3957636), tol = 1e-3, label = "id 1 u")
  expect_manual_row_approx(reff, "^\\s*10\\.\\s+", c(2, -1.584127, 0.510038), tol = 1e-3, label = "id 2 u")
  expect_manual_row_approx(reff, "^\\s*82\\.\\s+", c(10, 1.160324, 0.0030772), tol = 1e-3, label = "id 10 u")

  desc <- manual_section(res, "DESC_BEGIN", "INTSLP_BEGIN")
  expect_manual_output_match(desc, "BLUP r\\.e\\. for id: _cons")
  expect_manual_output_match(desc, "BLUP r\\.e\\. for id: week")

  islp <- manual_section(res, "INTSLP_BEGIN", "RS_BEGIN")
  expect_manual_row_approx(islp, "^\\s*1\\.\\s+", c(1, 19.59256, 5.814132), tol = 1e-3, label = "id 1 is")
  expect_manual_row_approx(islp, "^\\s*82\\.\\s+", c(10, 20.51594, 6.212973), tol = 1e-3, label = "id 10 is")

  rs <- manual_section(res, "RS_BEGIN")
  expect_manual_row_approx(rs, "^\\s*rs\\s+", c(432, 0, 0.8929356, -3.621446, 3.000929), tol = 5e-3, label = "rs sum")

  expect_manual_plot_saved(res, "ex1_fit.svg")
  expect_manual_plot_saved(res, "ex1_qnorm.svg")
})

test_that("ME manual 033 mixed postestimation: Example 2 pefrate.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "pefrate.dta", clear',
      'display "FIT_BEGIN"',
      'mixed wm || id:',
      'display "ICC_BEGIN"',
      'estat icc'
    ),
    data = "pefrate"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "ICC_BEGIN")
  expect_manual_output_match(fit, "Mixed-effects ML regression\\s+Number of obs\\s*=\\s*34")
  expect_manual_row_approx(fit, "Log likelihood\\s*=", -184.57839, tol = 1e-3, label = "ll")
  expect_manual_row_approx(fit, "^\\s*_cons\\s+", c(453.9118, 26.18617, 17.33, 0.000), tol = 1e-2, label = "_cons")
  expect_manual_row_approx(fit, "var\\(_cons\\)", c(11458.94, 3998.952), tol = 2.0, label = "var(_cons)")
  expect_manual_row_approx(fit, "var\\(Residual\\)", c(396.441, 135.9781), tol = 0.2, label = "var(Residual)")
  expect_manual_row_approx(fit, "chibar2\\(01\\)\\s*=", 46.27, tol = 0.1, label = "chibar2")

  icc <- manual_section(res, "ICC_BEGIN")
  expect_manual_row_approx(icc, "^\\s*id\\s+", c(0.9665602, 0.0159495, 0.9165853, 0.9870185), tol = 1e-3, label = "icc")
})

test_that("ME manual 033 mixed postestimation: Example 3 productivity.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "productivity.dta", clear',
      'mixed gsp private emp hwy water other unemp || region: || state:',
      'display "GRP_BEGIN"',
      'estat group',
      'display "LIST_BEGIN"',
      'predict gsp_region, fitted relevel(region)',
      'list gsp gsp_region in 1/10',
      'display "ICC_BEGIN"',
      'estat icc'
    ),
    data = "productivity"
  )

  expect_identical(res$status, 0L, info = res$output)

  grp <- manual_section(res, "GRP_BEGIN", "LIST_BEGIN")
  expect_manual_row_approx(grp, "^\\s*region\\s+", c(9, 51, 90.7, 136), tol = 0.1, label = "region")
  expect_manual_row_approx(grp, "^\\s*state\\s+", c(48, 17, 17.0, 17), tol = 0.1, label = "state")

  lst <- manual_section(res, "LIST_BEGIN", "ICC_BEGIN")
  expect_manual_row_approx(lst, "^\\s*1\\.\\s+", c(10.25478, 10.40529), tol = 2e-3, label = "obs 1")
  expect_manual_row_approx(lst, "^\\s*5\\.\\s+", c(10.42671, 10.54947), tol = 2e-3, label = "obs 5")
  expect_manual_row_approx(lst, "^\\s*10\\.\\s+", c(10.62082, 10.72794), tol = 2e-3, label = "obs 10")

  icc <- manual_section(res, "ICC_BEGIN")
  expect_manual_row_approx(icc, "^\\s*region\\s+", c(0.159893, 0.127627, 0.0287143, 0.5506202), tol = 2e-3, label = "region icc")
  expect_manual_row_approx(icc, "^\\s*state\\|region\\s+", c(0.8516265, 0.0301733, 0.7823466, 0.9016272), tol = 2e-3, label = "state|region icc")
})

test_that("ME manual 033 mixed postestimation: Example 4 veneer.dta Satterthwaite tests match manual", {
  res <- run_manual_example(
    c(
      'use "veneer.dta", clear',
      'display "FIT_BEGIN"',
      'mixed gcf followup base_gcf cda age || patient: followup, covariance(unstructured) || tooth:, reml nolog dfmethod(satterthwaite)',
      'display "TESTPARM_BEGIN"',
      'testparm *, small',
      'display "TEST_SMALL_BEGIN"',
      'test followup = age = 0, small',
      'display "TEST_CHI2_BEGIN"',
      'test followup = age = 0'
    ),
    data = "veneer"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "TESTPARM_BEGIN")
  expect_manual_row_approx(fit, "F\\(4,\\s*16\\.49\\)\\s*=", 1.87, tol = 0.05, label = "Satterthwaite F")
  expect_manual_row_approx(fit, "Prob > F\\s*=", 0.1638, tol = 5e-3, label = "Prob > F")
  expect_manual_row_approx(fit, "^\\s*age\\s+", c(-0.5773932, 0.2139656, -2.70, 0.022), tol = 2e-3, label = "age")

  tp <- manual_section(res, "TESTPARM_BEGIN", "TEST_SMALL_BEGIN")
  expect_manual_row_approx(tp, "F\\(\\s*4,\\s*16\\.49\\)\\s*=", 1.87, tol = 0.05, label = "testparm F")
  expect_manual_row_approx(tp, "Prob > F\\s*=", 0.1638, tol = 5e-3, label = "testparm p")

  ts <- manual_section(res, "TEST_SMALL_BEGIN", "TEST_CHI2_BEGIN")
  expect_manual_row_approx(ts, "F\\(\\s*2,\\s*10\\.75\\)\\s*=", 3.65, tol = 0.05, label = "test small F")
  expect_manual_row_approx(ts, "Prob > F\\s*=", 0.0617, tol = 5e-3, label = "test small p")

  tc <- manual_section(res, "TEST_CHI2_BEGIN")
  expect_manual_row_approx(tc, "chi2\\(\\s*2\\)\\s*=", 7.30, tol = 0.05, label = "test chi2")
  expect_manual_row_approx(tc, "Prob > chi2\\s*=", 0.0260, tol = 2e-3, label = "test chi2 p")
})

test_that("ME manual 033 mixed postestimation: Example 5 vptscores.dta Kenward-Roger contrasts and pwcompare match manual", {
  res <- run_manual_example(
    c(
      'use "vptscores.dta", clear',
      'display "FIT_BEGIN"',
      'mixed score signal##hour || subject:, reml dfmethod(kroger) nolog nogroup',
      'display "CONTRAST_SMALL_BEGIN"',
      'contrast signal##hour, small',
      'display "CONTRAST_CHI2_BEGIN"',
      'contrast signal##hour',
      'display "CONTRAST_DECOMP_BEGIN"',
      'contrast r.signal#ar.hour, small',
      'display "PW_SMALL_BEGIN"',
      'pwcompare hour, small',
      'display "PW_CHI2_BEGIN"',
      'pwcompare hour'
    ),
    data = "vptscores"
  )

  expect_identical(res$status, 0L, info = res$output)

  fit <- manual_section(res, "FIT_BEGIN", "CONTRAST_SMALL_BEGIN")
  expect_manual_output_match(fit, "Mixed-effects REML regression\\s+Number of obs\\s*=\\s*30")
  expect_manual_row_approx(fit, "F\\(7,\\s*16\\.08\\)\\s*=", 43.84, tol = 0.2, label = "F stat")
  expect_manual_row_approx(fit, "Log restricted-likelihood\\s*=", -32.9724, tol = 1e-3, label = "reml ll")
  expect_manual_row_approx(fit, "var\\(_cons\\)", c(0.2163751, 0.2345718), tol = 2e-3, label = "var(_cons)")
  expect_manual_row_approx(fit, "var\\(Residual\\)", c(0.574574, 0.2062107), tol = 2e-3, label = "var(Residual)")

  cs <- manual_section(res, "CONTRAST_SMALL_BEGIN", "CONTRAST_CHI2_BEGIN")
  expect_manual_row_approx(cs, "^\\s*signal\\s+", c(1, 5.95, 1.78, 0.2307), tol = 0.05, label = "contrast small signal")
  expect_manual_row_approx(cs, "^\\s*hour\\s+", c(3, 16.35, 100.62, 0.0000), tol = 0.5, label = "contrast small hour")
  expect_manual_row_approx(cs, "^\\s*signal#hour\\s+", c(3, 16.35, 9.66, 0.0007), tol = 0.1, label = "contrast small int")

  cc <- manual_section(res, "CONTRAST_CHI2_BEGIN", "CONTRAST_DECOMP_BEGIN")
  expect_manual_row_approx(cc, "^\\s*signal\\s+", c(1, 1.79, 0.1810), tol = 0.05, label = "contrast chi2 signal")
  expect_manual_row_approx(cc, "^\\s*hour\\s+", c(3, 304.95, 0.0000), tol = 1.0, label = "contrast chi2 hour")
  expect_manual_row_approx(cc, "^\\s*signal#hour\\s+", c(3, 29.35, 0.0000), tol = 0.2, label = "contrast chi2 int")

  cd <- manual_section(res, "CONTRAST_DECOMP_BEGIN", "PW_SMALL_BEGIN")
  expect_manual_row_approx(cd, "\\(2 vs 1\\)\\s+", c(1, 16.02, 1.74, 0.2056), tol = 0.05, label = "decomp 2v1")
  expect_manual_row_approx(cd, "\\(3 vs 2\\)\\s+", c(1, 16.37, 0.20, 0.6594), tol = 0.05, label = "decomp 3v2")
  expect_manual_row_approx(cd, "\\(4 vs 3\\)\\s+", c(1, 16.66, 16.57, 0.0008), tol = 0.1, label = "decomp 4v3")

  pws <- manual_section(res, "PW_SMALL_BEGIN", "PW_CHI2_BEGIN")
  expect_manual_row_approx(pws, "2 vs 1\\s+", c(0.75, 0.3790033, 16.0, -0.0533703, 1.55337), tol = 0.05, label = "pw small 2v1")
  expect_manual_row_approx(pws, "4 vs 3\\s+", c(2.842991, 0.4179739, 16.7, 1.959774, 3.726209), tol = 0.05, label = "pw small 4v3")

  pwc <- manual_section(res, "PW_CHI2_BEGIN")
  expect_manual_row_approx(pwc, "2 vs 1\\s+", c(0.75, 0.3790033, 0.0071672, 1.492833), tol = 2e-3, label = "pw chi2 2v1")
  expect_manual_row_approx(pwc, "4 vs 3\\s+", c(2.842991, 0.4145085, 2.03057, 3.655413), tol = 2e-3, label = "pw chi2 4v3")
})
