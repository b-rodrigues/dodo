# Stata 19 Base Reference Manual — ivregress postestimation
# https://www.stata.com/manuals/rivregresspostestimation.pdf
#
# Covers every runnable offline example from the manual (dataset: hsng.dta):
#   Example 1: ivregress 2sls rent pcturban (hsngval = faminc i.region)
#              estat endogenous
#   Example 2: ivregress 2sls rent pcturban (hsngval = faminc i.region), vce(robust)
#              estat endogenous
#   Example 3: ivregress 2sls rent pcturban (hsngval = faminc i.region)
#              estat firststage
#   Example 4: ivregress 2sls rent pcturban (hsngval faminc = i.region popden)
#              estat firststage
#   Example 5: ivregress 2sls rent pcturban (hsngval = faminc i.region)
#              estat overid
#              ivregress 2sls rent pcturban (hsngval = faminc i.region), vce(robust)
#              estat overid
#   Example 6: ivregress 2sls rent pcturban (hsngval = i.region), vce(robust)
#              estat weakrobust, rseed(12345)
#              estat weakrobust, ci rseed(12345)
#
# Note: schematic syntax illustrations (e.g., `ivregress depvar ... (y1 y2 y3 = ...)`
# and `estat endogenous y2 y3`) are not runnable examples.

test_that("ivregress postestimation: manual example 1 tests of endogeneity (nonrobust)", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "ivregress 2sls rent pcturban (hsngval = faminc i.region)",
      "estat endogenous",
      'display "DURBIN=" r(durbin)',
      'display "P_DURBIN=" r(p_durbin)',
      'display "WU=" r(wu)',
      'display "P_WU=" r(p_wu)',
      'display "DF=" r(df)',
      'display "WUDF_R=" r(wudf_r)'
    ),
    data = "hsng"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*Tests of endogeneity\\s*$")
  expect_manual_output_match(res, "^\\s*H0: Variables are exogenous\\s*$")
  expect_manual_output_match(res, "Durbin \\(score\\) chi2\\(1\\)\\s+=\\s+12\\.8473\\s+\\(p = 0\\.0003\\)")
  expect_manual_output_match(res, "Wu-Hausman F\\(1,46\\)\\s+=\\s+15\\.9067\\s+\\(p = 0\\.0002\\)")

  expect_equal(manual_num(res, "DURBIN"), 12.8473, tolerance = 5e-5)
  expect_equal(manual_num(res, "P_DURBIN"), 0.0003, tolerance = 5e-5)
  expect_equal(manual_num(res, "WU"), 15.9067, tolerance = 5e-5)
  expect_equal(manual_num(res, "P_WU"), 0.0002, tolerance = 5e-5)
  expect_equal(manual_num(res, "DF"), 1, tolerance = 0)
  expect_equal(manual_num(res, "WUDF_R"), 46, tolerance = 0)
})

test_that("ivregress postestimation: manual example 2 tests of endogeneity (robust)", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "ivregress 2sls rent pcturban (hsngval = faminc i.region), vce(robust)",
      "estat endogenous",
      'display "R_SCORE=" r(r_score)',
      'display "P_R_SCORE=" r(p_r_score)',
      'display "REGF=" r(regF)',
      'display "P_REGF=" r(p_regF)',
      'display "DF=" r(df)',
      'display "REGFDF_N=" r(regFdf_n)',
      'display "REGFDF_R=" r(regFdf_r)'
    ),
    data = "hsng"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "^\\s*Tests of endogeneity\\s*$")
  expect_manual_output_match(res, "^\\s*H0: Variables are exogenous\\s*$")
  expect_manual_output_match(res, "Robust score chi2\\(1\\)\\s+=\\s+2\\.10428\\s+\\(p = 0\\.1469\\)")
  expect_manual_output_match(res, "Robust regression F\\(1,46\\)\\s+=\\s+4\\.31101\\s+\\(p = 0\\.0435\\)")

  expect_equal(manual_num(res, "R_SCORE"), 2.10428, tolerance = 5e-6)
  expect_equal(manual_num(res, "P_R_SCORE"), 0.1469, tolerance = 5e-5)
  expect_equal(manual_num(res, "REGF"), 4.31101, tolerance = 5e-6)
  expect_equal(manual_num(res, "P_REGF"), 0.0435, tolerance = 5e-5)
  expect_equal(manual_num(res, "DF"), 1, tolerance = 0)
  expect_equal(manual_num(res, "REGFDF_N"), 1, tolerance = 0)
  expect_equal(manual_num(res, "REGFDF_R"), 46, tolerance = 0)
})

test_that("ivregress postestimation: manual example 3 first-stage diagnostics (single endogenous)", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "ivregress 2sls rent pcturban (hsngval = faminc i.region)",
      "estat firststage",
      'display "MINEIG=" r(mineig)',
      "matrix _sr = r(singleresults)",
      'display "SR_ROWS=" rowsof(_sr)',
      'display "SR_COLS=" colsof(_sr)',
      'display "SR_11=" _sr[1,1]',
      'display "SR_12=" _sr[1,2]',
      'display "SR_13=" _sr[1,3]',
      'display "SR_14=" _sr[1,4]',
      'display "SR_15=" _sr[1,5]',
      "capture confirm matrix r(mineigcv)",
      'display "HAS_MINEIGCV=" (_rc == 0)',
      "if _rc == 0 {",
      "  matrix _cv = r(mineigcv)",
      '  display "CV_ROWS=" rowsof(_cv)',
      '  display "CV_COLS=" colsof(_cv)',
      '  display "CV_11=" _cv[1,1]',
      '  display "CV_12=" _cv[1,2]',
      '  display "CV_13=" _cv[1,3]',
      '  display "CV_14=" _cv[1,4]',
      '  display "CV_21=" _cv[2,1]',
      '  display "CV_22=" _cv[2,2]',
      '  display "CV_23=" _cv[2,3]',
      '  display "CV_24=" _cv[2,4]',
      '  display "CV_31=" _cv[3,1]',
      '  display "CV_32=" _cv[3,2]',
      '  display "CV_33=" _cv[3,3]',
      '  display "CV_34=" _cv[3,4]',
      "}"
    ),
    data = "hsng"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "First-stage regression summary statistics")
  expect_manual_output_match(res, "Adjusted\\s+Partial")
  expect_manual_output_match(res, "Variable\\s+R-sq\\.\\s+R-sq\\.\\s+R-sq\\.\\s+F\\(4,44\\)\\s+Prob > F")
  expect_manual_output_match(res, "hsngval\\s+0\\.6908\\s+0\\.6557\\s+0\\.5473\\s+13\\.2978\\s+0\\.0000")
  expect_manual_output_match(res, "Minimum eigenvalue statistic = 13\\.2978")
  expect_manual_output_match(res, "Critical Values\\s+# of endogenous regressors:\\s+1")
  expect_manual_output_match(res, "H0: Instruments are weak\\s+# of excluded instruments:\\s+4")
  expect_manual_output_match(res, "\\b5%\\s+10%\\s+20%\\s+30%")
  expect_manual_output_match(res, "2SLS relative bias\\s+16\\.85\\s+10\\.27\\s+6\\.71\\s+5\\.34")
  expect_manual_output_match(res, "\\b10%\\s+15%\\s+20%\\s+25%")
  expect_manual_output_match(res, "2SLS size of nominal 5% Wald test\\s+24\\.58\\s+13\\.96\\s+10\\.26\\s+8\\.31")
  expect_manual_output_match(res, "LIML size of nominal 5% Wald test\\s+5\\.44\\s+3\\.87\\s+3\\.30\\s+2\\.98")

  expect_equal(manual_num(res, "MINEIG"), 13.2978, tolerance = 5e-5)
  expect_equal(manual_num(res, "SR_ROWS"), 1, tolerance = 0)
  expect_equal(manual_num(res, "SR_COLS"), 5, tolerance = 0)
  expect_equal(manual_num(res, "SR_11"), 0.6908, tolerance = 5e-5)
  expect_equal(manual_num(res, "SR_12"), 0.6557, tolerance = 5e-5)
  expect_equal(manual_num(res, "SR_13"), 0.5473, tolerance = 5e-5)
  expect_equal(manual_num(res, "SR_14"), 13.2978, tolerance = 5e-5)
  expect_equal(manual_num(res, "SR_15"), 0.0000, tolerance = 5e-5)

  expect_equal(manual_num(res, "HAS_MINEIGCV"), 1, tolerance = 0)
  expect_equal(manual_num(res, "CV_ROWS"), 3, tolerance = 0)
  expect_equal(manual_num(res, "CV_COLS"), 4, tolerance = 0)
  expect_equal(manual_num(res, "CV_11"), 16.85, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_12"), 10.27, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_13"), 6.71, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_14"), 5.34, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_21"), 24.58, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_22"), 13.96, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_23"), 10.26, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_24"), 8.31, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_31"), 5.44, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_32"), 3.87, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_33"), 3.30, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_34"), 2.98, tolerance = 5e-3)
})

test_that("ivregress postestimation: manual example 4 first-stage diagnostics (multiple endogenous)", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "ivregress 2sls rent pcturban (hsngval faminc = i.region popden)",
      "estat firststage",
      'display "MINEIG=" r(mineig)',
      "matrix _mr = r(multiresults)",
      'display "MR_ROWS=" rowsof(_mr)',
      'display "MR_COLS=" colsof(_mr)',
      'display "MR_11=" _mr[1,1]',
      'display "MR_12=" _mr[1,2]',
      'display "MR_21=" _mr[2,1]',
      'display "MR_22=" _mr[2,2]',
      "capture confirm matrix r(mineigcv)",
      'display "HAS_MINEIGCV=" (_rc == 0)',
      "if _rc == 0 {",
      "  matrix _cv = r(mineigcv)",
      '  display "CV_ROWS=" rowsof(_cv)',
      '  display "CV_COLS=" colsof(_cv)',
      '  display "CV_11=" _cv[1,1]',
      '  display "CV_14=" _cv[1,4]',
      '  display "CV_21=" _cv[2,1]',
      '  display "CV_31=" _cv[3,1]',
      "}"
    ),
    data = "hsng"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Shea['’]s partial R-squared")
  expect_manual_output_match(res, "Variable\\s+Shea['’]s\\s+partial R-sq\\.\\s+Shea['’]s\\s+adj\\. partial R-sq\\.")
  expect_manual_output_match(res, "hsngval\\s+0\\.3477\\s+0\\.2897")
  expect_manual_output_match(res, "faminc\\s+0\\.1893\\s+0\\.1173")
  expect_manual_output_match(res, "Minimum eigenvalue statistic = 2\\.51666")
  expect_manual_output_match(res, "Critical Values\\s+# of endogenous regressors:\\s+2")
  expect_manual_output_match(res, "H0: Instruments are weak\\s+# of excluded instruments:\\s+4")
  expect_manual_output_match(res, "2SLS relative bias\\s+11\\.04\\s+7\\.56\\s+5\\.57\\s+4\\.73")
  expect_manual_output_match(res, "2SLS size of nominal 5% Wald test\\s+16\\.87\\s+9\\.93\\s+7\\.54\\s+6\\.28")
  expect_manual_output_match(res, "LIML size of nominal 5% Wald test\\s+4\\.72\\s+3\\.39\\s+2\\.99\\s+2\\.79")

  expect_equal(manual_num(res, "MINEIG"), 2.51666, tolerance = 5e-6)
  expect_equal(manual_num(res, "MR_ROWS"), 2, tolerance = 0)
  expect_equal(manual_num(res, "MR_COLS"), 2, tolerance = 0)
  expect_equal(manual_num(res, "MR_11"), 0.3477, tolerance = 5e-5)
  expect_equal(manual_num(res, "MR_12"), 0.2897, tolerance = 5e-5)
  expect_equal(manual_num(res, "MR_21"), 0.1893, tolerance = 5e-5)
  expect_equal(manual_num(res, "MR_22"), 0.1173, tolerance = 5e-5)

  expect_equal(manual_num(res, "HAS_MINEIGCV"), 1, tolerance = 0)
  expect_equal(manual_num(res, "CV_ROWS"), 3, tolerance = 0)
  expect_equal(manual_num(res, "CV_COLS"), 4, tolerance = 0)
  expect_equal(manual_num(res, "CV_11"), 11.04, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_14"), 4.73, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_21"), 16.87, tolerance = 5e-3)
  expect_equal(manual_num(res, "CV_31"), 4.72, tolerance = 5e-3)
})

test_that("ivregress postestimation: manual example 5 overidentification tests", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "ivregress 2sls rent pcturban (hsngval = faminc i.region)",
      "estat overid",
      'display "DF_NR=" r(df)',
      'display "SARGAN=" r(sargan)',
      'display "P_SARGAN=" r(p_sargan)',
      'display "BASMANN=" r(basmann)',
      'display "P_BASMANN=" r(p_basmann)',
      "ivregress 2sls rent pcturban (hsngval = faminc i.region), vce(robust)",
      "estat overid",
      'display "DF_R=" r(df)',
      'display "SCORE=" r(score)',
      'display "P_SCORE=" r(p_score)'
    ),
    data = "hsng"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Tests of overidentifying restrictions:")
  expect_manual_output_match(res, "Sargan \\(score\\) chi2\\(3\\) =\\s+11\\.2877\\s+\\(p = 0\\.0103\\)")
  expect_manual_output_match(res, "Basmann chi2\\(3\\)\\s+=\\s+12\\.8294\\s+\\(p = 0\\.0050\\)")
  expect_manual_output_match(res, "Test of overidentifying restrictions:")
  expect_manual_output_match(res, "Score chi2\\(3\\)\\s+=\\s+6\\.8364\\s+\\(p = 0\\.0773\\)")

  expect_equal(manual_num(res, "DF_NR"), 3, tolerance = 0)
  expect_equal(manual_num(res, "SARGAN"), 11.2877, tolerance = 5e-5)
  expect_equal(manual_num(res, "P_SARGAN"), 0.0103, tolerance = 5e-5)
  expect_equal(manual_num(res, "BASMANN"), 12.8294, tolerance = 5e-5)
  expect_equal(manual_num(res, "P_BASMANN"), 0.0050, tolerance = 5e-5)
  expect_equal(manual_num(res, "DF_R"), 3, tolerance = 0)
  expect_equal(manual_num(res, "SCORE"), 6.8364, tolerance = 5e-5)
  expect_equal(manual_num(res, "P_SCORE"), 0.0773, tolerance = 5e-5)
})

test_that("ivregress postestimation: manual example 6a weakrobust CLR test", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "ivregress 2sls rent pcturban (hsngval = i.region), vce(robust)",
      "estat weakrobust, rseed(12345)",
      'display "CLR=" r(clr)',
      'display "P_CLR=" r(p_clr)',
      'display "J=" r(J)',
      'display "RK=" r(rk)',
      'display "REPS=" r(reps)',
      'display "RSEED=" r(rseed)'
    ),
    data = "hsng"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Test robust to weak instruments")
  expect_manual_output_match(res, "Model VCE:\\s*Robust")
  expect_manual_output_match(res, "\\( 1\\)\\s+hsngval = 0")
  expect_manual_output_match(res, "Cond\\. likelihood-ratio \\(CLR\\) test =\\s+5\\.48")
  expect_manual_output_match(res, "Prob > CLR =\\s+0\\.0255")
  expect_manual_output_match(res, "25,000 replications")

  expect_equal(manual_num(res, "CLR"), 5.48, tolerance = 5e-3)
  expect_equal(manual_num(res, "P_CLR"), 0.0255, tolerance = 5e-4)
  expect_true(is.finite(manual_num(res, "J")))
  expect_true(is.finite(manual_num(res, "RK")))
  expect_equal(manual_num(res, "REPS"), 25000, tolerance = 0)
  expect_equal(manual_num(res, "RSEED"), 12345, tolerance = 0)
})

test_that("ivregress postestimation: manual example 6b weakrobust CLR confidence interval", {
  res <- run_manual_example(
    c(
      'use "hsng.dta", clear',
      "ivregress 2sls rent pcturban (hsngval = i.region), vce(robust)",
      "estat weakrobust, ci rseed(12345)",
      'display "CLR_NGRID=" r(clr_ngrid)',
      'display "REPS=" r(reps)',
      'display "RSEED=" r(rseed)',
      "matrix _ci = r(clr_ci)",
      'display "CI_LB=" _ci[1,1]',
      'display "CI_UB=" _ci[1,2]',
      "matrix _fb = r(clr_finalbound)",
      'display "FB_LB=" _fb[1,1]',
      'display "FB_UB=" _fb[1,2]'
    ),
    data = "hsng"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Searching for CI bounds:")
  expect_manual_output_match(res, "Iteration 0:\\s*Grid points = 500")
  expect_manual_output_match(res, "Iteration 1:\\s*Grid points = 1,000")
  expect_manual_output_match(res, "\\(CI computed using 1,000 grid points on \\[-\\.003591, \\.006664\\]\\)")
  expect_manual_output_match(res, "Confidence interval robust to weak instruments")
  expect_manual_output_match(res, "Model VCE:\\s*Robust")
  expect_manual_output_match(res, "Coefficient\\s+\\[95% conf\\. interval\\]")
  expect_manual_row_approx(res, "^\\s*hsngval\\s+", c(0.0015365, 0.0002263, 0.002857), tol = 1e-6)

  expect_equal(manual_num(res, "CLR_NGRID"), 1000, tolerance = 0)
  expect_equal(manual_num(res, "REPS"), 25000, tolerance = 0)
  expect_equal(manual_num(res, "RSEED"), 12345, tolerance = 0)
  expect_equal(manual_num(res, "CI_LB"), 0.0002263, tolerance = 1e-6)
  expect_equal(manual_num(res, "CI_UB"), 0.002857, tolerance = 1e-6)
  expect_equal(manual_num(res, "FB_LB"), -0.003591, tolerance = 1e-6)
  expect_equal(manual_num(res, "FB_UB"), 0.006664, tolerance = 1e-6)
})

test_that("ivregress postestimation: R oracle reproduces endogeneity, first-stage, Shea, and overid statistics", {
  d <- as.data.frame(haven::read_dta(manual_data_path("hsng")))
  n <- nrow(d)

  # Example 1: Durbin & Wu-Hausman
  first_stage <- lm(hsngval ~ pcturban + faminc + factor(region), data = d)
  v <- resid(first_stage)
  ols <- lm(rent ~ pcturban + hsngval, data = d)
  aux <- lm(rent ~ pcturban + hsngval + v, data = d)
  t_aux <- summary(aux)$coefficients["v", "t value"]
  wu <- t_aux^2
  durbin <- n * (sum(resid(ols)^2) - sum(resid(aux)^2)) / sum(resid(ols)^2)
  expect_equal(round(durbin, 4), 12.8473)
  expect_equal(round(pchisq(durbin, 1, lower.tail = FALSE), 4), 0.0003)
  expect_equal(round(wu, 4), 15.9067)
  expect_equal(round(pf(wu, 1, 46, lower.tail = FALSE), 4), 0.0002)

  # Example 3: single-endogenous first-stage stats
  reduced <- lm(hsngval ~ pcturban, data = d)
  rss_full <- sum(resid(first_stage)^2)
  rss_red <- sum(resid(reduced)^2)
  r2 <- summary(first_stage)$r.squared
  adj_r2 <- summary(first_stage)$adj.r.squared
  partial_r2 <- (rss_red - rss_full) / rss_red
  f_stat <- ((rss_red - rss_full) / 4) / (rss_full / 44)
  expect_equal(round(r2, 4), 0.6908)
  expect_equal(round(adj_r2, 4), 0.6557)
  expect_equal(round(partial_r2, 4), 0.5473)
  expect_equal(round(f_stat, 4), 13.2978)

  # Example 4: Shea's partial R-squared and Cragg-Donald minimum eigenvalue
  fs_h <- lm(hsngval ~ pcturban + factor(region) + popden, data = d)
  fs_f <- lm(faminc ~ pcturban + factor(region) + popden, data = d)
  d$h_hat <- fitted(fs_h)
  d$f_hat <- fitted(fs_f)

  shea_h <- summary(lm(resid(lm(hsngval ~ faminc + pcturban, data = d)) ~
    resid(lm(h_hat ~ f_hat + pcturban, data = d))))$r.squared
  shea_h_adj <- 1 - (1 - shea_h) * (n - 1) / (n - 6 + 1)
  shea_f <- summary(lm(resid(lm(faminc ~ hsngval + pcturban, data = d)) ~
    resid(lm(f_hat ~ h_hat + pcturban, data = d))))$r.squared
  shea_f_adj <- 1 - (1 - shea_f) * (n - 1) / (n - 6 + 1)
  expect_equal(round(shea_h, 4), 0.3477)
  expect_equal(round(shea_h_adj, 4), 0.2897)
  expect_equal(round(shea_f, 4), 0.1893)
  expect_equal(round(shea_f_adj, 4), 0.1173)

  Y <- as.matrix(d[, c("hsngval", "faminc")])
  X1 <- model.matrix(~ pcturban, data = d)
  X2 <- model.matrix(~ factor(region) + popden, data = d)[, -1]
  Z <- cbind(X1, X2)
  MZ <- diag(n) - Z %*% solve(crossprod(Z)) %*% t(Z)
  MX1 <- diag(n) - X1 %*% solve(crossprod(X1)) %*% t(X1)
  Sigma_vv <- (t(Y) %*% MZ %*% Y) / (n - ncol(Z))
  eig <- eigen(Sigma_vv, symmetric = TRUE)
  S_inv_half <- eig$vectors %*% diag(1 / sqrt(eig$values)) %*% t(eig$vectors)
  G <- (1 / ncol(X2)) * S_inv_half %*% t(Y) %*% MX1 %*% X2 %*%
    solve(t(X2) %*% MX1 %*% X2) %*% t(X2) %*% MX1 %*% Y %*% S_inv_half
  expect_equal(round(min(eigen(G, symmetric = TRUE)$values), 5), 2.51666)

  # Example 5: Sargan, Basmann, and Wooldridge robust overid score
  d$hvhat <- fitted(first_stage)
  b <- coef(lm(rent ~ hvhat + pcturban, data = d))
  u <- d$rent - (b[1] + b[2] * d$hsngval + b[3] * d$pcturban)
  sargan <- n * summary(lm(u ~ pcturban + faminc + factor(region), data = d))$r.squared
  basmann <- sargan * (n - 6) / (n - sargan)
  expect_equal(round(sargan, 4), 11.2877)
  expect_equal(round(pchisq(sargan, 3, lower.tail = FALSE), 4), 0.0103)
  expect_equal(round(basmann, 4), 12.8294)
  expect_equal(round(pchisq(basmann, 3, lower.tail = FALSE), 4), 0.0050)

  Q <- model.matrix(~ factor(region), data = d)[, -1]
  Qhat <- apply(Q, 2, function(q) resid(lm(q ~ d$hvhat + d$pcturban)))
  K <- Qhat * u
  score_overid <- n - sum(resid(lm(rep(1, n) ~ 0 + K))^2)
  expect_equal(round(score_overid, 4), 6.8364)
  expect_equal(round(pchisq(score_overid, 3, lower.tail = FALSE), 4), 0.0773)
})
