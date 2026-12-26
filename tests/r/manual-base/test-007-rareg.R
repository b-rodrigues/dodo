# Stata 19 Base Reference Manual — areg
# https://www.stata.com/manuals/rareg.pdf
#
# Example 1 (auto2.dta, 74 obs; 69 nonmissing on rep78):
#   use https://www.stata-press.com/data/r19/auto2
#   regress mpg weight gear_ratio b5.rep78
#   areg mpg weight gear_ratio, absorb(rep78)
#   (prose checks: test 1.rep78 2.rep78 3.rep78 4.rep78; test weight gear_ratio)
#   predict yhat
#   summarize mpg yhat if rep78 != .
#
# Example 2 is schematic syntax prose with no dataset:
#   areg depvar patient_vars, absorb(hospital) vce(cluster doctor)
#
# Example 3 (citypoll.dta, 27,307 obs, StataNow multi-absorption & interaction):
#   use https://www.stata-press.com/data/r19/citypoll, clear
#   areg pollution i.size carspc, absorb(district c.treecd#district) vce(cluster district)

test_that("areg: manual example 1 regress comparison and equivalence tests", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "regress mpg weight gear_ratio b5.rep78",
      "test 1.rep78 2.rep78 3.rep78 4.rep78",
      'display "TEST_REP_F=" r(F)',
      'display "TEST_REP_P=" r(p)',
      "test weight gear_ratio",
      'display "TEST_MOD_F=" r(F)',
      'display "TEST_MOD_P=" r(p)'
    ),
    data = "auto2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Header and ANOVA table.
  expect_manual_output_match(res, "Number of obs\\s*=\\s*69")
  expect_manual_output_match(res, "F\\(6,\\s*62\\)\\s*=\\s*21\\.31")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.6734")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.6418")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*3\\.5109")
  expect_manual_row_approx(res, "^\\s*Model\\s+", c(1575.97621, 6, 262.662702), tol = c(1e-4, 0, 1e-5), label = "regress Model SS")
  expect_manual_row_approx(res, "^\\s*Residual\\s+", c(764.226686, 62, 12.3262369), tol = c(1e-5, 0, 1e-6), label = "regress Residual SS")
  expect_manual_row_approx(res, "^\\s*Total\\s+", c(2340.2029, 68, 34.4147485), tol = c(1e-4, 0, 1e-6), label = "regress Total SS")

  # Coefficient table (including rep78 indicators and CIs).
  ci_tol <- c(1e-6, 1e-6, 1e-2, 5e-4, 1e-6, 1e-6)
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0051031, 0.0009206, -5.54, 0.000, -0.0069433, -0.003263), tol = ci_tol, label = "regress weight")
  expect_manual_row_approx(res, "^\\s*gear_ratio\\s+", c(0.901478, 1.565552, 0.58, 0.567, -2.228015, 4.030971), tol = ci_tol, label = "regress gear_ratio")
  expect_manual_row_approx(res, "^\\s*Poor\\s+", c(-2.036937, 2.740728, -0.74, 0.460, -7.515574, 3.4417), tol = ci_tol, label = "regress rep78 Poor")
  expect_manual_row_approx(res, "^\\s*Fair\\s+", c(-2.419822, 1.764338, -1.37, 0.175, -5.946682, 1.107039), tol = ci_tol, label = "regress rep78 Fair")
  expect_manual_row_approx(res, "^\\s*Average\\s+", c(-2.557432, 1.370912, -1.87, 0.067, -5.297846, 0.1829814), tol = ci_tol, label = "regress rep78 Average")
  expect_manual_row_approx(res, "^\\s*Good\\s+", c(-2.788389, 1.395259, -2.00, 0.050, -5.577473, 0.0006939), tol = ci_tol, label = "regress rep78 Good")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(36.23782, 7.01057, 5.17, 0.000, 22.22389, 50.25175), tol = c(1e-5, 1e-5, 1e-2, 5e-4, 1e-5, 1e-5), label = "regress _cons")

  # Wald tests matching areg's absorbed-indicator F and model F.
  expect_equal(manual_num(res, "TEST_REP_F"), 1.117, tolerance = 5e-4)
  expect_equal(manual_num(res, "TEST_REP_P"), 0.3565, tolerance = 5e-4)
  expect_equal(manual_num(res, "TEST_MOD_F"), 41.6413, tolerance = 5e-4)
  expect_equal(manual_num(res, "TEST_MOD_P"), 3.4318e-12, tolerance = 1e-13)
})

test_that("areg: manual example 1 absorbed-indicator regression, stored results, and predictions", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "areg mpg weight gear_ratio, absorb(rep78)",
      'display "E_N=" e(N)',
      'display "E_KABS=" e(k_absorb)',
      'display "E_MSS=" e(mss)',
      'display "E_TSS=" e(tss)',
      'display "E_DFM=" e(df_m)',
      'display "E_RSS=" e(rss)',
      'display "E_DFR=" e(df_r)',
      'display "E_DFA=" e(df_a)',
      'display "E_R2=" e(r2)',
      'display "E_R2A=" e(r2_a)',
      'display "E_RMSE=" e(rmse)',
      'display "E_LL=" e(ll)',
      'display "E_LL0=" e(ll_0)',
      'display "E_F=" e(F)',
      'display "E_P=" e(p)',
      'display "E_FA=" e(F_absorb)',
      'display "E_PA=" e(p_absorb)',
      'display "E_RANK=" e(rank)',
      'display "E_CMD=" e(cmd)',
      'display "E_DEP=" e(depvar)',
      'display "E_ABS=" e(absvar)',
      'display "E_VCE=" e(vce)',
      'display "E_TITLE=" e(title)',
      'display "E_PROPS=" e(properties)',
      'display "E_PRED=" e(predict)',
      'display "EB_1=" e(b)[1,1]',
      'display "EB_2=" e(b)[1,2]',
      'display "EB_3=" e(b)[1,3]',
      'display "ESE_1=" sqrt(e(V)[1,1])',
      'display "ESE_2=" sqrt(e(V)[2,2])',
      'display "ESE_3=" sqrt(e(V)[3,3])',
      'display "RT_ROWS=" rowsof(r(table))',
      'display "RT_COLS=" colsof(r(table))',
      "predict yhat",
      "summarize mpg yhat if rep78 != ."
    ),
    data = "auto2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Header and coefficient table from Example 1.
  expect_manual_output_match(res, "Linear regression, absorbing indicators")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*69")
  expect_manual_output_match(res, "Absorbed variable:\\s*rep78")
  expect_manual_output_match(res, "No\\. of categories\\s*=\\s*5")
  expect_manual_output_match(res, "F\\(2,\\s*62\\)\\s*=\\s*41\\.64")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.6734")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.6418")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*3\\.5109")

  expect_manual_row_approx(
    res,
    "^\\s*weight\\s+",
    c(-0.0051031, 0.0009206, -5.54, 0.000, -0.0069433, -0.003263),
    tol = c(1e-6, 1e-6, 1e-2, 5e-4, 1e-6, 1e-6),
    label = "areg weight"
  )
  expect_manual_row_approx(
    res,
    "^\\s*gear_ratio\\s+",
    c(0.901478, 1.565552, 0.58, 0.567, -2.228015, 4.030971),
    tol = c(1e-6, 1e-6, 1e-2, 5e-4, 1e-6, 1e-6),
    label = "areg gear_ratio"
  )
  expect_manual_row_approx(
    res,
    "^\\s*_cons\\s+",
    c(34.05889, 7.056383, 4.83, 0.000, 19.95338, 48.1644),
    tol = c(1e-5, 1e-5, 1e-2, 5e-4, 1e-5, 1e-5),
    label = "areg _cons"
  )
  expect_manual_output_match(
    res,
    "F test of absorbed indicators:\\s*F\\(4,\\s*62\\)\\s*=\\s*1\\.117\\s+Prob > F\\s*=\\s*0\\.356"
  )

  # predict message and summarize mpg yhat if rep78 != .
  expect_manual_output_match(res, "\\(option xb assumed; fitted values\\)")
  expect_manual_row_approx(res, "^\\s*mpg\\s+", c(69, 21.28986, 5.866408, 12, 41), tol = c(0, 1e-5, 1e-5, 0, 0), label = "summarize mpg")
  expect_manual_row_approx(res, "^\\s*yhat\\s+", c(69, 21.28986, 4.383224, 11.58643, 28.07367), tol = c(0, 1e-5, 1e-5, 1e-5, 1e-5), label = "summarize yhat")

  # Stored e() scalars.
  expect_equal(manual_num(res, "E_N"), 69)
  expect_equal(manual_num(res, "E_KABS"), 5)
  expect_equal(manual_num(res, "E_MSS"), 1575.976212, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_TSS"), 2340.202899, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_DFM"), 2)
  expect_equal(manual_num(res, "E_RSS"), 764.226686, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_DFR"), 62)
  expect_equal(manual_num(res, "E_DFA"), 4)
  expect_equal(manual_num(res, "E_R2"), 0.6734, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_R2A"), 0.6418, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_RMSE"), 3.5109, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_LL"), -180.870908, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_LL0"), -219.480840, tolerance = 1e-5)
  expect_equal(manual_num(res, "E_F"), 41.6413, tolerance = 5e-4)
  expect_equal(manual_num(res, "E_P"), 3.4318e-12, tolerance = 1e-13)
  expect_equal(manual_num(res, "E_FA"), 1.117, tolerance = 5e-4)
  expect_equal(manual_num(res, "E_PA"), 0.356, tolerance = 5e-4)
  expect_equal(manual_num(res, "E_RANK"), 3)

  # Stored e() macros.
  expect_identical(manual_tag(res, "E_CMD"), "areg")
  expect_identical(manual_tag(res, "E_DEP"), "mpg")
  expect_identical(manual_tag(res, "E_ABS"), "rep78")
  expect_identical(manual_tag(res, "E_VCE"), "ols")
  expect_identical(manual_tag(res, "E_TITLE"), "Linear regression, absorbing indicators")
  expect_identical(manual_tag(res, "E_PROPS"), "b V")
  expect_identical(manual_tag(res, "E_PRED"), "areg_p")

  # Stored e(b), e(V), and r(table).
  expect_equal(manual_num(res, "EB_1"), -0.0051031, tolerance = 1e-6)
  expect_equal(manual_num(res, "EB_2"), 0.901478, tolerance = 1e-6)
  expect_equal(manual_num(res, "EB_3"), 34.05889, tolerance = 1e-5)
  expect_equal(manual_num(res, "ESE_1"), 0.0009206, tolerance = 1e-6)
  expect_equal(manual_num(res, "ESE_2"), 1.565552, tolerance = 1e-6)
  expect_equal(manual_num(res, "ESE_3"), 7.056383, tolerance = 1e-5)
  expect_equal(manual_num(res, "RT_COLS"), 3)
  expect_gte(manual_num(res, "RT_ROWS"), 6)
})

test_that("areg: manual example 3 multiple absorbed terms with interaction and clustering", {
  res <- run_manual_example(
    c(
      'use "citypoll.dta", clear',
      "areg pollution i.size carspc, absorb(district c.treecd#district) vce(cluster district)",
      'display "E_N=" e(N)',
      'display "E_KABS=" e(k_absorb)',
      'display "E_NCLUST=" e(N_clust)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)',
      'display "E_F=" e(F)',
      'display "E_R2=" e(r2)',
      'display "E_R2A=" e(r2_a)',
      'display "E_RMSE=" e(rmse)',
      'display "E_CONV=" e(converged)'
    ),
    data = "citypoll"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Halperin APM header and model summary.
  expect_manual_output_match(res, "Halperin APM for regression coefficients:")
  expect_manual_output_match(res, "Linear regression, absorbing indicators")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*27,307")
  expect_manual_output_match(res, "F\\(4,\\s*726\\)\\s*=\\s*23106\\.04")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.8109")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.8002")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*3\\.9986")

  # Absorbed variables table and clustering note.
  expect_manual_output_match(res, "district\\s+727")
  expect_manual_output_match(res, "c\\.treecd#district\\s+727")
  expect_manual_output_match(res, "Std\\. err\\. adjusted for 727 clusters in district")

  # Coefficient table (including CIs).
  ci_tol <- c(1e-5, 1e-6, 1e-2, 5e-4, 1e-5, 1e-5)
  expect_manual_row_approx(res, "^\\s*Medium\\s+", c(7.928159, 0.0565309, 140.24, 0.000, 7.817175, 8.039142), tol = ci_tol, label = "Ex 3 size Medium")
  expect_manual_row_approx(res, "^\\s*Medium-large\\s+", c(15.91025, 0.066749, 238.36, 0.000, 15.7792, 16.04129), tol = ci_tol, label = "Ex 3 size Medium-large")
  expect_manual_row_approx(res, "^\\s*Large\\s+", c(23.9846, 0.1109023, 216.27, 0.000, 23.76687, 24.20232), tol = ci_tol, label = "Ex 3 size Large")
  expect_manual_row_approx(res, "^\\s*carspc\\s+", c(5.064777, 0.0738245, 68.61, 0.000, 4.919842, 5.209712), tol = ci_tol, label = "Ex 3 carspc")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(18.0525, 0.1423462, 126.82, 0.000, 17.77304, 18.33196), tol = ci_tol, label = "Ex 3 _cons")

  # Stored e() scalars.
  expect_equal(manual_num(res, "E_N"), 27307)
  expect_equal(manual_num(res, "E_KABS"), 1454)
  expect_equal(manual_num(res, "E_NCLUST"), 727)
  expect_equal(manual_num(res, "E_DFM"), 4)
  expect_equal(manual_num(res, "E_DFR"), 726)
  expect_equal(manual_num(res, "E_F"), 23106.04, tolerance = 5e-2)
  expect_equal(manual_num(res, "E_R2"), 0.8109, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_R2A"), 0.8002, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_RMSE"), 3.9986, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_CONV"), 1)
})

test_that("areg: R oracle reproduces Example 1 coefficients, absorbed F test, and predictions", {
  d <- manual_auto_df()
  dm <- d[stats::complete.cases(d[, c("mpg", "weight", "gear_ratio", "rep78")]), ]
  expect_equal(nrow(dm), 69)

  fit <- lm(mpg ~ weight + gear_ratio + factor(rep78), data = dm)
  X <- model.matrix(fit)
  k <- ncol(X)
  bread <- solve(crossprod(X))
  V <- summary(fit)$sigma^2 * bread
  b <- coef(fit)
  p <- prop.table(table(dm$rep78))

  # areg reports coefficients for weight/gear_ratio and an intercept normalized
  # so that the prediction at covariate means equals mean(mpg).
  L <- matrix(0, nrow = 3, ncol = k,
              dimnames = list(c("_cons", "weight", "gear_ratio"), names(b)))
  L[1, 1] <- 1
  L[1, 4:7] <- as.numeric(p[2:5])
  L[2, "weight"] <- 1
  L[3, "gear_ratio"] <- 1
  ba <- as.numeric(L %*% b)
  Va <- L %*% V %*% t(L)
  se <- unname(sqrt(diag(Va)))

  expect_equal(ba[1], 34.05889, tolerance = 1e-5)
  expect_equal(ba[2], -0.0051031, tolerance = 1e-7)
  expect_equal(ba[3], 0.901478, tolerance = 1e-6)
  expect_equal(se[1], 7.056383, tolerance = 1e-5)
  expect_equal(se[2], 0.0009206, tolerance = 1e-7)
  expect_equal(se[3], 1.565552, tolerance = 1e-6)

  # Model F tests weight and gear_ratio jointly = 41.64.
  idx <- 2:3
  Fmodel <- as.numeric(t(ba[idx]) %*% solve(Va[idx, idx]) %*% ba[idx]) / 2
  expect_equal(Fmodel, 41.64, tolerance = 5e-3)

  # Absorbed-indicator F test compares the full dummy model with the restricted
  # model excluding all rep78 indicators.
  fit_r <- lm(mpg ~ weight + gear_ratio, data = dm)
  Fabsorb <- ((sum(resid(fit_r)^2) - sum(resid(fit)^2)) / 4) /
    (sum(resid(fit)^2) / df.residual(fit))
  expect_equal(Fabsorb, 1.117, tolerance = 5e-4)
  expect_equal(pf(Fabsorb, 4, df.residual(fit), lower.tail = FALSE), 0.356, tolerance = 5e-4)

  expect_equal(summary(fit)$r.squared, 0.6734, tolerance = 1e-4)
  expect_equal(summary(fit)$adj.r.squared, 0.6418, tolerance = 1e-4)
  expect_equal(summary(fit)$sigma, 3.5109, tolerance = 1e-4)

  # Example 1 summarizes yhat only for the 69 observations with rep78 != .
  Xb <- cbind(rep(1, nrow(dm)), dm$weight, dm$gear_ratio)
  yhat <- as.numeric(Xb %*% ba)
  expect_equal(length(yhat), 69)
  expect_equal(mean(yhat), 21.28986, tolerance = 1e-5)
  expect_equal(sd(yhat), 4.383224, tolerance = 1e-5)
  expect_equal(min(yhat), 11.58643, tolerance = 1e-5)
  expect_equal(max(yhat), 28.07367, tolerance = 1e-5)
})
