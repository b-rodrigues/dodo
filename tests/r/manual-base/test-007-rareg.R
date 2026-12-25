# Stata 19 Base Reference Manual — areg
# https://www.stata.com/manuals/rareg.pdf
#
# Example 1 fits `areg mpg weight gear_ratio, absorb(rep78)` on the automobile
# data (the in-repo auto.dta has the same 74 observations, with 5 missing on
# rep78, yielding the manual's 69 estimation observations). The manual also runs
# `predict yhat` and `summarize mpg yhat if rep78 != .`.
#
# Manual areg output:
#   Number of obs = 69, Absorbed variable: rep78, No. of categories = 5,
#   F(2, 62) = 41.64, Prob > F = 0.0000, R-squared = 0.6734,
#   Adj R-squared = 0.6418, Root MSE = 3.5109
#   weight:     -.0051031  .0009206  -5.54  0.000  [-.0069433, -.003263]
#   gear_ratio: .901478    1.565552   0.58  0.567  [-2.228015, 4.030971]
#   _cons:      34.05889   7.056383   4.83  0.000  [19.95338, 48.1644]
#   F test of absorbed indicators: F(4, 62) = 1.117, Prob > F = 0.356
# Manual summarize after predict:
#   mpg  69  21.28986  5.866408  12       41
#   yhat 69  21.28986  4.383224  11.58643 28.07367

test_that("areg: manual example 1 absorbed-indicator regression and predictions", {
  res <- run_do_string(
    c(
      "sysuse auto, clear",
      "areg mpg weight gear_ratio, absorb(rep78)",
      'display "E_N=" e(N)',
      'display "E_KABS=" e(k_absorb)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)',
      'display "E_R2=" e(r2)',
      'display "E_R2A=" e(r2_a)',
      'display "E_RMSE=" e(rmse)',
      'display "E_F=" e(F)',
      'display "E_FA=" e(F_absorb)',
      'display "E_PA=" e(p_absorb)',
      "predict yhat",
      "summarize mpg yhat if rep78 != ."
    ),
    input_df = manual_auto_df(),
    input_name = "auto.dta",
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Header and coefficient table from Example 1.
  expect_manual_output_match(res, "Linear regression, absorbing indicators")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*69")
  expect_manual_output_match(res, "Absorbed variable:\\s*rep78")
  expect_manual_output_match(res, "No\\. of categories\\s*=\\s*5")
  expect_manual_output_match(res, "F\\(2,\\s*62\\)\\s*=\\s*41\\.64")
  expect_manual_output_match(res, "Probability > F|Prob > F\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "R-squared\\s*=\\s*0\\.6734")
  expect_manual_output_match(res, "Adj R-squared\\s*=\\s*0\\.6418")
  expect_manual_output_match(res, "Root MSE\\s*=\\s*3\\.5109")
  expect_manual_output_match(res, "weight\\s+-\\.0051031\\s+\\.0009206\\s+-5\\.54\\s+0\\.000")
  expect_manual_output_match(res, "gear_ratio\\s+\\.901478\\s+1\\.565552\\s+0\\.58\\s+0\\.567")
  expect_manual_output_match(res, "_cons\\s+34\\.05889\\s+7\\.056383\\s+4\\.83\\s+0\\.000")
  expect_manual_output_match(
    res,
    "F test of absorbed indicators:\\s*F\\(4,\\s*62\\)\\s*=\\s*1\\.117\\s+Prob > F\\s*=\\s*0\\.356"
  )

  # summarize mpg yhat if rep78 != .
  expect_manual_output_match(res, "mpg\\s+69\\s+21\\.28986\\s+5\\.866408\\s+12\\s+41")
  expect_manual_output_match(
    res,
    "yhat\\s+69\\s+21\\.28986\\s+4\\.383224\\s+11\\.58643\\s+28\\.07367"
  )

  # Stored e() scalars.
  expect_equal(manual_num(res, "E_N"), 69)
  expect_equal(manual_num(res, "E_KABS"), 5)
  expect_equal(manual_num(res, "E_DFM"), 2)
  expect_equal(manual_num(res, "E_DFR"), 62)
  expect_equal(manual_num(res, "E_R2"), 0.6734, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_R2A"), 0.6418, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_RMSE"), 3.5109, tolerance = 1e-4)
  expect_equal(manual_num(res, "E_F"), 41.64, tolerance = 5e-3)
  expect_equal(manual_num(res, "E_FA"), 1.117, tolerance = 5e-4)
  expect_equal(manual_num(res, "E_PA"), 0.356, tolerance = 5e-4)
})

test_that("areg: R oracle reproduces Example 1 coefficients, absorbed F test, and predictions", {
  d <- manual_auto_df()
  dm <- d[stats::complete.cases(d[, c("mpg", "weight", "gear_ratio", "rep78")]), ]
  expect_equal(nrow(dm), 69)

  fit <- lm(mpg ~ weight + gear_ratio + factor(rep78), data = dm)
  X <- model.matrix(fit)
  e <- resid(fit)
  n <- nrow(X)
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
