test_that("areg matches dummy-variable OLS in R exactly", {
  set.seed(42)
  n <- 60
  grp <- rep(1:6, each = 10)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  fe <- c(-2, -1, 0, 1, 2, 3)[grp]
  y <- 5 + 1.5 * x1 - 0.8 * x2 + fe + rnorm(n, sd = 0.5)
  df <- data.frame(y = y, x1 = x1, x2 = x2, grp = grp)

  fit <- lm(y ~ x1 + x2 + factor(grp), data = df)
  b <- coef(fit)
  se <- summary(fit)$coefficients[, "Std. Error"]
  r2 <- summary(fit)$r.squared
  r2_a <- summary(fit)$adj.r.squared
  rmse <- summary(fit)$sigma

  res <- run_do_string(c(
    'use "input.dta", clear',
    'areg y x1 x2, absorb(grp)',
    sprintf('assert abs(_b[x1] - %.12f) < 1e-8', b[["x1"]]),
    sprintf('assert abs(_b[x2] - %.12f) < 1e-8', b[["x2"]]),
    sprintf('assert abs(_se[x1] - %.12f) < 1e-8', se[["x1"]]),
    sprintf('assert abs(_se[x2] - %.12f) < 1e-8', se[["x2"]]),
    sprintf('assert abs(e(r2) - %.12f) < 1e-8', r2),
    sprintf('assert abs(e(r2_a) - %.12f) < 1e-8', r2_a),
    sprintf('assert abs(e(rmse) - %.12f) < 1e-8', rmse),
    'assert e(df_a) == 5',
    'assert e(df_r) == 52',
    'assert e(N) == 60'
  ), input_df = df)
  expect_identical(res$status, 0L, info = res$output)
})

test_that("weighted regress ([aw=], [fw=], [pw=]), test, and lincom match R ground truth", {
  set.seed(99)
  n <- 50
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  w <- runif(n, 0.5, 3.0)
  fw <- sample(1:3, n, replace = TRUE)
  y <- 2 + 1.2 * x1 - 0.7 * x2 + rnorm(n, sd = 0.8)
  df <- data.frame(y = y, x1 = x1, x2 = x2, w = w, fw = fw)

  # Analytic weights: lm(y ~ x1 + x2, weights = w) gives identical slopes & SEs
  fit_aw <- lm(y ~ x1 + x2, data = df, weights = w)
  b_aw <- coef(fit_aw)
  se_aw <- summary(fit_aw)$coefficients[, "Std. Error"]

  # Unweighted OLS + exact lincom & Wald F test
  fit_ols <- lm(y ~ x1 + x2, data = df)
  b_ols <- coef(fit_ols)
  V_ols <- vcov(fit_ols)
  # lincom: 2*x1 - x2
  cvec <- c(0, 2, -1)
  lc_est <- sum(cvec * b_ols)
  lc_se <- sqrt(as.numeric(t(cvec) %*% V_ols %*% cvec))
  lc_t <- lc_est / lc_se
  lc_p <- 2 * pt(-abs(lc_t), df = df.residual(fit_ols))

  # Joint test: (x1 = 0) (x2 = 0) == overall model F
  f_overall <- as.numeric(summary(fit_ols)$fstatistic["value"])
  p_overall <- pf(f_overall, 2, df.residual(fit_ols), lower.tail = FALSE)

  # Frequency weights: expand df by fw
  df_fw <- df[rep(seq_len(n), fw), ]
  fit_fw <- lm(y ~ x1 + x2, data = df_fw)

  res <- run_do_string(c(
    'use "input.dta", clear',
    'regress y x1 x2 [aw=w]',
    sprintf('assert abs(_b[x1] - %.12f) < 1e-8', b_aw[["x1"]]),
    sprintf('assert abs(_b[x2] - %.12f) < 1e-8', b_aw[["x2"]]),
    sprintf('assert abs(_se[x1] - %.12f) < 1e-8', se_aw[["x1"]]),
    'regress y x1 x2 [fw=fw]',
    sprintf('assert e(N) == %d', nrow(df_fw)),
    sprintf('assert abs(_b[x1] - %.12f) < 1e-8', coef(fit_fw)[["x1"]]),
    'regress y x1 x2 [pw=w]',
    'assert e(vce) == "robust"',
    'regress y x1 x2',
    'lincom 2*x1 - x2',
    sprintf('assert abs(r(estimate) - %.12f) < 1e-8', lc_est),
    sprintf('assert abs(r(se) - %.12f) < 1e-8', lc_se),
    sprintf('assert abs(r(t) - %.12f) < 1e-8', lc_t),
    sprintf('assert abs(r(p) - %.12f) < 1e-5', lc_p),
    'test x1 x2',
    sprintf('assert abs(r(F) - %.12f) < 1e-8', f_overall),
    sprintf('assert abs(r(p) - %.12f) < 1e-5', p_overall),
    'assert r(df) == 2',
    'assert r(df_r) == 47',
    'test (x1 = 1) (x2 = -1)',
    'assert r(df) == 2',
    'assert r(F) > 0'
  ), input_df = df)
  expect_identical(res$status, 0L, info = res$output)
})
