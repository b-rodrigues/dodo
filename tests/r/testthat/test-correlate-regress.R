test_that("correlate computes Pearson correlation with listwise deletion and stores r()", {
  df <- data.frame(
    x = c(1, 2, 3, 4, 5, NA_real_),
    y = c(2, 4, 5, 4, 5, 10)
  )
  expected_rho <- cor(df$x, df$y, use = "complete.obs")

  res <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui correlate x y",
      "assert r(N) == 5",
      sprintf("assert abs(r(rho) - %.15f) < 1e-12", expected_rho)
    ),
    input_df = df
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
})

test_that("regress matches R lm() for simple and multiple OLS with factor/interaction terms and predict", {
  df <- data.frame(
    y = c(10.2, 12.5, 15.1, 14.0, 18.7, 21.3, 19.5, 25.0, 24.2, NA_real_),
    x = c(1, 2, 3, 2, 4, 5, 4, 6, 6, 5),
    age = c(20, 22, 25, 28, 30, 32, 35, 38, 40, 30),
    grp = c(1, 1, 1, 2, 2, 2, 3, 3, 3, 2),
    flag = c(0, 1, 0, 1, 0, 1, 0, 1, 0, 1)
  )

  # 1. Simple OLS: regress y x
  fit1 <- lm(y ~ x, data = df)
  s1 <- summary(fit1)
  res1 <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui regress y x",
      "assert e(N) == 9",
      "assert e(df_m) == 1",
      "assert e(df_r) == 7",
      sprintf("assert abs(e(r2) - %.15f) < 1e-10", s1$r.squared),
      sprintf("assert abs(e(r2_a) - %.15f) < 1e-10", s1$adj.r.squared),
      sprintf("assert abs(e(rmse) - %.15f) < 1e-10", s1$sigma),
      sprintf("assert abs(e(F) - %.15f) < 1e-10", unname(s1$fstatistic["value"]))
    ),
    input_df = df
  )
  on.exit(unlink(res1$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res1$status, 0L, info = res1$output)

  # 2. Multiple OLS with c.age#c.age, i.grp, c.x##i.flag + predict xb, if e(sample), residuals
  fit2 <- lm(y ~ x * factor(flag) + age + I(age^2) + factor(grp), data = df)
  s2 <- summary(fit2)
  expected_xb <- as.numeric(predict(fit2, newdata = df))
  expected_xb_sample <- ifelse(is.na(df$y), NA_real_, expected_xb)
  expected_resid <- df$y - expected_xb

  res2 <- run_do_string(
    c(
      'qui use "input.dta", clear',
      "qui regress y c.x##i.flag age c.age#c.age i.grp",
      "assert e(N) == 9",
      sprintf("assert abs(e(r2) - %.15f) < 1e-10", s2$r.squared),
      sprintf("assert abs(e(rmse) - %.15f) < 1e-10", s2$sigma),
      "predict double yhat",
      "predict double yhat_s if e(sample)",
      "predict double uhat, residuals",
      'qui save "out.dta", replace'
    ),
    input_df = df
  )
  on.exit(unlink(res2$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res2$status, 0L, info = res2$output)

  actual <- haven::read_dta(file.path(res2$workdir, "out.dta"))
  expect_equal(as.numeric(actual$yhat), expected_xb, tolerance = 1e-10)
  expect_equal(as.numeric(actual$yhat_s), expected_xb_sample, tolerance = 1e-10)
  expect_equal(as.numeric(actual$uhat), expected_resid, tolerance = 1e-10)
})
