# Stata 19 Base Reference Manual — areg postestimation
# https://www.stata.com/manuals/raregpostestimation.pdf
#
# Example 1 refits Example 1 of [R] areg with robust standard errors, obtains
# linear predictions and their standard errors with `predict`, repeats the
# exercise with xtreg, fe, and summarizes:
#   sysuse auto (manual: auto2)
#   areg mpg weight gear_ratio, absorb(rep78) vce(robust)
#   predict xb_ar
#   predict stdp_ar, stdp
#   xtset rep78
#   xtreg mpg weight gear_ratio, fe vce(robust)
#   predict xb_xt
#   predict stdp_xt, stdp
#   summarize xb_ar xb_xt stdp*
#
# Manual summarize output:
#   xb_ar    74  21.36805  4.286788   11.58643  28.07367
#   xb_xt    74  21.36805  4.286788   11.58643  28.07367
#   stdp_ar  74  .7105649  .1933936   .4270821  1.245179
#   stdp_xt  74  .8155919  .4826332   .0826999  1.709786

test_that("areg postestimation: manual example 1 predictions and standard errors", {
  res <- run_do_string(
    c(
      "sysuse auto, clear",
      "areg mpg weight gear_ratio, absorb(rep78) vce(robust)",
      "predict xb_ar",
      "predict stdp_ar, stdp",
      "xtset rep78",
      "xtreg mpg weight gear_ratio, fe vce(robust)",
      "predict xb_xt",
      "predict stdp_xt, stdp",
      "summarize xb_ar xb_xt stdp*"
    ),
    input_df = manual_auto_df(),
    input_name = "auto.dta",
    quiet = FALSE
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(
    res,
    "xb_ar\\s+74\\s+21\\.36805\\s+4\\.286788\\s+11\\.58643\\s+28\\.07367"
  )
  expect_manual_output_match(
    res,
    "xb_xt\\s+74\\s+21\\.36805\\s+4\\.286788\\s+11\\.58643\\s+28\\.07367"
  )
  expect_manual_output_match(
    res,
    "stdp_ar\\s+74\\s+\\.7105649\\s+\\.1933936\\s+\\.4270821\\s+1\\.245179"
  )
  expect_manual_output_match(
    res,
    "stdp_xt\\s+74\\s+\\.8155919\\s+\\.4826332\\s+\\.0826999\\s+1\\.709786"
  )
})

test_that("areg postestimation: R oracle reproduces areg predictions and robust stdp", {
  d <- manual_auto_df()
  dm <- d[stats::complete.cases(d[, c("mpg", "weight", "gear_ratio", "rep78")]), ]
  fit <- lm(mpg ~ weight + gear_ratio + factor(rep78), data = dm)
  X <- model.matrix(fit)
  e <- resid(fit)
  n <- nrow(X)
  k <- ncol(X)
  bread <- solve(crossprod(X))

  # Stata's vce(robust) uses the HC1 small-sample scaling (n / (n - k)).
  V <- (n / (n - k)) * bread %*% crossprod(X * e) %*% bread
  b <- coef(fit)
  p <- prop.table(table(dm$rep78))

  # areg's reported coefficients map full-model coefficients to the
  # normalized intercept plus weight and gear_ratio.
  L <- matrix(0, nrow = 3, ncol = k,
              dimnames = list(c("_cons", "weight", "gear_ratio"), names(b)))
  L[1, 1] <- 1
  L[1, 4:7] <- as.numeric(p[2:5])
  L[2, "weight"] <- 1
  L[3, "gear_ratio"] <- 1
  ba <- as.numeric(L %*% b)
  Va <- L %*% V %*% t(L)

  Xb <- cbind(rep(1, nrow(d)), d$weight, d$gear_ratio)
  xb <- as.numeric(Xb %*% ba)
  stdp <- sqrt(rowSums((Xb %*% Va) * Xb))

  expect_equal(length(xb), 74)
  expect_equal(mean(xb), 21.36805, tolerance = 1e-5)
  expect_equal(sd(xb), 4.286788, tolerance = 1e-5)
  expect_equal(min(xb), 11.58643, tolerance = 1e-5)
  expect_equal(max(xb), 28.07367, tolerance = 1e-5)

  expect_equal(mean(stdp), 0.7105649, tolerance = 1e-6)
  expect_equal(sd(stdp), 0.1933936, tolerance = 1e-6)
  expect_equal(min(stdp), 0.4270821, tolerance = 1e-6)
  expect_equal(max(stdp), 1.245179, tolerance = 1e-6)

  # Example 1's xb_xt matches xb_ar because the point predictions are the same.
  expect_equal(mean(xb), 21.36805, tolerance = 1e-5)
})
