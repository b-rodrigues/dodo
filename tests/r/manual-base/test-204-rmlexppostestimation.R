# Stata 19 Base Reference Manual — mlexp postestimation
# https://www.stata.com/manuals/rmlexppostestimation.pdf
#
# No worked example is printed in the manual PDF, so we validate mlexp normal
# MLE estimates and predict xb against an R lm() oracle on auto.dta:
#   use "auto.dta", clear
#   mlexp (ln(normalden(mpg, {xb: weight foreign _cons}, {sigma})))
#   predict mu, xb

test_that("mlexppostestimation: normal MLE estimates and predict xb match R oracle", {
  auto <- manual_auto_df()
  fit <- stats::lm(mpg ~ weight + foreign, data = auto)
  b <- stats::coef(fit)
  n <- nrow(auto)
  sigma_mle <- sqrt(sum(stats::residuals(fit)^2) / n)
  ll_oracle <- sum(stats::dnorm(auto$mpg, mean = stats::fitted(fit), sd = sigma_mle, log = TRUE))
  mu_oracle <- stats::fitted(fit)

  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "mlexp (ln(normalden(mpg, {xb: weight foreign _cons}, {sigma})))",
      'display "MLEXP_LL=" e(ll)',
      'display "B_WEIGHT=" _b[xb:weight]',
      'display "B_FOREIGN=" _b[xb:foreign]',
      'display "B_CONS=" _b[xb:_cons]',
      'display "B_SIGMA=" abs(_b[/sigma])',
      "predict mu, xb",
      "summarize mu",
      'display "MU_N=" r(N)',
      'display "MU_MEAN=" r(mean)',
      'display "MU_SD=" r(sd)',
      'display "MU_MIN=" r(min)',
      'display "MU_MAX=" r(max)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Maximum likelihood estimation")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*74")

  expect_equal(manual_num(res, "MLEXP_LL"), ll_oracle, tolerance = 1e-4)
  expect_equal(manual_num(res, "B_WEIGHT"), unname(b[["weight"]]), tolerance = 1e-5)
  expect_equal(manual_num(res, "B_FOREIGN"), unname(b[["foreign"]]), tolerance = 1e-4)
  expect_equal(manual_num(res, "B_CONS"), unname(b[["(Intercept)"]]), tolerance = 1e-4)
  expect_equal(manual_num(res, "B_SIGMA"), sigma_mle, tolerance = 1e-4)

  expect_equal(manual_num(res, "MU_N"), n)
  expect_equal(manual_num(res, "MU_MEAN"), mean(mu_oracle), tolerance = 1e-4)
  expect_equal(manual_num(res, "MU_SD"), stats::sd(mu_oracle), tolerance = 1e-4)
  expect_equal(manual_num(res, "MU_MIN"), min(mu_oracle), tolerance = 1e-4)
  expect_equal(manual_num(res, "MU_MAX"), max(mu_oracle), tolerance = 1e-4)
})
