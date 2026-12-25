# Stata 19 Base Reference Manual — eivreg postestimation
# https://www.stata.com/manuals/reivregpostestimation.pdf
#
# Example 1 predicts the price of a new foreign car weighing 2,300 pounds after
# fitting eivreg price weight foreign, reliab(weight .85):
#   eivreg price weight foreign, reliab(weight .85)
#   set obs 75
#   replace foreign = 1 in 75
#   replace weight = 2300 in 75
#   predict newprice in 75
#   list weight foreign newprice in 75

test_that("eivreg postestimation: manual example 1 predict for a new observation", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "eivreg price weight foreign, reliab(weight .85)",
      "set obs 75",
      "replace foreign = 1 in 75",
      "replace weight = 2300 in 75",
      "predict newprice in 75",
      "list weight foreign newprice in 75",
      'display "EIV_PRED=" newprice[75]'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "option xb assumed; fitted values")
  expect_manual_output_match(res, "predictions assume covariates measured without error")
  expect_manual_output_match(res, "75\\.\\s+2,300\\s+Foreign\\s+6315\\.957")
  expect_equal(manual_num(res, "EIV_PRED"), 6315.957, tolerance = 5e-4)
})

test_that("eivreg postestimation: R oracle reproduces the out-of-sample prediction", {
  a <- manual_auto_df()
  y <- as.numeric(a$price)
  X <- cbind(1, as.numeric(a$weight), as.numeric(a$foreign))
  S <- diag(c(0, 0.15 * sum((X[, 2] - mean(X[, 2]))^2), 0))
  b <- solve(crossprod(X) - S, crossprod(X, y))
  pred <- b[1] + b[2] * 2300 + b[3] * 1
  expect_equal(pred, 6315.957, tolerance = 5e-3)
})
