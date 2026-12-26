# Stata 19 Base Reference Manual — mkspline
# https://www.stata.com/manuals/rmkspline.pdf
#
# Stata 18/19 return 404 for rmkspline.pdf, so the documented linear-spline
# syntax is validated against the exact piecewise-linear definition on auto.dta
# computed with an R oracle (manual_auto_df()):
#   mkspline mpg1 15 mpg2 25 mpg3 = mpg

test_that("rmkspline: creates exact linear spline variables at knots 15 and 25", {
  auto <- manual_auto_df()
  mpg <- as.numeric(auto$mpg)
  exp_mpg1 <- pmin(mpg, 15)
  exp_mpg2 <- pmax(0, pmin(mpg - 15, 10))
  exp_mpg3 <- pmax(0, mpg - 25)

  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "mkspline mpg1 15 mpg2 25 mpg3 = mpg",
      "count if !missing(mpg1, mpg2, mpg3)",
      'display "SPLINE_N=" r(N)',
      "generate double sdiff = abs(mpg1 + mpg2 + mpg3 - mpg)",
      "summarize sdiff, meanonly",
      'display "MAX_SUM_DIFF=" r(max)',
      "summarize mpg1",
      'display "MPG1_MEAN=" r(mean)',
      'display "MPG1_SD=" r(sd)',
      'display "MPG1_MIN=" r(min)',
      'display "MPG1_MAX=" r(max)',
      "summarize mpg2",
      'display "MPG2_MEAN=" r(mean)',
      'display "MPG2_SD=" r(sd)',
      'display "MPG2_MIN=" r(min)',
      'display "MPG2_MAX=" r(max)',
      "summarize mpg3",
      'display "MPG3_MEAN=" r(mean)',
      'display "MPG3_SD=" r(sd)',
      'display "MPG3_MIN=" r(min)',
      'display "MPG3_MAX=" r(max)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "SPLINE_N"), 74)
  expect_lt(manual_num(res, "MAX_SUM_DIFF"), 1e-5)

  expect_equal(manual_num(res, "MPG1_MEAN"), mean(exp_mpg1), tolerance = 1e-5)
  expect_equal(manual_num(res, "MPG1_SD"), stats::sd(exp_mpg1), tolerance = 1e-5)
  expect_equal(manual_num(res, "MPG1_MIN"), min(exp_mpg1), tolerance = 1e-5)
  expect_equal(manual_num(res, "MPG1_MAX"), max(exp_mpg1), tolerance = 1e-5)

  expect_equal(manual_num(res, "MPG2_MEAN"), mean(exp_mpg2), tolerance = 1e-5)
  expect_equal(manual_num(res, "MPG2_SD"), stats::sd(exp_mpg2), tolerance = 1e-5)
  expect_equal(manual_num(res, "MPG2_MIN"), min(exp_mpg2), tolerance = 1e-5)
  expect_equal(manual_num(res, "MPG2_MAX"), max(exp_mpg2), tolerance = 1e-5)

  expect_equal(manual_num(res, "MPG3_MEAN"), mean(exp_mpg3), tolerance = 1e-5)
  expect_equal(manual_num(res, "MPG3_SD"), stats::sd(exp_mpg3), tolerance = 1e-5)
  expect_equal(manual_num(res, "MPG3_MIN"), min(exp_mpg3), tolerance = 1e-5)
  expect_equal(manual_num(res, "MPG3_MAX"), max(exp_mpg3), tolerance = 1e-5)
})
