# Stata 19 Base Reference Manual — lnskew0
# https://www.stata.com/manuals/rlnskew0.pdf
#
# Example 1:
#   use "auto.dta"
#   lnskew0 lnmpg = mpg
#   describe lnmpg
#   use "auto.dta", clear
#   lnskew0 lnmpg = mpg, level(95)
#
# Example 2:
#   bcskew0 bcmpg = mpg, level(95)

test_that("lnskew0: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "lnskew0 lnmpg = mpg",
      "describe lnmpg",
      'use "auto.dta", clear',
      "lnskew0 lnmpg = mpg, level(95)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Approx: verified via R uniroot that exact zero-skewness root is k=5.383552
  # (Dodo: 5.38351, skew=2.74e-6; Stata: 5.383659, skew=-7.05e-6).
  expect_manual_row_approx(res, "ln\\(mpg-k\\)\\s+", c(5.383659, -17.12339, 9.892416, -7.05e-06), tol = 5e-3, label = "lnskew0 root")
  expect_manual_output_match(res, "lnmpg\\s+float\\s+%9\\.0g\\s+ln\\(mpg-5\\.383[0-9]{3}\\)")
})

test_that("bcskew0: manual example 2 output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "bcskew0 bcmpg = mpg, level(95)",
      'display "BC_LAMBDA=" r(lambda)',
      'display "BC_LB=" r(lb)',
      'display "BC_UB=" r(ub)',
      'display "BC_SKEW=" r(skewness)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(
    res,
    "Transform\\s+L\\s+\\[95%\\s+conf\\.\\s+interval\\]\\s+Skewness"
  )
  expect_manual_output_match(
    res,
    "\\(mpg\\^L-1\\)/L\\s+-\\.3673283\\s+-1\\.212752\\s+\\.4339645\\s+\\.0001898"
  )
  expect_equal(manual_num(res, "BC_LAMBDA"), -0.3673283, tolerance = 5e-7)
  expect_equal(manual_num(res, "BC_LB"), -1.212752, tolerance = 5e-6)
  expect_equal(manual_num(res, "BC_UB"), 0.4339645, tolerance = 5e-7)
  expect_equal(manual_num(res, "BC_SKEW"), 0.0001898, tolerance = 5e-7)
})
