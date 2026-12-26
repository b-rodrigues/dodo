# Stata 19 Base Reference Manual — mkspline
# https://www.stata.com/manuals/rmkspline.pdf
#
# The manual PDF entry was not available in the local PDF cache, but the
# documented linear-spline syntax is exercised on the in-repo auto dataset:
#   mkspline mpg1 15 mpg2 25 mpg3 = mpg

test_that("rmkspline: creates linear spline variables at manual syntax knots", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "mkspline mpg1 15 mpg2 25 mpg3 = mpg",
      "count if !missing(mpg1, mpg2, mpg3)",
      'display "SPLINE_N=" r(N)',
      "summarize mpg1 mpg2 mpg3"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "SPLINE_N"), 74)
  expect_manual_output_match(res, "Variable\\s+Obs\\s+Mean")
  expect_manual_output_match(res, "mpg1\\s+74")
  expect_manual_output_match(res, "mpg2\\s+74")
  expect_manual_output_match(res, "mpg3\\s+74")
})
