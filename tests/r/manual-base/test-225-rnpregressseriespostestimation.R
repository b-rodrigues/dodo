# Stata 19 Base Reference Manual — npregress series postestimation
# https://www.stata.com/manuals/rnpregressseriespostestimation.pdf
#
# Manual points to examples in [R] npregress series; this follows example 2 and
# example 3:
#   use dui.dta
#   npregress series citations fines i.csize i.college
#   margins, at(fines=(8 9 10 11))

test_that("npregress series postestimation: manual margins example", {
  res <- run_manual_example(
    c(
      'use "dui.dta", clear',
      "npregress series citations fines i.csize i.college",
      "margins, at(fines=(8 9 10 11))"
    ),
    data = "dui"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Cubic B-spline estimation")
  expect_manual_output_match(res, "Predictive margins")
  expect_manual_output_match(res, "1\\s+49\\.58234")
  expect_manual_output_match(res, "2\\s+28\\.35154")
  expect_manual_output_match(res, "3\\s+20\\.40163")
  expect_manual_output_match(res, "4\\s+14\\.78085")
})
