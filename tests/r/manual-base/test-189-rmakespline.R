# Stata 19 Base Reference Manual — makespline
# https://www.stata.com/manuals/rmakespline.pdf
#
#   use "auto.dta"
#   makespline bspline price
#   describe _*
#   makespline bspline price mpg, replace
#   describe _*
#   makespline bspline price mpg, basis(autobasis)
#   describe auto*
#   makespline bspline mpg, basis(mpg1 mpg2 mpg3 mpg4 mpg5)
#   describe mpg1-mpg5

test_that("makespline: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "makespline bspline price",
      "describe _*",
      "makespline bspline price mpg, replace",
      "describe _*",
      "makespline bspline price mpg, basis(autobasis)",
      "describe auto*",
      "makespline bspline mpg, basis(mpg1 mpg2 mpg3 mpg4 mpg5)",
      "describe mpg1-mpg5"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "_bsp_1_1\\s+double")
  expect_manual_output_match(res, "B-spline basis term 1 for price")
  expect_manual_output_match(res, "_bsp_1_5\\s+double")
  expect_manual_output_match(res, "_bsp_2_1\\s+double")
  expect_manual_output_match(res, "B-spline basis term 1 for mpg")
  expect_manual_output_match(res, "autobasis_1_1\\s+double")
  expect_manual_output_match(res, "autobasis_2_5\\s+double")
  expect_manual_output_match(res, "mpg1\\s+double")
  expect_manual_output_match(res, "mpg5\\s+double")
})

