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
      "use \"auto.dta\"",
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
  # no numeric manual output pattern extracted
})

test_that("makespline: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

