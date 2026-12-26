# Stata 19 Data Management Reference Manual — dsort
# https://www.stata.com/manuals/dsort.pdf
#
#   use "auto.dta"
#   keep make mpg weight
#   sort mpg, stable
#   list make mpg in 1/5
#   list in -5/l
#   describe
#   replace mpg=13 in 1
#   describe
#   replace mpg=12 in 1
#   sort mpg

test_that("dsort: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "keep make mpg weight",
      "sort mpg, stable",
      "list make mpg in 1/5",
      "list in -5/l",
      "describe",
      "replace mpg=13 in 1",
      "describe",
      "replace mpg=12 in 1",
      "sort mpg"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dsort: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

