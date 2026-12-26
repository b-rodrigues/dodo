# Stata 19 Data Management Reference Manual — dimportsasxport8
# https://www.stata.com/manuals/dimportsasxport8.pdf
#
#   use "auto.dta"
#   export sasxport8 auto
#   export sasxport8 make mpg weight using auto_sub
#   import sasxport8 auto_sub, clear
#   describe

test_that("dimportsasxport8: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "export sasxport8 auto",
      "export sasxport8 make mpg weight using auto_sub",
      "import sasxport8 auto_sub, clear",
      "describe"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dimportsasxport8: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

