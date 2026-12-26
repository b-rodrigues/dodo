# Stata 19 Data Management Reference Manual — dimportsasxport5
# https://www.stata.com/manuals/dimportsasxport5.pdf
#
#   use "auto.dta"
#   export sasxport5 make mpg weight using auto_sub
#   export sasxport5 auto, rename
#   export sasxport5 auto, rename replace vallabfile(both)
#   export sasxport5 auto, rename replace vallabfile(sas)
#   export sasxport5 typed, rename replace vallabfile(none)

test_that("dimportsasxport5: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "export sasxport5 make mpg weight using auto_sub",
      "export sasxport5 auto, rename",
      "export sasxport5 auto, rename replace vallabfile(both)",
      "export sasxport5 auto, rename replace vallabfile(sas)",
      "export sasxport5 typed, rename replace vallabfile(none)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dimportsasxport5: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

