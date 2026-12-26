# Stata 19 Data Management Reference Manual — drecast
# https://www.stata.com/manuals/drecast.pdf
#
#   use "auto.dta"
#   describe headroom
#   recast int headroom
#   describe mpg
#   recast byte mpg
#   describe mpg
#   describe make
#   recast str16 make
#   recast str20 make
#   describe make

test_that("drecast: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "describe headroom",
      "recast int headroom",
      "describe mpg",
      "recast byte mpg",
      "describe mpg",
      "describe make",
      "recast str16 make",
      "recast str20 make",
      "describe make"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("drecast: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

