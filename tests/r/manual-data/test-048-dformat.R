# Stata 19 Data Management Reference Manual — dformat
# https://www.stata.com/manuals/dformat.pdf
#
#   use "census10.dta"
#   describe
#   list in 1/8
#   format state %-14s
#   list in 1/8
#   format region %-8.0g
#   list in 1/8
#   format pop %11.0gc
#   list in 1/8
#   format pop %12.0gc
#   list in 1/8
#   format medage %8.1f
#   list in 1/8

test_that("dformat: manual example output", {
  res <- run_manual_example(
    c(
      "use \"census10.dta\"",
      "describe",
      "list in 1/8",
      "format state %-14s",
      "list in 1/8",
      "format region %-8.0g",
      "list in 1/8",
      "format pop %11.0gc",
      "list in 1/8",
      "format pop %12.0gc",
      "list in 1/8",
      "format medage %8.1f",
      "list in 1/8"
    )
    , data = c("census10")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dformat: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("census10")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 50L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

