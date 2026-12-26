# Stata 19 Data Management Reference Manual — dframeput
# https://www.stata.com/manuals/dframeput.pdf
#
#   use "census.dta"
#   describe
#   frame pop5: describe

test_that("dframeput: manual example output", {
  res <- run_manual_example(
    c(
      "use \"census.dta\"",
      "describe",
      "frame pop5: describe"
    )
    , data = c("census")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dframeput: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("census")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 50L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

