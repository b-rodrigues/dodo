# Stata 19 Data Management Reference Manual — dassert
# https://www.stata.com/manuals/dassert.pdf
#
#   use "nlswork.dta"
#   do check
#   do check, nostop
#   assert !missing(union)

test_that("dassert: manual example output", {
  res <- run_manual_example(
    c(
      "use \"nlswork.dta\"",
      "do check",
      "do check, nostop",
      "assert !missing(union)"
    )
    , data = c("nlswork")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dassert: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("nlswork")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

