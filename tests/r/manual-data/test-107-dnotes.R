# Stata 19 Data Management Reference Manual — dnotes
# https://www.stata.com/manuals/dnotes.pdf
#
#   use "auto.dta"
#   notes
#   note mpg: is the 44 a mistake?     Ask Bob.
#   note mpg: what about the two missing values?
#   notes
#   notes search "29 Jan"
#   notes replace _dta in 2: TS check reason for missing values in rep78
#   notes

test_that("dnotes: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "notes",
      "note mpg: is the 44 a mistake?     Ask Bob.",
      "note mpg: what about the two missing values?",
      "notes",
      "notes search \"29 Jan\"",
      "notes replace _dta in 2: TS check reason for missing values in rep78",
      "notes"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dnotes: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

