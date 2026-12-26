# Stata 19 Data Management Reference Manual — dseparate
# https://www.stata.com/manuals/dseparate.pdf
#
#   use "auto.dta"
#   separate mpg, by(foreign)
#   list mpg* foreign
#   qqplot mpg0 mpg1

test_that("dseparate: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "separate mpg, by(foreign)",
      "list mpg* foreign",
      "qqplot mpg0 mpg1"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dseparate: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

