# Stata 19 Data Management Reference Manual — dorder
# https://www.stata.com/manuals/dorder.pdf
#
#   use "auto4.dta"
#   describe
#   order make mpg
#   describe
#   order length, last
#   describe
#   order _all, alphabetic
#   describe

test_that("dorder: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto4.dta\"",
      "describe",
      "order make mpg",
      "describe",
      "order length, last",
      "describe",
      "order _all, alphabetic",
      "describe"
    )
    , data = c("auto4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dorder: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("auto4")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

