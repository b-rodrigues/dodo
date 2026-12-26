# Stata 19 Data Management Reference Manual — dmerge
# https://www.stata.com/manuals/dmerge.pdf
#
#   use "autosize.dta"
#   list
#   use "autoexpense.dta"
#   list
#   use "autosize.dta"
#   merge 1:1 make using https://www.stata-press.com/data/r19/autoexpense
#   list

test_that("dmerge: manual example output", {
  res <- run_manual_example(
    c(
      "use \"autosize.dta\"",
      "list",
      "use \"autoexpense.dta\"",
      "list",
      "use \"autosize.dta\"",
      "merge 1:1 make using https://www.stata-press.com/data/r19/autoexpense",
      "list"
    )
    , data = c("autosize", "autoexpense")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dmerge: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("autosize")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

