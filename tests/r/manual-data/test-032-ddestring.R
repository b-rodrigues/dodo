# Stata 19 Data Management Reference Manual — ddestring
# https://www.stata.com/manuals/ddestring.pdf
#
#   use "destring1.dta"
#   describe
#   list
#   destring, replace
#   describe
#   list

test_that("ddestring: manual example output", {
  res <- run_manual_example(
    c(
      "use \"destring1.dta\"",
      "describe",
      "list",
      "destring, replace",
      "describe",
      "list"
    )
    , data = c("destring1")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("ddestring: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("destring1")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 10L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

