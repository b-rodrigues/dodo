# Stata 19 Data Management Reference Manual — dstack
# https://www.stata.com/manuals/dstack.pdf
#
#   use "stackxmpl.dta"
#   list
#   stack a b         c d, into(e f) clear
#   list

test_that("dstack: manual example output", {
  res <- run_manual_example(
    c(
      "use \"stackxmpl.dta\"",
      "list",
      "stack a b         c d, into(e f) clear",
      "list"
    )
    , data = c("stackxmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("dstack: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("stackxmpl")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

