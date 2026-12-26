# Stata 19 Data Management Reference Manual — djoinby
# https://www.stata.com/manuals/djoinby.pdf
#
#   use "child.dta"
#   describe
#   list
#   use "parent.dta"
#   describe
#   list, sep(0)
#   joinby family_id using https://www.stata-press.com/data/r19/child
#   describe
#   list, sepby(family_id) abbrev(12)

test_that("djoinby: manual example output", {
  res <- run_manual_example(
    c(
      "use \"child.dta\"",
      "describe",
      "list",
      "use \"parent.dta\"",
      "describe",
      "list, sep(0)",
      "joinby family_id using https://www.stata-press.com/data/r19/child",
      "describe",
      "list, sepby(family_id) abbrev(12)"
    )
    , data = c("child", "parent")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("djoinby: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("child")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 5L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

