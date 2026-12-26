# Stata 19 Data Management Reference Manual — drename
# https://www.stata.com/manuals/drename.pdf
#
#   use "renamexmpl.dta"
#   describe
#   rename exp experience
#   rename inc income
#   describe

test_that("drename: manual example output", {
  res <- run_manual_example(
    c(
      "use \"renamexmpl.dta\"",
      "describe",
      "rename exp experience",
      "rename inc income",
      "describe"
    )
    , data = c("renamexmpl")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("drename: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("renamexmpl")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 277L)
  num_cols <- vapply(d, is.numeric, logical(1))
  if (any(num_cols)) {
    expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
  }
})

