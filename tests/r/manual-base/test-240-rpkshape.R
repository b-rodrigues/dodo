# Stata 19 Base Reference Manual — pkshape
# https://www.stata.com/manuals/rpkshape.pdf
#
#   use "chowliu.dta"
#   list, sep(4)
#   pkshape id seq period1 period2, order(RT TR)
#   sort seq id period
#   list, sep(8)

test_that("pkshape: manual example output", {
  res <- run_manual_example(
    c(
      "use \"chowliu.dta\"",
      "list, sep(4)",
      "pkshape id seq period1 period2, order(RT TR)",
      "sort seq id period",
      "list, sep(8)"
    )
    , data = c("chowliu")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("pkshape: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("chowliu")))
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

