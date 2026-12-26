# Stata 19 Base Reference Manual — mean
# https://www.stata.com/manuals/rmean.pdf
#
#   use "fuel.dta"
#   mean mpg1 mpg2
#   test mpg1 = mpg2

test_that("mean: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fuel.dta\"",
      "mean mpg1 mpg2",
      "test mpg1 = mpg2"
    )
    , data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mean\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+12")
  expect_manual_output_match(res, "mpg1\\s+21\\s+\\.7881701\\s+19\\.26525\\s+22\\.73475")
  expect_manual_output_match(res, "mpg2\\s+22\\.75\\s+\\.9384465\\s+20\\.68449\\s+24\\.81551")
})

test_that("mean: R oracle validates manual example dataset", {
  d <- as.data.frame(haven::read_dta(manual_data_path("fuel")))
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 12L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

