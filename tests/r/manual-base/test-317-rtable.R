# Stata 19 Base Reference Manual — table
# https://www.stata.com/manuals/rtable.pdf
#
#   use "auto.dta"
#   table () rep78, statistic(min mpg) statistic(max mpg)
#   table (result) (rep78), statistic(min mpg) statistic(max mpg)
#   table rep78, statistic(mean mpg price)
#   table (rep78) (var), statistic(mean mpg price)
#   table (colname) (result[_r_b mean]), command(regress mpg turn trunk) statistic(mean turn trunk)
#   table (colname statcmd) (result[_r_b mean]),

test_that("table: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "table () rep78, statistic(min mpg) statistic(max mpg)",
      "table (result) (rep78), statistic(min mpg) statistic(max mpg)",
      "table rep78, statistic(mean mpg price)",
      "table (rep78) (var), statistic(mean mpg price)",
      "table (colname) (result[_r_b mean]), command(regress mpg turn trunk) statistic(mean turn trunk)",
      "table (colname statcmd) (result[_r_b mean]),"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("table: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

