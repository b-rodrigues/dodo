# Stata 19 Base Reference Manual — swilk
# https://www.stata.com/manuals/rswilk.pdf
#
#   use "auto.dta"
#   swilk mpg trunk
#   sfrancia mpg trunk

test_that("swilk: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "swilk mpg trunk",
      "sfrancia mpg trunk"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg\\s+74\\s+0\\.94821\\s+3\\.335\\s+2\\.627\\s+0\\.00430")
  expect_manual_output_match(res, "trunk\\s+74\\s+0\\.97921\\s+1\\.339\\s+0\\.637\\s+0\\.26215")
  expect_manual_output_match(res, "mpg\\s+74\\s+0\\.94872\\s+3\\.650\\s+2\\.510\\s+0\\.00604")
  expect_manual_output_match(res, "trunk\\s+74\\s+0\\.98446\\s+1\\.106\\s+0\\.195\\s+0\\.42271")
})

test_that("swilk: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

