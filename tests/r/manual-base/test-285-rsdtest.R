# Stata 19 Base Reference Manual — sdtest
# https://www.stata.com/manuals/rsdtest.pdf
#
#   use "auto.dta"
#   sdtest mpg == 5

test_that("sdtest: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "sdtest mpg == 5"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "mpg\\s+74\\s+21\\.2973\\s+\\.6725511\\s+5\\.785503\\s+19\\.9569\\s+22\\.63769")
})

test_that("sdtest: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

