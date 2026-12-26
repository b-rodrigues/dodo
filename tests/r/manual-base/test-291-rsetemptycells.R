# Stata 19 Base Reference Manual — setemptycells
# https://www.stata.com/manuals/rsetemptycells.pdf
#
#   use "auto.dta"
#   regress mpg rep78#foreign, baselevels
#   set emptycells drop
#   set emptycells drop, permanently

test_that("setemptycells: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "regress mpg rep78#foreign, baselevels",
      "set emptycells drop",
      "set emptycells drop, permanently"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("setemptycells: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

