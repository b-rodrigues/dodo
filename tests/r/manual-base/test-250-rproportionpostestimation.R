# Stata 19 Base Reference Manual — proportionpostestimation
# https://www.stata.com/manuals/rproportionpostestimation.pdf
#
#   use "auto.dta"
#   proportion rep78, over(foreign)
#   test 4.rep78@0.foreign=4.rep78@1.foreign

test_that("proportionpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "proportion rep78, over(foreign)",
      "test 4.rep78@0.foreign=4.rep78@1.foreign"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # no numeric manual output pattern extracted
})

test_that("proportionpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

