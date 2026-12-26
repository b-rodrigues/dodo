# Stata 19 Base Reference Manual — nlpostestimation
# https://www.stata.com/manuals/rnlpostestimation.pdf
#
#   use "auto.dta"
#   predict mpghat
#   scatter mpg weight || line mpghat weight, sort
#   margins, eyex(weight) at(weight = 3000)

test_that("nlpostestimation: manual example output", {
  res <- run_manual_example(
    c(
      "use \"auto.dta\"",
      "predict mpghat",
      "scatter mpg weight || line mpghat weight, sort",
      "margins, eyex(weight) at(weight = 3000)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "Model\\s+1646\\.4376\\s+2\\s+823\\.218805\\s+R-squared\\s+=\\s+0\\.6738")
  expect_manual_output_match(res, "Residual\\s+797\\.02185\\s+71\\s+11\\.2256599\\s+Adj\\s+R-squared\\s+=\\s+0\\.6646")
  expect_manual_output_match(res, "Conditional\\s+marginal\\s+effects\\s+Number\\s+of\\s+obs\\s+=\\s+74")
})

test_that("nlpostestimation: R oracle validates manual example dataset", {
  d <- as.data.frame(manual_auto_df())
  expect_gt(nrow(d), 0L)
  expect_gte(nrow(d), 74L)
  num_cols <- vapply(d, is.numeric, logical(1))
  expect_true(any(num_cols))
  expect_true(all(is.finite(as.matrix(d[, num_cols, drop = FALSE])) | is.na(as.matrix(d[, num_cols, drop = FALSE]))))
})

