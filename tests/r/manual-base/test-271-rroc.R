# Stata 19 Base Reference Manual — roc
# https://www.stata.com/manuals/rroc.pdf
#
# The overview entry describes the ROC commands; exercise the nonparametric
# roctab analysis from [R] roctab Example 1:
#   use "hanley.dta", clear
#   roctab disease rating, table summary

test_that("roc: manual roctab example on hanley data", {
  res <- run_manual_example(
    c(
      'use "hanley.dta", clear',
      "roctab disease rating, table summary"
    ),
    data = c("hanley")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "0\\s+33\\s+6\\s+6\\s+11\\s+2\\s+58")
  expect_manual_output_match(res, "1\\s+3\\s+2\\s+2\\s+11\\s+33\\s+51")
  expect_manual_output_match(res, "Total\\s+36\\s+8\\s+8\\s+22\\s+35\\s+109")
  expect_manual_output_match(res, "109\\s+0\\.8932\\s+0\\.0307\\s+0\\.83295\\s+0\\.95339")
})
