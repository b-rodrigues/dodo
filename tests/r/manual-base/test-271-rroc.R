# Stata 19 Base Reference Manual — roc
# https://www.stata.com/manuals/rroc.pdf
#
# The overview describes the ROC commands; exercise the nonparametric roctab
# analysis from [R] roctab Example 1:
#   use hanley.dta
#   roctab disease rating, table summary

test_that("roc: manual roctab example on hanley data", {
  res <- run_manual_example(
    c(
      'use "hanley.dta", clear',
      "roctab disease rating, table summary"
    ),
    data = "hanley"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "109\\s+0\\.8932\\s+0\\.0307")
  expect_manual_output_match(res, "Area under ROC curve = 0\\.8932")
})
