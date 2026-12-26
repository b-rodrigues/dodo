# Stata 19 Base Reference Manual — ratio postestimation
# https://www.stata.com/manuals/rratiopostestimation.pdf
#
# Manual refers to [R] ratio Example 1 for postestimation examples:
#   use fuel.dta
#   ratio myratio: mpg1/mpg2
#   test myratio = 1

test_that("ratio postestimation: manual test example", {
  res <- run_manual_example(
    c(
      'use "fuel.dta", clear',
      "ratio myratio: mpg1/mpg2",
      "test myratio = 1"
    ),
    data = "fuel"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Ratio estimation\\s+Number of obs\\s*=\\s*12")
  expect_manual_output_match(res, "myratio\\s+\\.9230769\\s+\\.032493")
  expect_manual_output_match(res, "\\( 1\\)\\s+myratio = 1")
  expect_manual_output_match(res, "F\\(\\s*1,\\s*11\\)\\s*=\\s*5\\.60")
  expect_manual_output_match(res, "Prob > F\\s*=\\s*0\\.0373")
})
