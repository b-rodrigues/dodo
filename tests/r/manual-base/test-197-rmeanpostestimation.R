# Stata 19 Base Reference Manual — mean postestimation
# https://www.stata.com/manuals/rmeanpostestimation.pdf
#
# Postestimation command carried forward from [R] mean's worked fuel example:
#   use fuel.dta
#   mean mpg1 mpg2
#   estat sd

test_that("meanpostestimation: estat sd after mean on fuel data", {
  res <- run_manual_example(
    c(
      'use "fuel.dta", clear',
      "mean mpg1 mpg2",
      "estat sd"
    ),
    data = "fuel"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mean estimation\\s+Number of obs\\s*=\\s*12")
  expect_manual_output_match(res, "mpg1\\s+21\\s+\\.7881701")
  expect_manual_output_match(res, "mpg2\\s+22\\.75\\s+\\.9384465")
  expect_manual_output_match(res, "mpg1\\s+21\\s+2\\.730301")
  expect_manual_output_match(res, "mpg2\\s+22\\.75\\s+3\\.250874")
})
