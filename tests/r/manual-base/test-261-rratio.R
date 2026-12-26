# Stata 19 Base Reference Manual — ratio
# https://www.stata.com/manuals/rratio.pdf
#
#   use "fuel.dta"
#   ratio myratio: mpg1/mpg2
#   test myratio = 1

test_that("ratio: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fuel.dta\"",
      "ratio myratio: mpg1/mpg2",
      "test myratio = 1"
    )
    , data = c("fuel")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Ratio\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+12")
  expect_manual_output_match(res, "myratio\\s+\\.9230769\\s+\\.032493\\s+\\.8515603\\s+\\.9945936")
})

