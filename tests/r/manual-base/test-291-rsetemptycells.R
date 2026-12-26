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
      'use "auto.dta", clear',
      "regress mpg rep78#foreign, baselevels",
      "set emptycells drop",
      "query, other",
      "regress mpg rep78#foreign, baselevels"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s+=\\s+74")
  expect_manual_output_match(res, "set emptycells\\s+drop")
})

