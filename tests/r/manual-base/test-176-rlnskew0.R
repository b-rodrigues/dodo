# Stata 19 Base Reference Manual — lnskew0
# https://www.stata.com/manuals/rlnskew0.pdf
#
# Example 1:
#   use "auto.dta"
#   lnskew0 lnmpg = mpg
#   describe lnmpg
#   use "auto.dta", clear
#   lnskew0 lnmpg = mpg, level(95)

test_that("lnskew0: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "lnskew0 lnmpg = mpg",
      "describe lnmpg",
      'use "auto.dta", clear',
      "lnskew0 lnmpg = mpg, level(95)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "ln\\(mpg-k\\)\\s+5\\.383659\\s+\\(not calculated\\)\\s+-7\\.05e-06")
  expect_manual_output_match(res, "lnmpg\\s+float\\s+%9\\.0g\\s+ln\\(mpg-5\\.383659\\)")
  expect_manual_output_match(res, "ln\\(mpg-k\\)\\s+5\\.383659\\s+-17\\.12339\\s+9\\.892416\\s+-7\\.05e-06")
})
