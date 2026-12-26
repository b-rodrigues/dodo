# Stata 19 Base Reference Manual — ratio
# https://www.stata.com/manuals/rratio.pdf
#
# Example 1:
#   use "fuel.dta"
#   ratio myratio: mpg1/mpg2
#   test myratio = 1
#
# Example 2:
#   use "census2.dta"
#   ratio (deathrate: death/pop) (marrate: marriage/pop)
#   test deathrate = marrate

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
  expect_manual_output_match(res, "myratio:\\s+mpg1/mpg2")
  expect_manual_output_match(res, "myratio\\s+\\.9230769\\s+\\.032493\\s+\\.8515603\\s+\\.9945936")
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+myratio\\s*=\\s*1")
  expect_manual_output_match(res, "F\\(\\s*1,\\s*11\\)\\s*=\\s*5\\.60")
  expect_manual_output_match(res, "Prob\\s+>\\s+F\\s*=\\s*0\\.0373")
})

test_that("ratio: Example 2 (census2 multiple ratios and Wald test)", {
  res <- run_manual_example(
    c(
      "use \"census2.dta\"",
      "ratio (deathrate: death/pop) (marrate: marriage/pop)",
      "test deathrate = marrate"
    ),
    data = c("census2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Ratio\\s+estimation\\s+Number\\s+of\\s+obs\\s+=\\s+50")
  expect_manual_output_match(res, "deathrate:\\s+death/pop")
  expect_manual_output_match(res, "marrate:\\s+marriage/pop")
  expect_manual_output_match(res, "deathrate\\s+\\.0087368\\s+\\.0002052\\s+\\.0083244\\s+\\.0091492")
  expect_manual_output_match(res, "marrate\\s+\\.0105577\\s+\\.0006184\\s+\\.009315\\s+\\.0118005")
  expect_manual_output_match(res, "\\(\\s*1\\)\\s+deathrate\\s+-\\s+marrate\\s*=\\s*0")
  expect_manual_output_match(res, "F\\(\\s*1,\\s*49\\)\\s*=\\s*6\\.93")
  expect_manual_output_match(res, "Prob\\s+>\\s+F\\s*=\\s*0\\.0113")
})

