# Stata 19 Base Reference Manual — rreg
# https://www.stata.com/manuals/rrreg.pdf
#
#   use "auto.dta", clear
#   regress mpg weight foreign
#   rreg mpg weight foreign

test_that("rreg: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "regress mpg weight foreign",
      "rreg mpg weight foreign"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Model\\s+1619\\.2877\\s+2\\s+809\\.643849\\s+Prob\\s+>\\s+F\\s+=\\s+0\\.0000")
  expect_manual_output_match(res, "Residual\\s+824\\.171761\\s+71\\s+11\\.608053\\s+R-squared\\s+=\\s+0\\.6627")
  expect_manual_output_match(res, "Robust\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "F\\(\\s*2,\\s*71\\)\\s*=\\s*168\\.32")
  expect_manual_output_match(res, "weight\\s+-\\.0063976\\s+\\.0003718\\s+-17\\.21\\s+0\\.000\\s+-\\.007139\\s+-\\.0056562")
  expect_manual_output_match(res, "foreign\\s+-3\\.182639\\s+\\.627964\\s+-5\\.07\\s+0\\.000\\s+-4\\.434763\\s+-1\\.930514")
  expect_manual_output_match(res, "_cons\\s+40\\.64022\\s+1\\.263841\\s+32\\.16\\s+0\\.000\\s+38\\.1202\\s+43\\.16025")
})
