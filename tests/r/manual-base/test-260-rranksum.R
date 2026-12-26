# Stata 19 Base Reference Manual — ranksum
# https://www.stata.com/manuals/rranksum.pdf
#
#   use "fuel2.dta"
#   ranksum mpg, by(treat)
#   median mpg, by(treat) exact

test_that("ranksum: manual example output", {
  res <- run_manual_example(
    c(
      "use \"fuel2.dta\"",
      "ranksum mpg, by(treat)",
      "median mpg, by(treat) exact"
    )
    , data = c("fuel2")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Untreated\\s+12\\s+128\\s+150")
  expect_manual_output_match(res, "Treated\\s+12\\s+172\\s+150")
  expect_manual_output_match(res, "Combined\\s+24\\s+300\\s+300")
  expect_manual_output_match(res, "Unadjusted variance\\s+300\\.00")
  expect_manual_output_match(res, "Adjustment for ties\\s+-4\\.04")
  expect_manual_output_match(res, "Adjusted variance\\s+295\\.96")
  expect_manual_output_match(res, "z\\s*=\\s*-1\\.279")
  expect_manual_output_match(res, "Prob > \\|z\\|\\s*=\\s*0\\.2010")
  expect_manual_output_match(res, "Exact prob\\s*=\\s*0\\.2117")
  expect_manual_output_match(res, "no\\s+7\\s+5\\s+12")
  expect_manual_output_match(res, "Pearson chi2\\(1\\)\\s*=\\s*0\\.6667\\s+Pr\\s*=\\s*0\\.414")
  expect_manual_output_match(res, "Fisher's exact\\s*=\\s*0\\.684")
  expect_manual_output_match(res, "1-sided Fisher's exact\\s*=\\s*0\\.342")
  expect_manual_output_match(res, "Pearson chi2\\(1\\)\\s*=\\s*0\\.1667\\s+Pr\\s*=\\s*0\\.683")
})

