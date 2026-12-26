# Stata 19 Base Reference Manual — oneway
# https://www.stata.com/manuals/roneway.pdf
#
#   use "apple.dta"
#   describe
#   list, abbreviate(10)
#   oneway weight treatment

test_that("oneway: manual example output", {
  res <- run_manual_example(
    c(
      'use "apple.dta", clear',
      "describe",
      "list, abbreviate(10)",
      "oneway weight treatment"
    )
    , data = c("apple")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+117\\.5")
  expect_manual_output_match(res, "3\\.\\s+1\\s+104\\.4")
  expect_manual_output_match(res, "10\\.\\s+4\\s+67\\.3")
  expect_manual_output_match(res, "Between groups\\s+5295\\.54433\\s+3\\s+1765\\.18144\\s+21\\.46\\s+0\\.0013")
  expect_manual_output_match(res, "Within groups\\s+493\\.591667\\s+6\\s+82\\.2652778")
  expect_manual_output_match(res, "Total\\s+5789\\.136\\s+9\\s+643\\.237333")
  expect_manual_output_match(res, "Bartlett's equal-variances test: chi2\\(3\\) =\\s+1\\.3900\\s+Prob>chi2 = 0\\.708")
})

