# Stata 19 Base Reference Manual — storedresults
# https://www.stata.com/manuals/rstoredresults.pdf
#
#   use "auto4.dta"
#   describe
#   return list

test_that("storedresults: manual example output", {
  res <- run_manual_example(
    c(
      'use "auto4.dta", clear',
      "describe",
      "return list"
    )
    , data = c("auto4")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Observations:\\s+74")
  expect_manual_output_match(res, "Variables:\\s+6")
  expect_manual_output_match(res, "r\\(changed\\) =\\s+0")
  expect_manual_output_match(res, "r\\(k\\) =\\s+6")
  expect_manual_output_match(res, "r\\(N\\) =\\s+74")
  expect_manual_output_match(res, "r\\(datalabel\\)\\s*:.*1978 automobile data")
})

