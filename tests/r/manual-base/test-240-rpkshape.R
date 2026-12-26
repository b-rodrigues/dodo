# Stata 19 Base Reference Manual — pkshape
# https://www.stata.com/manuals/rpkshape.pdf
#
#   use "chowliu.dta"
#   list, sep(4)
#   pkshape id seq period1 period2, order(RT TR)
#   sort seq id period
#   list, sep(8)

test_that("pkshape: manual example output", {
  res <- run_manual_example(
    c(
      'use "chowliu.dta", clear',
      "list, sep(4)",
      "pkshape id seq period1 period2, order(RT TR)",
      "sort seq id period",
      "list, sep(8)"
    )
    , data = c("chowliu")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "1\\.\\s+1\\s+RT\\s+74\\.675\\s+R\\s+0\\s+1")
  expect_manual_output_match(res, "2\\.\\s+1\\s+RT\\s+73\\.675\\s+T\\s+R\\s+2")
  expect_manual_output_match(res, "25\\.\\s+2\\s+TR\\s+74\\.825\\s+T\\s+0\\s+1")
  expect_manual_output_match(res, "26\\.\\s+2\\s+TR\\s+37\\.35\\s+R\\s+T\\s+2")
  expect_manual_output_match(res, "48\\.\\s+22\\s+TR\\s+114\\.05\\s+R\\s+T\\s+2")
})

