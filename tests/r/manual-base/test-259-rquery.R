# Stata 19 Base Reference Manual — query
# https://www.stata.com/manuals/rquery.pdf
#
#   query

test_that("query: manual example output", {
  res <- run_manual_example(
    c(
      "query"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Memory settings")
  expect_manual_output_match(res, "set maxvar\\s+5000")
  expect_manual_output_match(res, "Output settings")
  expect_manual_output_match(res, "set more\\s+(on|off)")
  expect_manual_output_match(res, "set linesize\\s+80")
  expect_manual_output_match(res, "set level\\s+95")
  expect_manual_output_match(res, "set emptycells\\s+keep")
  expect_manual_output_match(res, "RNG settings")
  expect_manual_output_match(res, "Other settings")
})

