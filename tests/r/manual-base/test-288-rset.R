# Stata 19 Base Reference Manual — set
# https://www.stata.com/manuals/rset.pdf
#
# Manual states: set typed without arguments is equivalent to query.

test_that("set: no-argument set prints system settings like query", {
  res <- run_manual_example(
    c(
      "set",
      "query"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Memory settings")
  expect_manual_output_match(res, "set maxvar\\s+5000")
  expect_manual_output_match(res, "Output settings")
  expect_manual_output_match(res, "set linesize\\s+80")
})
