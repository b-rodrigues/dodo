# Stata 19 Base Reference Manual — more
# https://www.stata.com/manuals/rmore.pdf
#
# Manual syntax:
#   set more {on | off}
#   set pagesize #

test_that("more: set more and pagesize are reflected by query", {
  res <- run_manual_example(
    c(
      "set more on",
      "query",
      'display "MORE_ON_DONE=1"',
      "set more off",
      "query",
      'display "MORE_OFF_DONE=1"',
      "set pagesize 20",
      "query"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "MORE_ON_DONE"), 1)
  expect_equal(manual_num(res, "MORE_OFF_DONE"), 1)
  expect_manual_output_match(res, "set more\\s+on")
  expect_manual_output_match(res, "set more\\s+off")
  expect_manual_output_match(res, "set pagesize\\s+20")
})
