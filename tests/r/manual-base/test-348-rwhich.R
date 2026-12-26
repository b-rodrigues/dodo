# Stata 19 Base Reference Manual — which
# https://www.stata.com/manuals/rwhich.pdf
#
# Example 1:
#   which test
#   which myprog
#
# Example 2:
#   which summarize
#   which junk

test_that("which: manual example output", {
  res <- run_manual_example(
    c(
      "which summarize",
      "capture noisily which junk",
      'display "WHICH_RC=" _rc'
    )
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "built-in command:\\s+summarize")
  expect_manual_output_match(res, "command junk not found as either built-in or ado-file")
  expect_equal(manual_num(res, "WHICH_RC"), 111)
})

test_that("which: Example 1 ado-file test command", {
  res <- run_manual_example(
    c(
      "which test"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # In Stata 19, `test` is implemented as an ado-file (test.ado) with a `*! version ...` line.
  expect_manual_output_match(res, "test\\.ado")
  expect_manual_output_match(res, "^\\*!\\s+version\\s+")
})

test_that("which: Example 1 local ado-file myprog with *! lines", {
  res <- run_manual_example(
    c(
      'file open fh using "myprog.ado", write replace',
      'file write fh "*! initial draft 2025-01-03" _n',
      'file write fh "*! handle zero-variance input" _n',
      'file write fh "program define myprog" _n',
      'file write fh "    version 19" _n',
      'file write fh "*! check binary edge case" _n',
      'file write fh "end" _n',
      "file close fh",
      # In Stata, `.` is on the default adopath; add it explicitly so ado lookup is exercised.
      'adopath + "."',
      "which myprog"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "myprog\\.ado")
  expect_manual_output_match(res, "^\\*! initial draft 2025-01-03$")
  expect_manual_output_match(res, "^\\*! handle zero-variance input$")
  expect_manual_output_match(res, "^\\*! check binary edge case$")
})

