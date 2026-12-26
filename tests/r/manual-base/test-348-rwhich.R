# Stata 19 Base Reference Manual — which
# https://www.stata.com/manuals/rwhich.pdf
#
#   which test
#   which myprog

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

