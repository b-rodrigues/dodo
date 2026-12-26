# Stata 19 Base Reference Manual — lrtest
# https://www.stata.com/manuals/rlrtest.pdf
#
# Example 1:
#   use "lbw.dta"
#   logistic low age lwt i.race smoke ptl ht ui
#   test age lwt ptl ht
#   estimates store full
#   logistic low i.race smoke ui
#   lrtest full .

test_that("lrtest: manual example output", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "logistic low age lwt i.race smoke ptl ht ui",
      "test age lwt ptl ht",
      "estimates store full",
      "logistic low i.race smoke ui",
      "lrtest full ."
    ),
    data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Likelihood-ratio test")
  expect_manual_output_match(res, "Assumption:\\s+\\.\\s+nested within\\s+full")
  expect_manual_output_match(res, "LR\\s+chi2\\(4\\)\\s+=\\s+14\\.42")
  expect_manual_output_match(res, "Prob\\s+>\\s+chi2\\s+=\\s+0\\.0061")
})
