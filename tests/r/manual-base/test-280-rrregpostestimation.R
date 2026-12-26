# Stata 19 Base Reference Manual — rreg postestimation
# https://www.stata.com/manuals/rrregpostestimation.pdf
#
# Uses [R] rreg Example 1 on auto.dta and exercises predict:
#   use auto.dta
#   rreg mpg weight foreign
#   predict xb
#   predict r, residuals

test_that("rregpostestimation: predict xb and residuals after rreg", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "rreg mpg weight foreign",
      "predict xb",
      "predict r, residuals",
      "count if !missing(xb)",
      'display "RREG_PRED_N=" r(N)',
      "summarize r"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Robust regression")
  expect_manual_output_match(res, "weight\\s+-?\\.0063976")
  expect_equal(manual_num(res, "RREG_PRED_N"), 74)
  expect_manual_output_match(res, "Variable\\s+Obs\\s+Mean")
})
