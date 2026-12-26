# Stata 19 Base Reference Manual — vwls postestimation
# https://www.stata.com/manuals/rvwlspostestimation.pdf
#
# Uses [R] vwls Example 1 on vwlsxmpl.dta and exercises predict:
#   use vwlsxmpl.dta
#   vwls y x, sd(s)
#   predict yhat, xb
#   predict sep, stdp

test_that("vwlspostestimation: predict after manual vwls example", {
  res <- run_manual_example(
    c(
      'use "vwlsxmpl.dta", clear',
      "vwls y x, sd(s)",
      "predict yhat, xb",
      "predict sep, stdp",
      "count if !missing(yhat)",
      'display "VWLS_PRED_N=" r(N)',
      "summarize yhat sep"
    ),
    data = "vwlsxmpl"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Variance-weighted least-squares regression")
  expect_manual_output_match(res, "x\\s+\\.9824683\\s+\\.170409")
  expect_equal(manual_num(res, "VWLS_PRED_N"), 8)
})
