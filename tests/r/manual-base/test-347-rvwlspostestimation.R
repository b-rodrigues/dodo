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
      "summarize yhat",
      'display "VWLS_YHAT_MEAN=" r(mean)',
      'display "VWLS_YHAT_SD=" r(sd)',
      'display "VWLS_YHAT_MIN=" r(min)',
      'display "VWLS_YHAT_MAX=" r(max)',
      "summarize sep",
      'display "VWLS_SEP_MEAN=" r(mean)',
      'display "VWLS_SEP_SD=" r(sd)',
      'display "VWLS_SEP_MIN=" r(min)',
      'display "VWLS_SEP_MAX=" r(max)'
    ),
    data = "vwlsxmpl"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Variance-weighted least-squares regression")
  expect_manual_output_match(res, "x\\s+\\.9824683\\s+\\.170409")
  expect_manual_output_match(res, "_cons\\s+\\.1138554\\s+\\.51484")
  expect_equal(manual_num(res, "VWLS_PRED_N"), 8)
  # Exact analytical WLS predictions verified in R on vwlsxmpl.dta
  expect_equal(manual_num(res, "VWLS_YHAT_MEAN"), 4.5349630, tolerance = 1e-5)
  expect_equal(manual_num(res, "VWLS_YHAT_SD"), 2.4065461, tolerance = 1e-5)
  expect_equal(manual_num(res, "VWLS_YHAT_MIN"), 1.0963238, tolerance = 1e-5)
  expect_equal(manual_num(res, "VWLS_YHAT_MAX"), 7.9736022, tolerance = 1e-5)
  expect_equal(manual_num(res, "VWLS_SEP_MEAN"), 0.5465621, tolerance = 1e-5)
  expect_equal(manual_num(res, "VWLS_SEP_SD"), 0.2534971, tolerance = 1e-5)
  expect_equal(manual_num(res, "VWLS_SEP_MIN"), 0.3034148, tolerance = 1e-5)
  expect_equal(manual_num(res, "VWLS_SEP_MAX"), 0.9833335, tolerance = 1e-5)
})
