# Stata 19 Base Reference Manual — tnbreg postestimation
# https://www.stata.com/manuals/rtnbregpostestimation.pdf
#
# Uses [R] tnbreg Example 1 on medpar.dta and exercises predict:
#   use medpar.dta
#   tnbreg los died hmo type2-type3, vce(cluster provnum) nolog
#   predict nhat

test_that("tnbregpostestimation: predict after manual tnbreg example", {
  res <- run_manual_example(
    c(
      'use "medpar.dta", clear',
      "tnbreg los died hmo type2-type3, vce(cluster provnum) nolog",
      "predict nhat",
      "count if !missing(nhat)",
      'display "TNB_PRED_N=" r(N)',
      "summarize nhat",
      'display "TNB_PRED_MEAN=" r(mean)',
      'display "TNB_PRED_SD=" r(sd)',
      'display "TNB_PRED_MIN=" r(min)',
      'display "TNB_PRED_MAX=" r(max)'
    ),
    data = "medpar"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Truncated negative binomial regression")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*1,495")
  expect_manual_output_match(res, "Log pseudolikelihood\\s*=\\s*-4737\\.535")
  expect_manual_output_match(res, "died\\s+-\\.2521884")
  expect_manual_output_match(res, "alpha\\s+\\.5325343")
  expect_equal(manual_num(res, "TNB_PRED_N"), 1495)
  # Exact MLE prediction summaries verified in R on medpar.dta
  expect_equal(manual_num(res, "TNB_PRED_MEAN"), 9.506317, tolerance = 1e-3)
  expect_equal(manual_num(res, "TNB_PRED_SD"), 2.633881, tolerance = 1e-3)
  expect_equal(manual_num(res, "TNB_PRED_MIN"), 6.662014, tolerance = 1e-3)
  expect_equal(manual_num(res, "TNB_PRED_MAX"), 19.902346, tolerance = 1e-3)
})
