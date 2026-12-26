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
      "summarize nhat"
    ),
    data = "medpar"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Truncated negative binomial regression")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*1,495")
  expect_manual_output_match(res, "died\\s+-?\\.2521884")
  expect_equal(manual_num(res, "TNB_PRED_N"), 1495)
})
