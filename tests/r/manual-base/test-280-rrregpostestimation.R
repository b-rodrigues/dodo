# Stata 19 Base Reference Manual — rreg postestimation
# https://www.stata.com/manuals/rrregpostestimation.pdf
#
# Uses [R] rreg Example 1 on auto.dta and exercises predict (xb, residuals,
# stdp, hat with genwt()):
#   use "auto.dta", clear
#   rreg mpg weight foreign, genwt(w)
#   predict xb
#   predict r, residuals
#   predict s, stdp
#   predict h, hat

test_that("rregpostestimation: predict xb, residuals, stdp, and hat after rreg", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "rreg mpg weight foreign, genwt(w)",
      "predict xb",
      "predict r, residuals",
      "predict s, stdp",
      "predict h, hat",
      "count if !missing(xb)",
      'display "RREG_XB_N=" r(N)',
      "count if !missing(r)",
      'display "RREG_R_N=" r(N)',
      "count if !missing(s)",
      'display "RREG_S_N=" r(N)',
      "count if !missing(h)",
      'display "RREG_H_N=" r(N)',
      "gen double diff = abs(mpg - (xb + r))",
      "quietly summarize diff",
      'display "RREG_MAX_DIFF=" r(max)',
      "quietly summarize h",
      'display "RREG_H_SUM=" r(sum)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Robust\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_output_match(res, "weight\\s+-\\.0063976\\s+\\.0003718\\s+-17\\.21\\s+0\\.000")
  expect_manual_output_match(res, "foreign\\s+-3\\.182639\\s+\\.627964\\s+-5\\.07\\s+0\\.000")
  expect_manual_output_match(res, "_cons\\s+40\\.64022\\s+1\\.263841\\s+32\\.16\\s+0\\.000")
  expect_equal(manual_num(res, "RREG_XB_N"), 74)
  expect_equal(manual_num(res, "RREG_R_N"), 74)
  expect_equal(manual_num(res, "RREG_S_N"), 74)
  expect_equal(manual_num(res, "RREG_H_N"), 74)
  expect_lt(manual_num(res, "RREG_MAX_DIFF"), 1e-5)
  expect_equal(manual_num(res, "RREG_H_SUM"), 3, tolerance = 1e-4)
})
