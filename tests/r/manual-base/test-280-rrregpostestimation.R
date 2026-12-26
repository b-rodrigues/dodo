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
  # Approx: rreg IRLS convergence diff vs Stata (weight/SE within 2e-7, t within 0.02).
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(-0.0063976, 0.0003718, -17.21, 0.000), tol = c(1e-6, 1e-6, 0.02, 1e-4))
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(-3.182639, 0.627964, -5.07, 0.000), tol = c(1e-4, 1e-4, 1e-3, 1e-4))
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(40.64022, 1.263841, 32.16, 0.000), tol = c(5e-5, 2e-4, 0.02, 1e-4))
  expect_equal(manual_num(res, "RREG_XB_N"), 74)
  expect_equal(manual_num(res, "RREG_R_N"), 74)
  expect_equal(manual_num(res, "RREG_S_N"), 74)
  expect_equal(manual_num(res, "RREG_H_N"), 74)
  expect_lt(manual_num(res, "RREG_MAX_DIFF"), 1e-5)
  expect_equal(manual_num(res, "RREG_H_SUM"), 3, tolerance = 1e-4)
})
