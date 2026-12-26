# Stata 19 Base Reference Manual — truncreg postestimation
# https://www.stata.com/manuals/rtruncregpostestimation.pdf
#
# Uses [R] truncreg Example 1 on laborsub.dta and exercises predict:
#   use laborsub.dta
#   truncreg whrs kl6 k618 wa we, ll(0)
#   predict xb, xb
#   predict sep, stdp
#   predict xb_es if e(sample), xb

test_that("truncregpostestimation: predict after manual truncreg example", {
  res <- run_manual_example(
    c(
      'use "laborsub.dta", clear',
      "truncreg whrs kl6 k618 wa we, ll(0)",
      "predict xb, xb",
      "predict sep, stdp",
      "predict xb_es if e(sample), xb",
      "count if !missing(xb)",
      'display "TRUNC_PRED_N=" r(N)',
      "count if !missing(xb_es)",
      'display "TRUNC_ES_N=" r(N)',
      "summarize xb",
      'display "TRUNC_XB_MEAN=" r(mean)',
      'display "TRUNC_XB_SD=" r(sd)',
      'display "TRUNC_XB_MIN=" r(min)',
      'display "TRUNC_XB_MAX=" r(max)',
      "summarize sep",
      'display "TRUNC_SEP_MEAN=" r(mean)',
      'display "TRUNC_SEP_SD=" r(sd)',
      'display "TRUNC_SEP_MIN=" r(min)',
      'display "TRUNC_SEP_MAX=" r(max)',
      "summarize xb_es",
      'display "TRUNC_ES_MEAN=" r(mean)',
      'display "TRUNC_ES_SD=" r(sd)'
    ),
    data = "laborsub"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Truncated regression")
  expect_manual_output_match(res, "Limit: Lower =\\s*0")
  expect_manual_output_match(res, "Log likelihood\\s*=\\s*-1200\\.9157")
  # Approx (1e-3): last-digit MLE rounding vs Stata.
  expect_manual_row_approx(res, "^\\s*kl6\\s+", c(-803.0042), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*/sigma\\s+", c(983.7262), tol = 1e-3)
  # predict without `if e(sample)` predicts both in and out of sample (250 obs)
  expect_equal(manual_num(res, "TRUNC_PRED_N"), 250)
  expect_equal(manual_num(res, "TRUNC_ES_N"), 150)
  # Exact MLE prediction summaries verified in R on laborsub.dta
  expect_equal(manual_num(res, "TRUNC_XB_MEAN"), 986.5100, tolerance = 1e-1)
  expect_equal(manual_num(res, "TRUNC_XB_SD"), 459.8883, tolerance = 1e-1)
  expect_equal(manual_num(res, "TRUNC_XB_MIN"), -1202.6761, tolerance = 1e-1)
  expect_equal(manual_num(res, "TRUNC_XB_MAX"), 1602.6146, tolerance = 1e-1)
  expect_equal(manual_num(res, "TRUNC_SEP_MEAN"), 252.2421, tolerance = 5e-1)
  expect_equal(manual_num(res, "TRUNC_SEP_SD"), 112.3325, tolerance = 5e-1)
  expect_equal(manual_num(res, "TRUNC_SEP_MIN"), 134.0251, tolerance = 5e-1)
  expect_equal(manual_num(res, "TRUNC_SEP_MAX"), 896.8788, tolerance = 1.0)
  expect_equal(manual_num(res, "TRUNC_ES_MEAN"), 1051.5270, tolerance = 1e-1)
  expect_equal(manual_num(res, "TRUNC_ES_SD"), 402.2325, tolerance = 1e-1)
})
