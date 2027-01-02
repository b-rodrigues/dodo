# Stata 19 Survival Analysis Reference Manual — st_is
# https://www.stata.com/manuals/stst_is.pdf
#
# Executable syntax/behavior test for programmer subroutines:
# `st_is 2 full`, `st_is 2 analysis`, `st_show`, `st_show noshow`, and `st_ct`.

test_that("ST manual 010 st_is: validates st/ct status and returns r(119) when not st", {
  res <- run_manual_example(
    c(
      'clear',
      'input t d',
      '10 1',
      '20 0',
      'end',
      'capture noisily st_is 2 full',
      'display "RC_PRE=" _rc',
      'stset t, failure(d)',
      'capture noisily st_is 2 full',
      'display "RC_FULL=" _rc',
      'capture noisily st_is 2 analysis',
      'display "RC_ANAL=" _rc',
      'display "SHOW_BEGIN"',
      'st_show',
      'display "NOSHOW_BEGIN"',
      'st_show noshow',
      'display "CT_BEGIN"',
      'capture noisily st_ct',
      'display "RC_CT=" _rc'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "RC_PRE", 119, tol = 0)
  expect_manual_num_approx(res, "RC_FULL", 0, tol = 0)
  expect_manual_num_approx(res, "RC_ANAL", 0, tol = 0)
  expect_manual_num_approx(res, "RC_CT", 119, tol = 0)
  sh <- manual_section(res, "SHOW_BEGIN", "NOSHOW_BEGIN")
  expect_manual_output_match(sh, "Failure _d:\\s+d!=0 & d<\\.")
  expect_manual_output_match(sh, "Analysis time _t:\\s+t")
  ns <- manual_section(res, "NOSHOW_BEGIN", "CT_BEGIN")
  expect_manual_output_no_match(ns, "Failure _d:")
})
