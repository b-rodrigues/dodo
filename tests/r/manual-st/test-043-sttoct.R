# Stata 19 Survival Analysis Reference Manual — sttoct
# https://www.stata.com/manuals/ststtoct.pdf
#
# Executable syntax/behavior test verifying st -> ct (`sttoct`) -> st (`cttost`)
# round-trip preserves survival counts and passes `st_ct`.

test_that("ST manual 043 sttoct: round-trips survival-time data through count-time data", {
  res <- run_manual_example(
    c(
      'clear',
      'input t d g',
      '5 1 0',
      '5 1 0',
      '10 0 0',
      '7 1 1',
      '12 1 1',
      'end',
      'stset t, failure(d)',
      'sttoct, by(g)',
      'capture noisily st_ct',
      'display "RC_CT=" _rc',
      'display "CT_BEGIN"',
      'ct',
      'display "RT_BEGIN"',
      'cttost',
      'stsum'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "RC_CT", 0, tol = 0)
  ct_sec <- manual_section(res, "CT_BEGIN", "RT_BEGIN")
  expect_manual_output_match(ct_sec, "Count-time data settings")
  expect_manual_output_match(ct_sec, "Group variable:\\s+g")
  rt_sec <- manual_section(res, "RT_BEGIN")
  expect_manual_output_match(rt_sec, "\\b39\\s+total analysis time at risk")
  expect_manual_output_match(rt_sec, "\\b4\\s+failures")
})
