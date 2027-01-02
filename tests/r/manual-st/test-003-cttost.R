# Stata 19 Survival Analysis Reference Manual — cttost
# https://www.stata.com/manuals/stcttost.pdf
#
# Worked example:
# - Converting count-time data to survival-time data and running sts test (cttost.dta)

test_that("ST manual 003 cttost: convert count-time data and run log-rank test (cttost.dta)", {
  res <- run_manual_example(
    c(
      'use "cttost.dta", clear',
      'display "CT_BEGIN"',
      'ct',
      'display "LIST_BEGIN"',
      'list in 1/5',
      'display "CTTOST_BEGIN"',
      'cttost',
      'display "STSTEST_BEGIN"',
      'sts test treat, logrank'
    ),
    data = "cttost"
  )

  expect_identical(res$status, 0L, info = res$output)

  ct_sec <- manual_section(res, "CT_BEGIN", "LIST_BEGIN")
  expect_manual_output_match(ct_sec, "Count-time data settings")
  expect_manual_output_match(ct_sec, "Time:\\s+time")
  expect_manual_output_match(ct_sec, "Failures:\\s+ndead")
  expect_manual_output_match(ct_sec, "Number lost:\\s+ncens")
  expect_manual_output_match(ct_sec, "Number entered:\\s+All enter at time 0")
  expect_manual_output_match(ct_sec, "Group variables:\\s+agecat treat")

  list_sec <- manual_section(res, "LIST_BEGIN", "CTTOST_BEGIN")
  expect_manual_row_approx(list_sec, "^\\s*1\\.\\s+", c(2, 1, 464, 4, 0), tol = 0, label = "cttost row 1")
  expect_manual_row_approx(list_sec, "^\\s*2\\.\\s+", c(3, 0, 268, 3, 1), tol = 0, label = "cttost row 2")
  expect_manual_row_approx(list_sec, "^\\s*3\\.\\s+", c(2, 0, 638, 2, 0), tol = 0, label = "cttost row 3")
  expect_manual_row_approx(list_sec, "^\\s*4\\.\\s+", c(1, 0, 803, 1, 4), tol = 0, label = "cttost row 4")
  expect_manual_row_approx(list_sec, "^\\s*5\\.\\s+", c(1, 0, 431, 2, 0), tol = 0, label = "cttost row 5")

  conv_sec <- manual_section(res, "CTTOST_BEGIN", "STSTEST_BEGIN")
  expect_manual_output_match(conv_sec, "Count-time data settings")
  expect_manual_output_match(conv_sec, "Time:\\s+time")
  expect_manual_output_match(conv_sec, "Failures:\\s+ndead")
  expect_manual_output_match(conv_sec, "Number lost:\\s+ncens")
  expect_manual_output_match(conv_sec, "Number entered:\\s+All enter at time 0")
  expect_manual_output_match(conv_sec, "Group variables:\\s+agecat treat")
  expect_manual_output_match(conv_sec, "Converting count-time data to survival-time data")
  expect_manual_output_match(conv_sec, "Survival-time data settings")
  expect_manual_output_match(conv_sec, "Failure event:\\s+ndead!=0 & ndead<\\.")
  expect_manual_output_match(conv_sec, "Observed time interval:\\s+\\(0, time\\]")
  expect_manual_output_match(conv_sec, "Exit on or before:\\s+failure")
  expect_manual_output_match(conv_sec, "Weight:\\s+\\[fweight=w\\]")
  expect_manual_output_match(conv_sec, "\\b33\\s+total observations")
  expect_manual_output_match(conv_sec, "\\b0\\s+exclusions")
  expect_manual_output_match(conv_sec, "\\b33\\s+physical observations remaining, equal to")
  expect_manual_output_match(conv_sec, "\\b82\\s+weighted observations, representing")
  expect_manual_output_match(conv_sec, "\\b39\\s+failures in single-record/single-failure data")
  expect_manual_output_match(conv_sec, "48,726\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(conv_sec, "At risk from t\\s*=", 0, tol = 0, label = "at risk from")
  expect_manual_row_approx(conv_sec, "Earliest observed entry t\\s*=", 0, tol = 0, label = "earliest entry")
  expect_manual_row_approx(conv_sec, "Last observed exit t\\s*=", 1227, tol = 0, label = "last exit")

  test_sec <- manual_section(res, "STSTEST_BEGIN")
  expect_manual_output_match(test_sec, "Failure _d:\\s+ndead")
  expect_manual_output_match(test_sec, "Analysis time _t:\\s+time")
  expect_manual_output_match(test_sec, "Weight:\\s+\\[fweight=w\\]")
  expect_manual_output_match(test_sec, "Log-rank test")
  expect_manual_row_approx(test_sec, "^\\s*0\\s+", c(22, 17.05), tol = 1e-2, label = "logrank treat=0")
  expect_manual_row_approx(test_sec, "^\\s*1\\s+", c(17, 21.95), tol = 1e-2, label = "logrank treat=1")
  expect_manual_row_approx(test_sec, "^\\s*Total\\s+", c(39, 39.00), tol = 1e-2, label = "logrank total")
  expect_manual_row_approx(test_sec, "chi2\\(1\\)\\s*=", 2.73, tol = 1e-2, label = "logrank chi2")
  expect_manual_row_approx(test_sec, "Pr>chi2\\s*=", 0.0986, tol = 1e-4, label = "logrank p")
})
