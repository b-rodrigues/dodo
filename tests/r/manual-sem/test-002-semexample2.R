# Stata 19 Structural Equation Modeling Reference Manual — Example 2
# https://www.stata.com/manuals/semexample2.pdf
#
# Creating a dataset from published covariances (ssd init / set / status / describe / list / save)

test_that("SEM Example 2: creating an SSD dataset from published covariances", {
  res <- run_manual_example(
    c(
      "clear all",
      "ssd init a1 a2 a3 a4 a5 c1 c2 c3 c4 c5",
      "ssd set obs 216",
      "#delimit ;",
      "ssd set cov 2038.035 \\",
      "            1631.766 1932.163 \\",
      "            1393.567 1336.871 1313.809 \\",
      "            1657.299 1647.164 1273.261 2034.216 \\",
      "            1721.830 1688.292 1498.401 1677.767 2061.875 \\",
      "             659.795  702.969  585.019  656.527  775.118  630.518 \\",
      "             779.519  790.448  653.734  764.755  871.211  500.128  741.767 \\",
      "             899.912  879.179  750.037  897.441 1008.287  648.935  679.970 1087.409 \\",
      "             775.235  739.157  659.867  751.860  895.616  550.476  603.950  677.865  855.272 \\",
      "             821.170  785.419  669.951  802.825  877.681  491.042  574.775  686.391  622.830  728.674 ;",
      "#delimit cr",
      'save "sem_2fmm_local.dta", replace',
      "ssd status",
      "ssd describe",
      'display "SSD_N=" r(N)',
      'display "SSD_K=" r(k)',
      'display "SSD_G=" r(G)',
      'display "SSD_COMP=" r(complete)',
      'display "SSD_CMEANS=" r(complete_means)',
      'display "SSD_CCOV=" r(complete_covariances)',
      'label data "Affective and cognitive arousal"',
      'label var a1 "affective arousal 1"',
      'label var a2 "affective arousal 2"',
      'label var a3 "affective arousal 3"',
      'label var a4 "affective arousal 4"',
      'label var a5 "affective arousal 5"',
      'label var c1 "cognitive arousal 1"',
      'label var c2 "cognitive arousal 2"',
      'label var c3 "cognitive arousal 3"',
      'label var c4 "cognitive arousal 4"',
      'label var c5 "cognitive arousal 5"',
      "ssd describe",
      "ssd list"
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Summary statistics data initialized")
  expect_manual_output_match(res, "Observations:\\s+216")
  expect_manual_output_match(res, "Variables:\\s+10")
  expect_manual_num_approx(res, "SSD_N", 216, tol = 0)
  expect_manual_num_approx(res, "SSD_K", 10, tol = 0)
  expect_manual_num_approx(res, "SSD_G", 1, tol = 0)
  expect_manual_num_approx(res, "SSD_COMP", 1, tol = 0)
  expect_manual_num_approx(res, "SSD_CMEANS", 0, tol = 0)
  expect_manual_num_approx(res, "SSD_CCOV", 1, tol = 0)
  expect_manual_output_match(res, "2038\\.035")
  expect_manual_output_match(res, "728\\.674")
})
