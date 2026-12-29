# Stata 19 Choice Models Reference Manual — cmroprobit postestimation
# https://www.stata.com/manuals/cmcmroprobitpostestimation.pdf

test_that("CM manual 011 cmroprobit postestimation: predict pr and pr1", {
  res <- run_manual_example(
    c(
      'use "wlsrank.dta", clear',
      "cmset id jobchar",
      "keep if noties",
      "generate currentjob = 1 if low==1",
      "replace currentjob = 2 if low==0 & high==0",
      "replace currentjob = 3 if high==1",
      'label define current 1 "Low" 2 "Neither" 3 "High"',
      "label values currentjob current",
      "quietly cmroprobit rank i.currentjob, casevars(i.female score) reverse",
      "predict prob, pr",
      "predict prob1, pr1",
      "list id jobchar rank prob prob1 in 1/12, sepby(id)"
    ),
    data = "wlsrank"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "^\\s*1\\.\\s+13\\s+Esteem\\s+4\\s+", c(0.0424396, 0.0159974), tol = 0.005)
  expect_manual_row_approx(res, "^\\s*2\\.\\s+13\\s+Variety\\s+2\\s+", c(0.0424396, 0.6024934), tol = 0.008)
  expect_manual_row_approx(res, "^\\s*3\\.\\s+13\\s+Autonomy\\s+1\\s+", c(0.0424396, 0.1029332), tol = 0.005)
  expect_manual_row_approx(res, "^\\s*4\\.\\s+13\\s+Security\\s+3\\s+", c(0.0424396, 0.278576), tol = 0.008)
  expect_manual_row_approx(res, "^\\s*5\\.\\s+19\\s+Esteem\\s+3\\s+", c(0.0942127, 0.0140184), tol = 0.005)
  expect_manual_row_approx(res, "^\\s*6\\.\\s+19\\s+Variety\\s+2\\s+", c(0.0942127, 0.4026075), tol = 0.008)
  expect_manual_row_approx(res, "^\\s*7\\.\\s+19\\s+Autonomy\\s+4\\s+", c(0.0942127, 0.1232482), tol = 0.005)
  expect_manual_row_approx(res, "^\\s*8\\.\\s+19\\s+Security\\s+1\\s+", c(0.0942127, 0.4601093), tol = 0.008)
  expect_manual_row_approx(res, "^\\s*9\\.\\s+22\\s+Esteem\\s+4\\s+", c(0.1416861, 0.0255156), tol = 0.005)
  expect_manual_row_approx(res, "^\\s*10\\.\\s+22\\s+Variety\\s+1\\s+", c(0.1416861, 0.455048), tol = 0.008)
  expect_manual_row_approx(res, "^\\s*11\\.\\s+22\\s+Autonomy\\s+2\\s+", c(0.1416861, 0.2565435), tol = 0.008)
  expect_manual_row_approx(res, "^\\s*12\\.\\s+22\\s+Security\\s+3\\s+", c(0.1416861, 0.2629159), tol = 0.008)
})
