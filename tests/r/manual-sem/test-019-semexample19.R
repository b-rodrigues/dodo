# Stata 19 Structural Equation Modeling Reference Manual — Example 19
# https://www.stata.com/manuals/semexample19.pdf
#
# Creating multiple-group summary statistics data (ssd addgroup)

test_that("SEM Example 19: creating two-group SSD with ssd addgroup", {
  res <- run_manual_example(
    c(
      "clear all",
      "#delimit ;",
      "ssd init phyab1 phyab2 phyab3 phyab4 appear1 appear2 appear3 appear4 peerrel1 peerrel2 peerrel3 peerrel4 parrel1 parrel2 parrel3 parrel4 ;",
      "ssd set obs 134 ;",
      "ssd set means 8.34 8.34 8.37 8.40 7.51 7.22 7.03 7.13 8.44 7.62 7.06 7.89 9.32 9.39 8.69 9.13 ;",
      "ssd set sd 1.90 1.75 2.06 1.88 2.30 2.63 2.71 2.42 2.05 2.22 2.38 2.12 1.21 1.21 1.71 1.32 ;",
      "ssd set corr",
      "  1.0 \\",
      "  .50 1.0 \\",
      "  .59 .46 1.0 \\",
      "  .58 .43 .66 1.0 \\",
      "  .30 .27 .35 .46 1.0 \\",
      "  .32 .34 .38 .39 .71 1.0 \\",
      "  .38 .41 .43 .53 .68 .67 1.0 \\",
      "  .23 .29 .33 .43 .61 .63 .73 1.0 \\",
      "  .43 .32 .40 .42 .36 .34 .45 .42 1.0 \\",
      "  .38 .40 .38 .49 .53 .61 .69 .59 .59 1.0 \\",
      "  .27 .24 .41 .37 .43 .46 .57 .57 .61 .59 1.0 \\",
      "  .43 .41 .37 .47 .51 .45 .63 .61 .59 .58 .65 1.0 \\",
      "  .20 .14 .15 .18 .22 .21 .13 .03 .15 .19 .12 .14 1.0 \\",
      "  .29 .18 .26 .20 .25 .29 .17 .25 .35 .23 .23 .28 .25 1.0 \\",
      "  .37 .14 .34 .37 .34 .34 .35 .33 .42 .36 .39 .39 .53 .50 1.0 \\",
      "  .13 .10 .16 .21 .33 .28 .23 .22 .23 .25 .23 .28 .46 .43 .59 1.0 ;",
      "#delimit cr",
      "ssd addgroup grade",
      "#delimit ;",
      "ssd set obs 251 ;",
      "ssd set corr",
      "  1.0 \\",
      "  .31 1.0 \\",
      "  .52 .45 1.0 \\",
      "  .54 .46 .70 1.0 \\",
      "  .15 .33 .22 .21 1.0 \\",
      "  .14 .28 .21 .13 .72 1.0 \\",
      "  .16 .32 .35 .31 .59 .56 1.0 \\",
      "  .23 .29 .43 .36 .55 .51 .65 1.0 \\",
      "  .24 .13 .24 .23 .25 .24 .24 .30 1.0 \\",
      "  .19 .26 .22 .18 .34 .37 .36 .32 .38 1.0 \\",
      "  .16 .24 .36 .30 .33 .29 .44 .51 .47 .50 1.0 \\",
      "  .16 .21 .35 .24 .31 .33 .41 .39 .47 .47 .55 1.0 \\",
      "  .08 .18 .09 .12 .19 .24 .08 .21 .21 .19 .19 .20 1.0 \\",
      "  .01 -.01 .03 .02 .10 .13 .03 .05 .26 .17 .23 .26 .33 1.0 \\",
      "  .06 .19 .22 .22 .23 .24 .20 .26 .16 .23 .38 .24 .42 .40 1.0 \\",
      "  .04 .17 .10 .07 .26 .24 .12 .26 .16 .22 .32 .17 .42 .42 .65 1.0 ;",
      "ssd set sd 1.84 1.94 2.07 1.82 2.34 2.61 2.48 2.34 1.71 1.93 2.18 1.94 1.31 1.57 1.77 1.47 ;",
      "ssd set means 8.20 8.23 8.17 8.56 7.41 7.00 7.17 7.40 8.81 7.94 7.52 8.29 9.35 9.13 8.67 9.00 ;",
      "#delimit cr",
      "ssd describe",
      'display "SSD_N=" r(N)',
      'display "SSD_K=" r(k)',
      'display "SSD_G=" r(G)',
      'display "SSD_GV=" r(groupvar)',
      'save "sem_2fmmby_local.dta", replace'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Group variable: grade \\(2 groups\\)")
  expect_manual_output_match(res, "Obs by group:\\s*134,\\s*251")
  expect_manual_num_approx(res, "SSD_N", 385, tol = 0)
  expect_manual_num_approx(res, "SSD_K", 16, tol = 0)
  expect_manual_num_approx(res, "SSD_G", 2, tol = 0)
  expect_equal(manual_tag(res, "SSD_GV"), "grade")
})
