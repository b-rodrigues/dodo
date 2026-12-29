# Stata 19 Choice Models Reference Manual — cmtab
# https://www.stata.com/manuals/cmcmtab.pdf

test_that("CM manual 015 cmtab: example 1 cross-sectional", {
  res <- run_manual_example(
    c(
      'use "carchoice.dta", clear',
      "cmset consumerid car",
      'display "EX1_ONE"',
      "cmtab, choice(purchase)",
      'display "EX1_TWO"',
      "cmtab gender, choice(purchase)",
      'display "EX1_ROW_CHI2"',
      "cmtab gender, choice(purchase) row chi2",
      'display "R_CHI2=" %12.6f r(chi2)',
      'display "R_P=" %12.6f r(p)',
      'display "R_N=" r(N)',
      'display "R_R=" r(r)',
      'display "R_C=" r(c)',
      'display "EX1_TRANS"',
      "cmtab gender, choice(purchase) row chi2 nokey transpose"
    ),
    data = "carchoice"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "EX1_ONE", "EX1_TWO")
  expect_manual_output_match(s1, "Tabulation of chosen alternatives \\(purchase = 1\\)")
  expect_manual_row_approx(s1, "^\\s*American\\s+", c(384, 43.39, 43.39), tol = 0.01)
  expect_manual_row_approx(s1, "^\\s*Japanese\\s+", c(326, 36.84, 80.23), tol = 0.01)
  expect_manual_row_approx(s1, "^\\s*European\\s+", c(135, 15.25, 95.48), tol = 0.01)
  expect_manual_row_approx(s1, "^\\s*Korean\\s+", c(40, 4.52, 100.00), tol = 0.01)
  expect_manual_row_approx(s1, "^\\s*Total\\s+", c(885, 100.00), tol = 0.01)

  s2 <- manual_section(res, "EX1_TWO", "EX1_ROW_CHI2")
  expect_manual_output_match(s2, "gender is constant within case")
  expect_manual_row_approx(s2, "^\\s*American\\s+", c(96, 280, 376), tol = 0)
  expect_manual_row_approx(s2, "^\\s*Japanese\\s+", c(110, 206, 316), tol = 0)
  expect_manual_row_approx(s2, "^\\s*European\\s+", c(22, 108, 130), tol = 0)
  expect_manual_row_approx(s2, "^\\s*Korean\\s+", c(8, 32, 40), tol = 0)
  expect_manual_row_approx(s2, "^\\s*Total\\s+", c(236, 626, 862), tol = 0)

  s3 <- manual_section(res, "EX1_ROW_CHI2", "EX1_TRANS")
  expect_manual_output_match(s3, "Key")
  expect_manual_output_match(s3, "row percentage")
  expect_manual_output_match(s3, "25\\.53\\s+74\\.47\\s+100\\.00")
  expect_manual_output_match(s3, "34\\.81\\s+65\\.19\\s+100\\.00")
  expect_manual_output_match(s3, "16\\.92\\s+83\\.08\\s+100\\.00")
  expect_manual_output_match(s3, "20\\.00\\s+80\\.00\\s+100\\.00")
  expect_manual_output_match(s3, "Pearson chi2\\(3\\)\\s*=\\s*17\\.6654\\s+Pr\\s*=\\s*0\\.001")
  expect_manual_num_approx(s3, "R_CHI2", 17.6654, tol = 0.001)
  expect_manual_num_approx(s3, "R_P", 0.000516, tol = 0.0005)
  expect_equal(manual_num(s3, "R_N"), 862)
  expect_equal(manual_num(s3, "R_R"), 4)
  expect_equal(manual_num(s3, "R_C"), 2)

  s4 <- manual_section(res, "EX1_TRANS")
  expect_manual_row_approx(s4, "^\\s*Female\\s+", c(96, 110, 22, 8, 236), tol = 0)
  expect_manual_row_approx(s4, "^\\s*Male\\s+", c(280, 206, 108, 32, 626), tol = 0)
  expect_manual_row_approx(s4, "^\\s*Total\\s+", c(376, 316, 130, 40, 862), tol = 0)
  expect_manual_output_match(s4, "Pearson chi2\\(3\\)\\s*=\\s*17\\.6654\\s+Pr\\s*=\\s*0\\.001")
})

test_that("CM manual 015 cmtab: example 2 panel time, timelast, compact", {
  res <- run_manual_example(
    c(
      'use "transport.dta", clear',
      "cmset id t alt",
      'display "EX2_TIME"',
      "cmtab, choice(choice) time column chi2",
      'display "EX2_PARTTIME"',
      "cmtab parttime, choice(choice) column nokey",
      'display "EX2_3WAY"',
      "cmtab parttime, choice(choice) row chi2 nokey time transpose",
      'display "EX2_TIMELAST"',
      "cmtab parttime, choice(choice) column chi2 nokey time timelast",
      'display "EX2_COMPACT"',
      "cmtab parttime, choice(choice) time timelast compact"
    ),
    data = "transport"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "EX2_TIME", "EX2_PARTTIME")
  expect_manual_row_approx(s1, "^\\s*Car\\s+", c(234, 359, 388, 981), tol = 0)
  expect_manual_row_approx(s1, "^\\s*Public\\s+", c(108, 81, 67, 256), tol = 0)
  expect_manual_row_approx(s1, "^\\s*Bicycle\\s+", c(74, 40, 31, 145), tol = 0)
  expect_manual_row_approx(s1, "^\\s*Walk\\s+", c(84, 20, 14, 118), tol = 0)
  expect_manual_row_approx(s1, "^\\s*Total\\s+", c(500, 500, 500, 1500), tol = 0)
  expect_manual_output_match(s1, "Pearson chi2\\(6\\)\\s*=\\s*148\\.9651\\s+Pr\\s*=\\s*0\\.000")

  s2 <- manual_section(res, "EX2_PARTTIME", "EX2_3WAY")
  expect_manual_row_approx(s2, "^\\s*Car\\s+", c(503, 478, 981), tol = 0)
  expect_manual_row_approx(s2, "^\\s*Public\\s+", c(132, 124, 256), tol = 0)
  expect_manual_row_approx(s2, "^\\s*Bicycle\\s+", c(72, 73, 145), tol = 0)
  expect_manual_row_approx(s2, "^\\s*Walk\\s+", c(46, 72, 118), tol = 0)
  expect_manual_row_approx(s2, "^\\s*Total\\s+", c(753, 747, 1500), tol = 0)

  s3 <- manual_section(res, "EX2_3WAY", "EX2_TIMELAST")
  expect_manual_output_match(s3, "time t = 1")
  expect_manual_output_match(s3, "time t = 2")
  expect_manual_output_match(s3, "time t = 3")
  expect_manual_output_match(s3, "Pearson chi2\\(3\\)\\s*=\\s*5\\.0154\\s+Pr\\s*=\\s*0\\.171")
  expect_manual_output_match(s3, "Pearson chi2\\(3\\)\\s*=\\s*0\\.8683\\s+Pr\\s*=\\s*0\\.833")
  expect_manual_output_match(s3, "Pearson chi2\\(3\\)\\s*=\\s*5\\.2158\\s+Pr\\s*=\\s*0\\.157")

  s4 <- manual_section(res, "EX2_TIMELAST", "EX2_COMPACT")
  expect_manual_output_match(s4, "parttime = 0")
  expect_manual_output_match(s4, "parttime = 1")
  expect_manual_output_match(s4, "Pearson chi2\\(6\\)\\s*=\\s*57\\.2439\\s+Pr\\s*=\\s*0\\.000")
  expect_manual_output_match(s4, "Pearson chi2\\(6\\)\\s*=\\s*93\\.5435\\s+Pr\\s*=\\s*0\\.000")

  s5 <- manual_section(res, "EX2_COMPACT")
  expect_manual_row_approx(s5, "^\\s*Car\\s+", c(119, 186, 198, 115, 173, 190), tol = 0)
  expect_manual_row_approx(s5, "^\\s*Public\\s+", c(53, 43, 36, 55, 38, 31), tol = 0)
  expect_manual_row_approx(s5, "^\\s*Bicycle\\s+", c(34, 18, 20, 40, 22, 11), tol = 0)
  expect_manual_row_approx(s5, "^\\s*Walk\\s+", c(31, 11, 4, 53, 9, 10), tol = 0)
})
