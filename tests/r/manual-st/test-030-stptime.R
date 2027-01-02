# Stata 19 Survival Analysis Reference Manual — stptime
# https://www.stata.com/manuals/ststptime.pdf
#
# Worked examples:
# - Example 1: Overall and 10-year interval person-time and rates (stptime.dta)
# - Example 2: Age-specific CHD incidence rates (diet.dta)
# - Example 3: SMRs and rates/SMRs by hienergy (diet.dta, smrchd.dta)

test_that("ST manual 030 stptime: Example 1 stptime.dta match manual", {
  res <- run_manual_example(
    c(
      'use "stptime.dta", clear',
      'display "LIST_BEGIN"',
      'list in 1/5',
      'display "STSET_BEGIN"',
      'stset year, fail(fail) id(id)',
      'display "EX1A_BEGIN"',
      'stptime, title(Person-years)',
      'display "EX1A_R ptime=" r(ptime) " failures=" r(failures) " rate=" r(rate)',
      'display "EX1B_BEGIN"',
      'stptime, title(Person-years) per(1000)',
      'display "EX1C_BEGIN"',
      'stptime, per(1000) at(0(10)40) dd(4)'
    ),
    data = "stptime"
  )

  expect_identical(res$status, 0L, info = res$output)

  ls <- manual_section(res, "LIST_BEGIN", "STSET_BEGIN")
  expect_manual_row_approx(ls, "^\\s*1\\.\\s+", c(1, 19.6, 1), tol = 1e-4, label = "row 1")
  expect_manual_row_approx(ls, "^\\s*5\\.\\s+", c(5, 4.8, 1), tol = 1e-4, label = "row 5")

  st <- manual_section(res, "STSET_BEGIN", "EX1A_BEGIN")
  expect_manual_output_match(st, "30\\s+subjects")
  expect_manual_output_match(st, "30\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(st, "261\\.9\\s+total analysis time at risk")

  ex1a <- manual_section(res, "EX1A_BEGIN", "EX1B_BEGIN")
  expect_manual_row_approx(ex1a, "^\\s*Total\\s+", c(261.9, 30, 0.11454754, 0.08009, 0.1638299), tol = 1e-5, label = "ex1a total")
  expect_manual_num_approx(ex1a, "ptime", 261.9, tol = 1e-3, label = "ex1a r(ptime)")
  expect_manual_num_approx(ex1a, "failures", 30, tol = 0, label = "ex1a r(failures)")
  expect_manual_num_approx(ex1a, "rate", 0.11454754, tol = 1e-5, label = "ex1a r(rate)")

  ex1b <- manual_section(res, "EX1B_BEGIN", "EX1C_BEGIN")
  expect_manual_row_approx(ex1b, "^\\s*Total\\s+", c(261.9, 30, 114.54754, 80.09001, 163.8299), tol = 1e-3, label = "ex1b total")

  ex1c <- manual_section(res, "EX1C_BEGIN")
  expect_manual_row_approx(ex1c, "\\(0\\s*-\\s*10\\]", c(188.8000, 18, 95.3390, 60.0676, 151.3215), tol = 1e-3, label = "ex1c 0-10")
  expect_manual_row_approx(ex1c, "\\(10\\s*-\\s*20\\]", c(55.1000, 10, 181.4882, 97.6506, 337.3044), tol = 1e-3, label = "ex1c 10-20")
  expect_manual_row_approx(ex1c, "\\(20\\s*-\\s*30\\]", c(11.5000, 1, 86.9565, 12.2490, 617.3106), tol = 1e-3, label = "ex1c 20-30")
  expect_manual_row_approx(ex1c, ">\\s*30", c(6.5000, 1, 153.8462, 21.6713, 1092.1648), tol = 1e-3, label = "ex1c >30")
  expect_manual_row_approx(ex1c, "^\\s*Total\\s+", c(261.9000, 30, 114.5475, 80.0900, 163.8299), tol = 1e-3, label = "ex1c total")
})

test_that("ST manual 030 stptime: Examples 2 and 3 diet.dta and smrchd.dta match manual", {
  res <- run_manual_example(
    c(
      'use "diet.dta", clear',
      'stset dox, origin(time dob) enter(time doe) id(id) scale(365.25) fail(fail==1 3 13)',
      'display "EX2_BEGIN"',
      'stptime, per(1000) at(40(10)70) trim',
      'display "EX3A_BEGIN"',
      'stptime, smr(ageband rate) using("smrchd.dta") per(1000) at(40(10)70) trim',
      'display "EX3A_R expected=" r(expected) " smr=" r(smr) " lb=" r(lb) " ub=" r(ub)',
      'display "EX3B_BEGIN"',
      'stptime, by(hienergy) per(1000)',
      'display "EX3C_BEGIN"',
      'stptime, by(hienergy) per(1000) at(40(10)70) trim',
      'display "EX3D_BEGIN"',
      'stptime, smr(ageband rate) using("smrchd.dta") by(hienergy) per(1000) at(40(10)70) trim'
    ),
    data = c("diet", "smrchd")
  )

  expect_identical(res$status, 0L, info = res$output)

  ex2 <- manual_section(res, "EX2_BEGIN", "EX3A_BEGIN")
  expect_manual_row_approx(ex2, "\\(40\\s*-\\s*50\\]", c(907.00616, 6, 6.6151701, 2.971936, 14.72457), tol = 1e-3, label = "ex2 40-50")
  expect_manual_row_approx(ex2, "\\(50\\s*-\\s*60\\]", c(2107.0418, 18, 8.5427828, 5.382317, 13.55906), tol = 1e-3, label = "ex2 50-60")
  expect_manual_row_approx(ex2, "\\(60\\s*-\\s*70\\]", c(1493.2923, 22, 14.732548, 9.700656, 22.37457), tol = 1e-3, label = "ex2 60-70")
  expect_manual_row_approx(ex2, "^\\s*Total\\s+", c(4507.3402, 46, 10.205575, 7.644246, 13.62512), tol = 1e-3, label = "ex2 total")

  ex3a <- manual_section(res, "EX3A_BEGIN", "EX3B_BEGIN")
  expect_manual_row_approx(ex3a, "\\(40\\s*-\\s*50\\]", c(907.00616, 6, 5.62344, 1.067, 0.4793445, 2.374931), tol = 1e-3, label = "ex3a 40-50")
  expect_manual_row_approx(ex3a, "\\(50\\s*-\\s*60\\]", c(2107.0418, 18, 18.7527, 0.95986, 0.6047547, 1.52349), tol = 1e-3, label = "ex3a 50-60")
  expect_manual_row_approx(ex3a, "\\(60\\s*-\\s*70\\]", c(1493.2923, 22, 22.8474, 0.96291, 0.6340298, 1.46239), tol = 1e-3, label = "ex3a 60-70")
  expect_manual_row_approx(ex3a, "^\\s*Total\\s+", c(4507.3402, 46, 47.2235, 0.97409, 0.7296205, 1.300477), tol = 1e-3, label = "ex3a total")
  expect_manual_num_approx(ex3a, "expected", 47.2235, tol = 2e-3, label = "ex3a r(expected)")
  expect_manual_num_approx(ex3a, "smr", 0.97409, tol = 1e-3, label = "ex3a r(smr)")
  expect_manual_num_approx(ex3a, "lb", 0.7296205, tol = 1e-3, label = "ex3a r(lb)")
  expect_manual_num_approx(ex3a, "ub", 1.300477, tol = 1e-3, label = "ex3a r(ub)")

  ex3b <- manual_section(res, "EX3B_BEGIN", "EX3C_BEGIN")
  expect_manual_row_approx(ex3b, "^\\s*0\\s+", c(2059.4305, 28, 13.595992, 9.387478, 19.69123), tol = 1e-3, label = "ex3b h=0")
  expect_manual_row_approx(ex3b, "^\\s*1\\s+", c(2544.2382, 18, 7.0748093, 4.457431, 11.2291), tol = 1e-3, label = "ex3b h=1")
  expect_manual_row_approx(ex3b, "^\\s*Total\\s+", c(4603.6687, 46, 9.9920309, 7.484296, 13.34002), tol = 1e-3, label = "ex3b total")

  ex3c <- manual_section(res, "EX3C_BEGIN", "EX3D_BEGIN")
  expect_manual_row_approx(ex3c, "\\(40\\s*-\\s*50\\]", c(346.87474, 2, 5.76577, 1.442006, 23.05407), tol = 1e-3, occurrence = 1L, label = "ex3c h=0 40-50")
  expect_manual_row_approx(ex3c, "\\(50\\s*-\\s*60\\]", c(979.34018, 12, 12.253148, 6.958681, 21.57587), tol = 1e-3, occurrence = 1L, label = "ex3c h=0 50-60")
  expect_manual_row_approx(ex3c, ">\\s*60", c(699.13758, 14, 20.024671, 11.85966, 33.81104), tol = 1e-3, occurrence = 1L, label = "ex3c h=0 >60")
  expect_manual_row_approx(ex3c, "\\(40\\s*-\\s*50\\]", c(560.13142, 4, 7.1411813, 2.680213, 19.02702), tol = 1e-3, occurrence = 2L, label = "ex3c h=1 40-50")
  expect_manual_row_approx(ex3c, "\\(50\\s*-\\s*60\\]", c(1127.7016, 6, 5.3205566, 2.390317, 11.84292), tol = 1e-3, occurrence = 2L, label = "ex3c h=1 50-60")
  expect_manual_row_approx(ex3c, ">\\s*60", c(794.15469, 8, 10.073604, 5.037786, 20.14327), tol = 1e-3, occurrence = 2L, label = "ex3c h=1 >60")
  expect_manual_row_approx(ex3c, "^\\s*Total\\s+", c(4507.3402, 46, 10.205575, 7.644246, 13.62512), tol = 1e-3, label = "ex3c total")

  ex3d <- manual_section(res, "EX3D_BEGIN")
  expect_manual_row_approx(ex3d, "\\(40\\s*-\\s*50\\]", c(346.87474, 2, 2.15062, 0.9299629, 0.2325815, 3.718399), tol = 1e-3, occurrence = 1L, label = "ex3d h=0 40-50")
  expect_manual_row_approx(ex3d, "\\(50\\s*-\\s*60\\]", c(979.34018, 12, 8.71613, 1.376758, 0.7818743, 2.424256), tol = 1e-3, occurrence = 1L, label = "ex3d h=0 50-60")
  expect_manual_row_approx(ex3d, ">\\s*60", c(699.13758, 14, 10.6968, 1.308802, 0.7751411, 2.209872), tol = 1e-3, occurrence = 1L, label = "ex3d h=0 >60")
  expect_manual_row_approx(ex3d, "\\(40\\s*-\\s*50\\]", c(560.13142, 4, 3.47281, 1.151803, 0.4322924, 3.068875), tol = 1e-3, occurrence = 2L, label = "ex3d h=1 40-50")
  expect_manual_row_approx(ex3d, "\\(50\\s*-\\s*60\\]", c(1127.7016, 6, 10.0365, 0.5978154, 0.2685749, 1.330665), tol = 1e-3, occurrence = 2L, label = "ex3d h=1 50-60")
  expect_manual_row_approx(ex3d, ">\\s*60", c(794.15469, 8, 12.1506, 0.6584055, 0.329267, 1.316554), tol = 1e-3, occurrence = 2L, label = "ex3d h=1 >60")
  expect_manual_row_approx(ex3d, "^\\s*Total\\s+", c(4507.3402, 46, 47.2235, 0.9740917, 0.7296205, 1.300477), tol = 1e-3, label = "ex3d total")
})
