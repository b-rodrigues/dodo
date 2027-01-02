# Stata 19 Survival Analysis Reference Manual — stbase
# https://www.stata.com/manuals/ststbase.pdf
#
# Worked examples:
# - Example 1: stbase without at() on multiple-record, multiple-failure data (mfail.dta) + stcox
# - Example 2: stbase without at() with gaps and multiple failures (stbasexmpl.dta)
# - Example 3: stbase, at(5) forming a cross-sectional dataset (stbasexmpl2.dta)

test_that("ST manual 011 stbase: mfail.dta stset, stcox, stbase, stcox match manual", {
  res <- run_manual_example(
    c(
      'use "mfail.dta", clear',
      'display "STSET_BEGIN"',
      'stset',
      'display "COX1_BEGIN"',
      'stcox x1 x2',
      'display "STBASE_BEGIN"',
      'stbase, replace',
      'display "COX2_BEGIN"',
      'stcox x1 x2'
    ),
    data = "mfail"
  )

  expect_identical(res$status, 0L, info = res$output)

  stset_sec <- manual_section(res, "STSET_BEGIN", "COX1_BEGIN")
  expect_manual_output_match(stset_sec, "->\\s*stset t, id\\(id\\) failure\\(d\\) exit\\(time \\.\\) noshow")
  expect_manual_output_match(stset_sec, "ID variable:\\s+id")
  expect_manual_output_match(stset_sec, "Failure event:\\s+d!=0 & d<\\.")
  expect_manual_output_match(stset_sec, "Observed time interval:\\s+\\(t\\[_n-1\\], t\\]")
  expect_manual_output_match(stset_sec, "Exit on or before:\\s+time \\.")
  expect_manual_output_match(stset_sec, "1,734\\s+total observations")
  expect_manual_output_match(stset_sec, "\\b0\\s+exclusions")
  expect_manual_output_match(stset_sec, "1,734\\s+observations remaining, representing")
  expect_manual_output_match(stset_sec, "\\b926\\s+subjects")
  expect_manual_output_match(stset_sec, "\\b808\\s+failures in multiple-failure-per-subject data")
  expect_manual_output_match(stset_sec, "435,855\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(stset_sec, "At risk from t\\s*=", 0, tol = 0, label = "stset at risk")
  expect_manual_row_approx(stset_sec, "Earliest observed entry t\\s*=", 0, tol = 0, label = "stset earliest entry")
  expect_manual_row_approx(stset_sec, "Last observed exit t\\s*=", 960, tol = 0, label = "stset last exit")

  cox1 <- manual_section(res, "COX1_BEGIN", "STBASE_BEGIN")
  expect_manual_output_match(cox1, "Cox regression with Breslow method for ties")
  expect_manual_row_approx(cox1, "No\\. of subjects\\s*=", 926, tol = 0, label = "cox1 subjects")
  expect_manual_row_approx(cox1, "Number of obs\\s*=", 1734, tol = 0, label = "cox1 obs")
  expect_manual_row_approx(cox1, "No\\. of failures\\s*=", 808, tol = 0, label = "cox1 failures")
  expect_manual_row_approx(cox1, "Time at risk\\s*=", 435855, tol = 0, label = "cox1 time at risk")
  expect_manual_row_approx(cox1, "LR chi2\\(2\\)\\s*=", 113.53, tol = 0.05, label = "cox1 LR chi2")
  expect_manual_row_approx(cox1, "Log likelihood\\s*=", -4978.1914, tol = 1e-3, label = "cox1 ll")
  expect_manual_row_approx(cox1, "Prob > chi2\\s*=", 0.0000, tol = 1e-4, label = "cox1 p")
  expect_manual_row_approx(cox1, "^\\s*x1\\s+", c(2.273456, 0.216537, 8.62, 0.000, 1.886311, 2.740059), tol = 1e-3, label = "cox1 x1")
  expect_manual_row_approx(cox1, "^\\s*x2\\s+", c(0.329011, 0.0685638, -5.33, 0.000, 0.2186883, 0.4949888), tol = 1e-3, label = "cox1 x2")

  stbase_sec <- manual_section(res, "STBASE_BEGIN", "COX2_BEGIN")
  expect_manual_output_match(stbase_sec, "Converting multiple-record data to baseline data")
  expect_manual_output_match(stbase_sec, "1\\.\\s+No gaps\\.")
  expect_manual_output_match(stbase_sec, "2\\.\\s+There were multiple failures or reentries after failures\\.")
  expect_manual_output_match(stbase_sec, "3\\.\\s+Baseline data have multiple records per ID \\(id\\)\\.")
  expect_manual_output_match(stbase_sec, "4\\.\\s+All records have covariate values at baseline\\.")

  cox2 <- manual_section(res, "COX2_BEGIN")
  expect_manual_output_match(cox2, "Cox regression with Breslow method for ties")
  expect_manual_row_approx(cox2, "No\\. of subjects\\s*=", 926, tol = 0, label = "cox2 subjects")
  expect_manual_row_approx(cox2, "Number of obs\\s*=", 1734, tol = 0, label = "cox2 obs")
  expect_manual_row_approx(cox2, "No\\. of failures\\s*=", 1337, tol = 0, label = "cox2 failures")
  expect_manual_row_approx(cox2, "Time at risk\\s*=", 435855, tol = 0, label = "cox2 time at risk")
  expect_manual_row_approx(cox2, "LR chi2\\(2\\)\\s*=", 46.10, tol = 0.05, label = "cox2 LR chi2")
  expect_manual_row_approx(cox2, "Log likelihood\\s*=", -7863.9295, tol = 1e-3, label = "cox2 ll")
  expect_manual_row_approx(cox2, "Prob > chi2\\s*=", 0.0000, tol = 1e-4, label = "cox2 p")
  expect_manual_row_approx(cox2, "^\\s*x1\\s+", c(1.413195, 0.1107945, 4.41, 0.000, 1.211903, 1.647921), tol = 1e-3, label = "cox2 x1")
  expect_manual_row_approx(cox2, "^\\s*x2\\s+", c(0.4566673, 0.0765272, -4.68, 0.000, 0.3288196, 0.6342233), tol = 1e-3, label = "cox2 x2")
})

test_that("ST manual 011 stbase: stbasexmpl.dta gaps and multiple failures match manual", {
  res <- run_manual_example(
    c(
      'use "stbasexmpl.dta", clear',
      'display "LIST1_BEGIN"',
      'list, sepby(id)',
      'display "STSET_BEGIN"',
      'stset time, id(id) fail(death) time0(time0) exit(time .)',
      'display "LIST2_BEGIN"',
      'list, sepby(id)',
      'display "STBASE_BEGIN"',
      'stbase, replace',
      'display "LIST3_BEGIN"',
      'list, sepby(id)'
    ),
    data = "stbasexmpl"
  )

  expect_identical(res$status, 0L, info = res$output)

  list1 <- manual_section(res, "LIST1_BEGIN", "STSET_BEGIN")
  expect_manual_row_approx(list1, "^\\s*1\\.\\s+", c(1, 0, 2, 114, 0), tol = 0, label = "orig row 1")
  expect_manual_row_approx(list1, "^\\s*2\\.\\s+", c(1, 3, 5, 110, 0), tol = 0, label = "orig row 2")
  expect_manual_row_approx(list1, "^\\s*3\\.\\s+", c(1, 5, 11, 118, 1), tol = 0, label = "orig row 3")
  expect_manual_row_approx(list1, "^\\s*4\\.\\s+", c(2, 0, 2, 120, 0), tol = 0, label = "orig row 4")
  expect_manual_row_approx(list1, "^\\s*5\\.\\s+", c(2, 3, 11, 111, 1), tol = 0, label = "orig row 5")
  expect_manual_row_approx(list1, "^\\s*6\\.\\s+", c(3, 0, 2, 108, 1), tol = 0, label = "orig row 6")
  expect_manual_row_approx(list1, "^\\s*7\\.\\s+", c(3, 2, 4, 105, 0), tol = 0, label = "orig row 7")
  expect_manual_row_approx(list1, "^\\s*8\\.\\s+", c(3, 4, 7, 113, 1), tol = 0, label = "orig row 8")
  expect_manual_row_approx(list1, "^\\s*9\\.\\s+", c(4, 0, 2, 98, 0), tol = 0, label = "orig row 9")
  expect_manual_row_approx(list1, "^\\s*10\\.\\s+", c(4, 3, 4, 101, 1), tol = 0, label = "orig row 10")
  expect_manual_row_approx(list1, "^\\s*11\\.\\s+", c(4, 5, 6, 106, 0), tol = 0, label = "orig row 11")
  expect_manual_row_approx(list1, "^\\s*12\\.\\s+", c(4, 6, 11, 104, 1), tol = 0, label = "orig row 12")

  stset_sec <- manual_section(res, "STSET_BEGIN", "LIST2_BEGIN")
  expect_manual_output_match(stset_sec, "\\b12\\s+total observations")
  expect_manual_output_match(stset_sec, "\\b0\\s+exclusions")
  expect_manual_output_match(stset_sec, "\\b12\\s+observations remaining, representing")
  expect_manual_output_match(stset_sec, "\\b4\\s+subjects")
  expect_manual_output_match(stset_sec, "\\b6\\s+failures in multiple-failure-per-subject data")
  expect_manual_output_match(stset_sec, "\\b36\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(stset_sec, "At risk from t\\s*=", 0, tol = 0, label = "stset at risk")
  expect_manual_row_approx(stset_sec, "Earliest observed entry t\\s*=", 0, tol = 0, label = "stset earliest entry")
  expect_manual_row_approx(stset_sec, "Last observed exit t\\s*=", 11, tol = 0, label = "stset last exit")

  list2 <- manual_section(res, "LIST2_BEGIN", "STBASE_BEGIN")
  expect_manual_row_approx(list2, "^\\s*1\\.\\s+", c(1, 0, 2, 114, 0, 1, 0, 2, 0), tol = 0, label = "st row 1")
  expect_manual_row_approx(list2, "^\\s*12\\.\\s+", c(4, 6, 11, 104, 1, 1, 1, 11, 6), tol = 0, label = "st row 12")

  stbase_sec <- manual_section(res, "STBASE_BEGIN", "LIST3_BEGIN")
  expect_manual_output_match(stbase_sec, "Converting multiple-record data to baseline data")
  expect_manual_output_match(stbase_sec, "1\\.\\s+There were gaps\\.")
  expect_manual_output_match(stbase_sec, "2\\.\\s+There were multiple failures or reentries after failures\\.")
  expect_manual_output_match(stbase_sec, "3\\.\\s+Baseline data have multiple records per ID \\(id\\)\\.")
  expect_manual_output_match(stbase_sec, "4\\.\\s+All records have covariate values at baseline\\.")

  list3 <- manual_section(res, "LIST3_BEGIN")
  expect_manual_row_approx(list3, "^\\s*1\\.\\s+", c(1, 0, 2, 114, 0, 1, 0, 2, 0), tol = 0, label = "base row 1")
  expect_manual_row_approx(list3, "^\\s*2\\.\\s+", c(1, 3, 11, 114, 1, 1, 1, 11, 3), tol = 0, label = "base row 2")
  expect_manual_row_approx(list3, "^\\s*3\\.\\s+", c(2, 0, 2, 120, 0, 1, 0, 2, 0), tol = 0, label = "base row 3")
  expect_manual_row_approx(list3, "^\\s*4\\.\\s+", c(2, 3, 11, 120, 1, 1, 1, 11, 3), tol = 0, label = "base row 4")
  expect_manual_row_approx(list3, "^\\s*5\\.\\s+", c(3, 0, 2, 108, 1, 1, 1, 2, 0), tol = 0, label = "base row 5")
  expect_manual_row_approx(list3, "^\\s*6\\.\\s+", c(3, 2, 7, 108, 1, 1, 1, 7, 2), tol = 0, label = "base row 6")
  expect_manual_row_approx(list3, "^\\s*7\\.\\s+", c(4, 0, 2, 98, 0, 1, 0, 2, 0), tol = 0, label = "base row 7")
  expect_manual_row_approx(list3, "^\\s*8\\.\\s+", c(4, 3, 4, 98, 1, 1, 1, 4, 3), tol = 0, label = "base row 8")
  expect_manual_row_approx(list3, "^\\s*9\\.\\s+", c(4, 5, 11, 98, 1, 1, 1, 11, 5), tol = 0, label = "base row 9")
})

test_that("ST manual 011 stbase: stbasexmpl2.dta stbase, at(5) matches manual", {
  res <- run_manual_example(
    c(
      'use "stbasexmpl2.dta", clear',
      'display "LIST1_BEGIN"',
      'list, sepby(id)',
      'display "STSET_BEGIN"',
      'stset time, id(id) fail(death) time0(time0)',
      'display "LIST2_BEGIN"',
      'list, sepby(id)',
      'display "STBASE_BEGIN"',
      'stbase, at(5) replace',
      'display "LIST3_BEGIN"',
      'list'
    ),
    data = "stbasexmpl2"
  )

  expect_identical(res$status, 0L, info = res$output)

  list1 <- manual_section(res, "LIST1_BEGIN", "STSET_BEGIN")
  expect_manual_row_approx(list1, "^\\s*1\\.\\s+", c(1, 0, 2, 114, 0), tol = 0, label = "orig row 1")
  expect_manual_row_approx(list1, "^\\s*2\\.\\s+", c(1, 2, 8, 110, 0), tol = 0, label = "orig row 2")
  expect_manual_row_approx(list1, "^\\s*3\\.\\s+", c(1, 8, 11, 118, 1), tol = 0, label = "orig row 3")
  expect_manual_row_approx(list1, "^\\s*4\\.\\s+", c(2, 0, 1, 120, 0), tol = 0, label = "orig row 4")
  expect_manual_row_approx(list1, "^\\s*5\\.\\s+", c(2, 1, 3, 111, 0), tol = 0, label = "orig row 5")
  expect_manual_row_approx(list1, "^\\s*6\\.\\s+", c(2, 3, 8, 108, 0), tol = 0, label = "orig row 6")
  expect_manual_row_approx(list1, "^\\s*7\\.\\s+", c(2, 8, 10, 98, 1), tol = 0, label = "orig row 7")

  stset_sec <- manual_section(res, "STSET_BEGIN", "LIST2_BEGIN")
  expect_manual_output_match(stset_sec, "\\b7\\s+total observations")
  expect_manual_output_match(stset_sec, "\\b0\\s+exclusions")
  expect_manual_output_match(stset_sec, "\\b7\\s+observations remaining, representing")
  expect_manual_output_match(stset_sec, "\\b2\\s+subjects")
  expect_manual_output_match(stset_sec, "\\b2\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(stset_sec, "\\b21\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(stset_sec, "At risk from t\\s*=", 0, tol = 0, label = "stset at risk")
  expect_manual_row_approx(stset_sec, "Earliest observed entry t\\s*=", 0, tol = 0, label = "stset earliest entry")
  expect_manual_row_approx(stset_sec, "Last observed exit t\\s*=", 11, tol = 0, label = "stset last exit")

  list2 <- manual_section(res, "LIST2_BEGIN", "STBASE_BEGIN")
  expect_manual_row_approx(list2, "^\\s*1\\.\\s+", c(1, 0, 2, 114, 0, 1, 0, 2, 0), tol = 0, label = "st row 1")
  expect_manual_row_approx(list2, "^\\s*7\\.\\s+", c(2, 8, 10, 98, 1, 1, 1, 10, 8), tol = 0, label = "st row 7")

  stbase_sec <- manual_section(res, "STBASE_BEGIN", "LIST3_BEGIN")
  expect_manual_output_match(stbase_sec, "Converting multiple-record data to cross-sectional data")
  expect_manual_output_match(stbase_sec, "recording each subject status at time 5")
  expect_manual_row_approx(stbase_sec, "^\\s*time0\\s+", c(2, 0, 0, 0, 0), tol = 0, label = "sum time0")
  expect_manual_row_approx(stbase_sec, "^\\s*gap\\s+", c(2, 0, 0, 0, 0), tol = 0, label = "sum gap")
  expect_manual_row_approx(stbase_sec, "^\\s*time\\s+", c(2, 5, 0, 5, 5), tol = 0, label = "sum time")
  expect_manual_row_approx(stbase_sec, "^\\s*death\\s+", c(2, 0, 0, 0, 0), tol = 0, label = "sum death")

  list3 <- manual_section(res, "LIST3_BEGIN")
  expect_manual_row_approx(list3, "^\\s*1\\.\\s+", c(1, 114, 0, 5, 0, 0), tol = 0, label = "xs row 1")
  expect_manual_row_approx(list3, "^\\s*2\\.\\s+", c(2, 120, 0, 5, 0, 0), tol = 0, label = "xs row 2")
})
