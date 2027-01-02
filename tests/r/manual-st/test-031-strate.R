# Stata 19 Survival Analysis Reference Manual — strate
# https://www.stata.com/manuals/ststrate.pdf
#
# Worked examples:
# - Example 1: Tabulation and graph of age-specific failure rates (diet.dta)
# - Example 2: Merge with smrchd.dta and tabulation of SMRs (diet.dta, smrchd.dta)

test_that("ST manual 031 strate: Examples 1 and 2 diet.dta and smrchd.dta match manual", {
  res <- run_manual_example(
    c(
      'use "diet.dta", clear',
      'stset dox, origin(time dob) enter(time doe) id(id) scale(365.25) fail(fail==1 3 13)',
      'display "SPLIT_BEGIN"',
      'stsplit ageband, at(40(10)70) after(time=dob) trim',
      'display "EX1_BEGIN"',
      'strate ageband, per(1000) graph',
      'graph export "ex1_strate_ageband.svg", replace',
      'display "MERGE_BEGIN"',
      'sort ageband',
      'merge m:1 ageband using "smrchd.dta"',
      'display "EX2_BEGIN"',
      'strate ageband, per(1000) smr(rate)'
    ),
    data = c("diet", "smrchd")
  )

  expect_identical(res$status, 0L, info = res$output)

  sp <- manual_section(res, "SPLIT_BEGIN", "EX1_BEGIN")
  expect_manual_output_match(sp, "26 observations trimmed because of lower bound")
  expect_manual_output_match(sp, "418 observations \\(episodes\\) created")

  ex1 <- manual_section(res, "EX1_BEGIN", "MERGE_BEGIN")
  expect_manual_output_match(ex1, "Estimated failure rates")
  expect_manual_row_approx(ex1, "Number of records\\s*=", 729, tol = 0, label = "ex1 records")
  expect_manual_row_approx(ex1, "^\\s*40\\s+", c(6, 0.9070, 6.6152, 2.9719, 14.7246), tol = 1e-3, label = "ex1 age 40")
  expect_manual_row_approx(ex1, "^\\s*50\\s+", c(18, 2.1070, 8.5428, 5.3823, 13.5591), tol = 1e-3, label = "ex1 age 50")
  expect_manual_row_approx(ex1, "^\\s*60\\s+", c(22, 1.4933, 14.7325, 9.7007, 22.3746), tol = 1e-3, label = "ex1 age 60")

  mg <- manual_section(res, "MERGE_BEGIN", "EX2_BEGIN")
  expect_manual_row_approx(mg, "^\\s*Not matched\\s+", 26, tol = 0, label = "merge not matched")
  expect_manual_row_approx(mg, "^\\s*from master\\s+", 26, tol = 0, label = "merge master")
  expect_manual_row_approx(mg, "^\\s*from using\\s+", 0, tol = 0, label = "merge using")
  expect_manual_row_approx(mg, "^\\s*Matched\\s+", 729, tol = 0, label = "merge matched")

  ex2 <- manual_section(res, "EX2_BEGIN")
  expect_manual_output_match(ex2, "Estimated standardized mortality rates")
  expect_manual_output_match(ex2, "Reference-rate variable:\\s*rate")
  expect_manual_row_approx(ex2, "Number of records\\s*=", 729, tol = 0, label = "ex2 records")
  expect_manual_row_approx(ex2, "^\\s*40\\s+", c(6, 5.62, 1.0670, 0.4793, 2.3749), tol = 1e-2, label = "ex2 age 40")
  expect_manual_row_approx(ex2, "^\\s*50\\s+", c(18, 18.75, 0.9599, 0.6048, 1.5235), tol = 1e-2, label = "ex2 age 50")
  expect_manual_row_approx(ex2, "^\\s*60\\s+", c(22, 22.85, 0.9629, 0.6340, 1.4624), tol = 1e-2, label = "ex2 age 60")

  expect_manual_plot_saved(res, "ex1_strate_ageband.svg")
})
