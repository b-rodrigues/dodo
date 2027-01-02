# Stata 19 Structural Equation Modeling Reference Manual — Example 25
# https://www.stata.com/manuals/semexample25.pdf
#
# Creating summary statistics data from raw data (ssd build, auto2.dta)

test_that("SEM Example 25: ssd build single-group and multi-group", {
  res <- run_manual_example(
    c(
      'use "auto2.dta", clear',
      "keep price mpg weight displacement foreign",
      "replace weight = weight/1000",
      "replace price = price/1000",
      'label var weight "Weight (1000s lbs.)"',
      'label var price "Price ($1,000s)"',
      "generate gpm = 1/mpg",
      'label var gpm "Gallons per mile"',
      "order price mpg gpm",
      'save "auto_raw.dta", replace',
      "ssd build _all",
      'display "EX25_S1"',
      "ssd describe",
      'display "S1_N=" r(N)',
      'display "S1_K=" r(k)',
      "ssd list",
      "datasignature set",
      'save "auto_ss.dta", replace',
      "datasignature confirm",
      'use "auto2.dta", clear',
      "keep price mpg weight displacement foreign rep78",
      "drop if rep78 >= .",
      "replace weight = weight/1000",
      "replace price = price/1000",
      'label var weight "Weight (1000s lbs.)"',
      'label var price "Price ($1,000s)"',
      "generate gpm = 1/mpg",
      'label var gpm "Gallons per mile"',
      "order price mpg gpm",
      'save "auto_group_raw.dta", replace',
      "ssd build _all, group(rep78)",
      'display "EX25_S2"',
      "ssd describe",
      'display "S2_N=" r(N)',
      'display "S2_K=" r(k)',
      'display "S2_G=" r(G)',
      'display "S2_GV=" r(groupvar)',
      "ssd list"
    ),
    data = "auto2"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "S1_N", 74, tol = 0)
  expect_manual_num_approx(res, "S1_K", 6, tol = 0)
  s1 <- manual_section(res, "EX25_S1", "EX25_S2")
  expect_manual_output_match(s1, "6\\.165256[78]")
  expect_manual_output_match(s1, "8\\.69952[56][0-9]")
  expect_manual_output_match(s1, "33\\.472047")

  expect_manual_num_approx(res, "S2_N", 69, tol = 0)
  expect_manual_num_approx(res, "S2_K", 6, tol = 0)
  expect_manual_num_approx(res, "S2_G", 5, tol = 0)
  expect_equal(manual_tag(res, "S2_GV"), "rep78")
  s2 <- manual_section(res, "EX25_S2")
  expect_manual_output_match(s2, "Group variable: rep78 \\(5 groups\\)")
  expect_manual_output_match(s2, "Obs by group:\\s*2,\\s*8,\\s*30,\\s*18,\\s*11")
})
