# Stata 19 Survival Analysis Reference Manual — ctset
# https://www.stata.com/manuals/stctset.pdf
#
# Worked examples:
# - Example 1: Simple ct data (ctset1.dta, ctset2.dta)
# - Example 2: ct data with censoring (ctset3.dta)
# - Note: Example 3 (delayed entry) in the manual shows only an illustrative
#   partial table with ellipses and no named dataset; it is not reproduced here.

test_that("ST manual 002 ctset: Example 1 simple ct data (ctset1.dta and ctset2.dta)", {
  res <- run_manual_example(
    c(
      'display "EX1A_LIST_BEGIN"',
      'use "ctset1.dta", clear',
      'list, sep(0)',
      'display "EX1A_CTSET_BEGIN"',
      'ctset failtime fail',
      'display "EX1B_LIST_BEGIN"',
      'use "ctset2.dta", clear',
      'list, sepby(bearings)',
      'display "EX1B_CTSET_BEGIN"',
      'ctset failtime fail, by(bearings)'
    ),
    data = c("ctset1", "ctset2")
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1a_list <- manual_section(res, "EX1A_LIST_BEGIN", "EX1A_CTSET_BEGIN")
  expect_manual_row_approx(ex1a_list, "^\\s*1\\.\\s+", c(22, 1), tol = 0, label = "ctset1 row 1")
  expect_manual_row_approx(ex1a_list, "^\\s*2\\.\\s+", c(30, 1), tol = 0, label = "ctset1 row 2")
  expect_manual_row_approx(ex1a_list, "^\\s*3\\.\\s+", c(40, 2), tol = 0, label = "ctset1 row 3")
  expect_manual_row_approx(ex1a_list, "^\\s*4\\.\\s+", c(52, 1), tol = 0, label = "ctset1 row 4")
  expect_manual_row_approx(ex1a_list, "^\\s*5\\.\\s+", c(54, 4), tol = 0, label = "ctset1 row 5")
  expect_manual_row_approx(ex1a_list, "^\\s*6\\.\\s+", c(55, 2), tol = 0, label = "ctset1 row 6")
  expect_manual_row_approx(ex1a_list, "^\\s*7\\.\\s+", c(85, 7), tol = 0, label = "ctset1 row 7")
  expect_manual_row_approx(ex1a_list, "^\\s*8\\.\\s+", c(97, 1), tol = 0, label = "ctset1 row 8")
  expect_manual_row_approx(ex1a_list, "^\\s*9\\.\\s+", c(100, 3), tol = 0, label = "ctset1 row 9")
  expect_manual_row_approx(ex1a_list, "^\\s*10\\.\\s+", c(122, 2), tol = 0, label = "ctset1 row 10")
  expect_manual_row_approx(ex1a_list, "^\\s*11\\.\\s+", c(140, 1), tol = 0, label = "ctset1 row 11")

  ex1a <- manual_section(res, "EX1A_CTSET_BEGIN", "EX1B_LIST_BEGIN")
  expect_manual_output_match(ex1a, "Count-time data settings")
  expect_manual_output_match(ex1a, "Time:\\s+failtime")
  expect_manual_output_match(ex1a, "Failures:\\s+fail")
  expect_manual_output_match(ex1a, "Number lost:\\s+<none>")
  expect_manual_output_match(ex1a, "Number entered:\\s+All enter at time 0")

  ex1b_list <- manual_section(res, "EX1B_LIST_BEGIN", "EX1B_CTSET_BEGIN")
  expect_manual_row_approx(ex1b_list, "^\\s*1\\.\\s+Old-style\\s+", c(22, 1), tol = 0, label = "ctset2 row 1")
  expect_manual_row_approx(ex1b_list, "^\\s*2\\.\\s+Old-style\\s+", c(40, 2), tol = 0, label = "ctset2 row 2")
  expect_manual_row_approx(ex1b_list, "^\\s*3\\.\\s+Old-style\\s+", c(54, 1), tol = 0, label = "ctset2 row 3")
  expect_manual_row_approx(ex1b_list, "^\\s*4\\.\\s+Old-style\\s+", c(84, 2), tol = 0, label = "ctset2 row 4")
  expect_manual_row_approx(ex1b_list, "^\\s*5\\.\\s+Old-style\\s+", c(97, 2), tol = 0, label = "ctset2 row 5")
  expect_manual_row_approx(ex1b_list, "^\\s*6\\.\\s+Old-style\\s+", c(100, 1), tol = 0, label = "ctset2 row 6")
  expect_manual_row_approx(ex1b_list, "^\\s*7\\.\\s+New-style\\s+", c(30, 1), tol = 0, label = "ctset2 row 7")
  expect_manual_row_approx(ex1b_list, "^\\s*8\\.\\s+New-style\\s+", c(52, 1), tol = 0, label = "ctset2 row 8")
  expect_manual_row_approx(ex1b_list, "^\\s*9\\.\\s+New-style\\s+", c(55, 1), tol = 0, label = "ctset2 row 9")
  expect_manual_row_approx(ex1b_list, "^\\s*10\\.\\s+New-style\\s+", c(100, 3), tol = 0, label = "ctset2 row 10")
  expect_manual_row_approx(ex1b_list, "^\\s*11\\.\\s+New-style\\s+", c(122, 2), tol = 0, label = "ctset2 row 11")
  expect_manual_row_approx(ex1b_list, "^\\s*12\\.\\s+New-style\\s+", c(140, 1), tol = 0, label = "ctset2 row 12")

  ex1b <- manual_section(res, "EX1B_CTSET_BEGIN")
  expect_manual_output_match(ex1b, "Count-time data settings")
  expect_manual_output_match(ex1b, "Time:\\s+failtime")
  expect_manual_output_match(ex1b, "Failures:\\s+fail")
  expect_manual_output_match(ex1b, "Number lost:\\s+<none>")
  expect_manual_output_match(ex1b, "Number entered:\\s+All enter at time 0")
  expect_manual_output_match(ex1b, "Group variable:\\s+bearings")
})

test_that("ST manual 002 ctset: Example 2 ct data with censoring (ctset3.dta)", {
  res <- run_manual_example(
    c(
      'use "ctset3.dta", clear',
      'display "EX2_LIST_BEGIN"',
      'list',
      'display "EX2_CTSET_BEGIN"',
      'ctset failtime fail censored, by(bearings)'
    ),
    data = "ctset3"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex2_list <- manual_section(res, "EX2_LIST_BEGIN", "EX2_CTSET_BEGIN")
  expect_manual_row_approx(ex2_list, "^\\s*1\\.\\s+Old-style\\s+", c(22, 1, 0), tol = 0, label = "ctset3 row 1")
  expect_manual_row_approx(ex2_list, "^\\s*2\\.\\s+Old-style\\s+", c(40, 2, 0), tol = 0, label = "ctset3 row 2")
  expect_manual_row_approx(ex2_list, "^\\s*3\\.\\s+Old-style\\s+", c(54, 1, 0), tol = 0, label = "ctset3 row 3")
  expect_manual_row_approx(ex2_list, "^\\s*4\\.\\s+Old-style\\s+", c(84, 2, 0), tol = 0, label = "ctset3 row 4")
  # Printed verbatim in Stata 19 [ST] ctset p. 4 as "5. New-style 97 2 0"
  expect_manual_row_approx(ex2_list, "^\\s*5\\.\\s+New-style\\s+", c(97, 2, 0), tol = 0, label = "ctset3 row 5")
  expect_manual_row_approx(ex2_list, "^\\s*6\\.\\s+Old-style\\s+", c(100, 1, 0), tol = 0, label = "ctset3 row 6")
  expect_manual_row_approx(ex2_list, "^\\s*7\\.\\s+Old-style\\s+", c(150, 0, 2), tol = 0, label = "ctset3 row 7")
  expect_manual_row_approx(ex2_list, "^\\s*8\\.\\s+New-style\\s+", c(30, 1, 0), tol = 0, label = "ctset3 row 8")
  expect_manual_row_approx(ex2_list, "^\\s*9\\.\\s+New-style\\s+", c(52, 1, 0), tol = 0, label = "ctset3 row 9")
  expect_manual_row_approx(ex2_list, "^\\s*10\\.\\s+New-style\\s+", c(55, 1, 0), tol = 0, label = "ctset3 row 10")
  expect_manual_row_approx(ex2_list, "^\\s*11\\.\\s+New-style\\s+", c(122, 2, 0), tol = 0, label = "ctset3 row 11")
  expect_manual_row_approx(ex2_list, "^\\s*12\\.\\s+New-style\\s+", c(140, 1, 0), tol = 0, label = "ctset3 row 12")
  expect_manual_row_approx(ex2_list, "^\\s*13\\.\\s+New-style\\s+", c(150, 0, 3), tol = 0, label = "ctset3 row 13")

  ex2 <- manual_section(res, "EX2_CTSET_BEGIN")
  expect_manual_output_match(ex2, "Count-time data settings")
  expect_manual_output_match(ex2, "Time:\\s+failtime")
  expect_manual_output_match(ex2, "Failures:\\s+fail")
  expect_manual_output_match(ex2, "Number lost:\\s+censored")
  expect_manual_output_match(ex2, "Number entered:\\s+All enter at time 0")
  expect_manual_output_match(ex2, "Group variable:\\s+bearings")
})
