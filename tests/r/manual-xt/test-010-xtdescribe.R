# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtdescribe
# https://www.stata.com/manuals/xtxtdescribe.pdf
#
# Worked examples in `Remarks and examples`:
#   - Example 1: `nlswork.dta`, `xtdescribe` (default patterns(9), width(100))
#   - Example 2: `xtdesxmpl.dta`, `xtdescribe, width(16)` (multi-period columns)
#
# Note: `xtdescribe` has no `Stored results` section in the Stata 19 manual.

test_that("xtdescribe: Example 1 participation pattern for nlswork", {
  code <- c(
    'use "nlswork.dta", clear',
    'display "EX1_START"',
    "xtdescribe",
    'display "EX1_END"'
  )

  res <- run_manual_example(code, data = "nlswork")
  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "EX1_START", "EX1_END")
  expect_manual_output_match(sec, "idcode:\\s+1,\\s*2,\\s*\\.\\.\\.,\\s*5159")
  expect_manual_row_approx(sec, ".*\\bn\\s*=\\s*", 4711, tol = 0, label = "ex1 n")
  expect_manual_output_match(sec, "year:\\s+68,\\s*69,\\s*\\.\\.\\.,\\s*88")
  expect_manual_row_approx(sec, ".*\\bT\\s*=\\s*", 15, tol = 0, label = "ex1 T")
  expect_manual_output_match(sec, "Delta\\(year\\)\\s*=\\s*1 unit")
  expect_manual_output_match(sec, "Span\\(year\\)\\s*=\\s*21 periods")
  expect_manual_output_match(sec, "\\(idcode\\*year uniquely identifies each observation\\)")
  expect_manual_output_match(sec, "Distribution of T_i:\\s+min\\s+5%\\s+25%\\s+50%\\s+75%\\s+95%\\s+max")
  expect_manual_row_approx(sec, "^\\s*(?=1\\s+1\\s+3\\s)", c(1, 1, 3, 5, 9, 13, 15), tol = 0, label = "ex1 T_i quantiles")

  # All 9 reported patterns (order of tied 54-count patterns is not fixed)
  expect_manual_output_match(sec, "^\\s*136\\s+2\\.89\\s+2\\.89\\s+1\\.{20}\\s*$")
  expect_manual_output_match(sec, "^\\s*114\\s+2\\.42\\s+5\\.31\\s+\\.{20}1\\s*$")
  expect_manual_output_match(sec, "^\\s*89\\s+1\\.89\\s+7\\.20\\s+\\.{17}1\\.11\\s*$")
  expect_manual_output_match(sec, "^\\s*87\\s+1\\.85\\s+9\\.04\\s+\\.{19}11\\s*$")
  expect_manual_output_match(sec, "^\\s*86\\s+1\\.83\\s+10\\.87\\s+111111\\.1\\.11\\.1\\.11\\.1\\.11\\s*$")
  expect_manual_output_match(sec, "^\\s*61\\s+1\\.29\\s+12\\.16\\s+\\.{14}11\\.1\\.11\\s*$")
  expect_manual_output_match(sec, "^\\s*56\\s+1\\.19\\s+13\\.35\\s+11\\.{19}\\s*$")
  expect_manual_output_match(sec, "^\\s*54\\s+1\\.15\\s+(?:14\\.50|15\\.64)\\s+\\.{15}1\\.1\\.11\\s*$")
  expect_manual_output_match(sec, "^\\s*54\\s+1\\.15\\s+(?:14\\.50|15\\.64)\\s+\\.{7}1\\.11\\.1\\.11\\.1\\.11\\s*$")
  expect_manual_output_match(sec, "^\\s*3974\\s+84\\.36\\s+100\\.00\\s+\\(other patterns\\)\\s*$")
  expect_manual_output_match(sec, "^\\s*4711\\s+100\\.00\\s+XXXXXX\\.X\\.XX\\.X\\.XX\\.X\\.XX\\s*$")
})

test_that("xtdescribe: Example 2 width(16) compressed pattern for xtdesxmpl", {
  code <- c(
    'use "xtdesxmpl.dta", clear',
    'display "EX2_START"',
    "xtdescribe, width(16)",
    'display "EX2_END"'
  )

  res <- run_manual_example(code, data = "xtdesxmpl")
  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "EX2_START", "EX2_END")
  expect_manual_output_match(sec, "patient:\\s+1,\\s*2,\\s*\\.\\.\\.,\\s*30")
  expect_manual_row_approx(sec, ".*\\bn\\s*=\\s*", 30, tol = 0, label = "ex2 n")
  expect_manual_output_match(sec, "time:\\s+09mar2007 16:00:00,\\s*09mar2007 17:00:00,\\s*\\.\\.\\.,")
  expect_manual_output_match(sec, "10mar2007 23:00:00")
  expect_manual_row_approx(sec, ".*\\bT\\s*=\\s*", 32, tol = 0, label = "ex2 T")
  expect_manual_output_match(sec, "Delta\\(time\\)\\s*=\\s*1 hour")
  expect_manual_output_match(sec, "Span\\(time\\)\\s*=\\s*32 periods")
  expect_manual_output_match(sec, "\\(patient\\*time uniquely identifies each observation\\)")
  expect_manual_row_approx(sec, "^\\s*(?=30\\s+30\\s+31\\s)", c(30, 30, 31, 32, 32, 32, 32), tol = 0, label = "ex2 T_i quantiles")
  expect_manual_output_match(sec, "Freq\\.\\s+Percent\\s+Cum\\.\\s+Pattern\\*")
  expect_manual_output_match(sec, "^\\s*21\\s+70\\.00\\s+70\\.00\\s+2222222222222222\\s*$")
  expect_manual_output_match(sec, "^\\s*4\\s+13\\.33\\s+83\\.33\\s+1222222222222222\\s*$")
  expect_manual_output_match(sec, "^\\s*3\\s+10\\.00\\s+93\\.33\\s+222222222222222\\.\\s*$")
  expect_manual_output_match(sec, "^\\s*2\\s+6\\.67\\s+100\\.00\\s+\\.222222222222222\\s*$")
  expect_manual_output_match(sec, "^\\s*30\\s+100\\.00\\s+XXXXXXXXXXXXXXXX\\s*$")
  expect_manual_output_match(sec, "\\*Each column represents 2 periods\\.")
})
