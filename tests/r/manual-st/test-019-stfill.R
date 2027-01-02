# Stata 19 Survival Analysis Reference Manual — stfill
# https://www.stata.com/manuals/ststfill.pdf
#
# Worked examples:
# - Example 1: Repairing missing/changing sex (baseline) and bp (forward) (mrecord.dta)
# - Example 2: Creating baseline covariate bp0 alongside time-varying bp (mrecord.dta)

test_that("ST manual 019 stfill: Examples 1 and 2 on mrecord.dta match manual", {
  res <- run_manual_example(
    c(
      'use "mrecord.dta", clear',
      'display "EX1_SEX_BEFORE"',
      'stvary sex',
      'display "EX1_SEX_FILL"',
      'stfill sex, baseline',
      'display "EX1_SEX_AFTER"',
      'stvary sex',
      'display "EX1_BP_BEFORE"',
      'stvary bp',
      'display "EX1_BP_FILL"',
      'stfill bp, forward noshow',
      'display "EX1_BP_AFTER"',
      'stvary bp, noshow',
      'display "EX2_BEGIN"',
      'stset, noshow',
      'gen bp0 = bp',
      'stfill bp0, baseline',
      'display "EX2_STVARY"',
      'stvary bp bp0'
    ),
    data = "mrecord"
  )

  expect_identical(res$status, 0L, info = res$output)

  s0 <- manual_section(res, "EX1_SEX_BEFORE", "EX1_SEX_FILL")
  expect_manual_output_match(s0, "Failure _d:\\s+myopic")
  expect_manual_output_match(s0, "Analysis time _t:\\s+t")
  expect_manual_output_match(s0, "ID variable:\\s+id")
  expect_manual_row_approx(s0, "^\\s*sex\\s+", c(131, 1, 22, 0, 110), tol = 0, label = "sex before")

  sf <- manual_section(res, "EX1_SEX_FILL", "EX1_SEX_AFTER")
  expect_manual_output_match(sf, "Replacing all values with value at earliest observed time:")
  expect_manual_output_match(sf, "sex:\\s+221 real changes made")

  s1 <- manual_section(res, "EX1_SEX_AFTER", "EX1_BP_BEFORE")
  expect_manual_row_approx(s1, "^\\s*sex\\s+", c(132, 0, 132, 0, 0), tol = 0, label = "sex after")

  b0 <- manual_section(res, "EX1_BP_BEFORE", "EX1_BP_FILL")
  expect_manual_row_approx(b0, "^\\s*bp\\s+", c(18, 114, 9, 0, 123), tol = 0, label = "bp before")

  bf <- manual_section(res, "EX1_BP_FILL", "EX1_BP_AFTER")
  expect_manual_output_no_match(bf, "Failure _d:")
  expect_manual_output_match(bf, "Replacing missing values with previously observed values:")
  expect_manual_output_match(bf, "bp:\\s+263 real changes made")

  b1 <- manual_section(res, "EX1_BP_AFTER", "EX2_BEGIN")
  expect_manual_output_no_match(b1, "Failure _d:")
  expect_manual_row_approx(b1, "^\\s*bp\\s+", c(18, 114, 132, 0, 0), tol = 0, label = "bp after")

  e2f <- manual_section(res, "EX2_BEGIN", "EX2_STVARY")
  expect_manual_output_match(e2f, "Replacing all values with value at earliest observed time:")
  expect_manual_output_match(e2f, "bp0:\\s+406 real changes made")

  e2v <- manual_section(res, "EX2_STVARY")
  expect_manual_row_approx(e2v, "^\\s*bp\\s+", c(18, 114, 132, 0, 0), tol = 0, label = "ex2 bp")
  expect_manual_row_approx(e2v, "^\\s*bp0\\s+", c(132, 0, 132, 0, 0), tol = 0, label = "ex2 bp0")
})
