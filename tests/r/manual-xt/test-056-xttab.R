# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xttab
# https://www.stata.com/manuals/xtxttab.pdf
#
# Worked examples in `Remarks and examples` (dataset: `nlswork.dta`):
#   - Example 1a: `xttab msp` + r(n_panels), r(results)
#   - Example 1b: `xttab race` (value-labeled, time-invariant: 100% within) + r(n_panels), r(results)
#   - Example 2a: `xttrans msp` + r(n_trans), r(n_rows), r(n_cols)
#   - Example 2b: `xttrans msp, freq` + r(n_trans), r(n_rows), r(n_cols)
#   - Technical note: `fillin idcode year` followed by `xttrans msp`

test_that("xttab: Example 1 xttab msp and xttab race on nlswork", {
  code <- c(
    'use "nlswork.dta", clear',
    'display "MSP_START"',
    "xttab msp",
    'display "MSP_END"',
    'display "MSP_NP=" r(n_panels)',
    "matrix RM = r(results)",
    'display "MSP_R1C1=" RM[1,1]',
    'display "MSP_R1C2=" RM[1,2]',
    'display "MSP_R1C3=" RM[1,3]',
    'display "MSP_R1C4=" RM[1,4]',
    'display "MSP_R1C5=" RM[1,5]',
    'display "MSP_R2C1=" RM[2,1]',
    'display "MSP_R2C2=" RM[2,2]',
    'display "MSP_R2C3=" RM[2,3]',
    'display "MSP_R2C4=" RM[2,4]',
    'display "MSP_R2C5=" RM[2,5]',
    'display "RACE_START"',
    "xttab race",
    'display "RACE_END"',
    'display "RACE_NP=" r(n_panels)',
    "matrix RR = r(results)",
    'display "RACE_R1C1=" RR[1,1]',
    'display "RACE_R1C3=" RR[1,3]',
    'display "RACE_R1C5=" RR[1,5]',
    'display "RACE_R2C1=" RR[2,1]',
    'display "RACE_R2C3=" RR[2,3]',
    'display "RACE_R2C5=" RR[2,5]',
    'display "RACE_R3C1=" RR[3,1]',
    'display "RACE_R3C3=" RR[3,3]',
    'display "RACE_R3C5=" RR[3,5]'
  )

  res <- run_manual_example(code, data = "nlswork")
  expect_identical(res$status, 0L, info = res$output)

  sec_msp <- manual_section(res, "MSP_START", "MSP_END")
  expect_manual_output_match(sec_msp, "Overall\\s+Between\\s+Within")
  expect_manual_row_approx(sec_msp, "^\\s*0\\s+(?:[|│]\\s*)?",     c(11324, 39.71, 3113, 66.08, 62.69), tol = 1e-2, label = "msp 0")
  expect_manual_row_approx(sec_msp, "^\\s*1\\s+(?:[|│]\\s*)?",     c(17194, 60.29, 3643, 77.33, 75.75), tol = 1e-2, label = "msp 1")
  expect_manual_row_approx(sec_msp, "^\\s*Total\\s+(?:[|│]\\s*)?", c(28518, 100.00, 6756, 143.41, 69.73), tol = 1e-2, label = "msp Total")
  expect_manual_output_match(sec_msp, "\\(n\\s*=\\s*4711\\)")

  expect_manual_num_approx(res, "MSP_NP", 4711, tol = 0)
  expect_manual_num_approx(res, "MSP_R1C1", 11324, tol = 0)
  expect_manual_num_approx(res, "MSP_R1C2", 39.71, tol = 1e-2)
  expect_manual_num_approx(res, "MSP_R1C3", 3113, tol = 0)
  expect_manual_num_approx(res, "MSP_R1C4", 66.08, tol = 1e-2)
  expect_manual_num_approx(res, "MSP_R1C5", 62.69, tol = 1e-2)
  expect_manual_num_approx(res, "MSP_R2C1", 17194, tol = 0)
  expect_manual_num_approx(res, "MSP_R2C2", 60.29, tol = 1e-2)
  expect_manual_num_approx(res, "MSP_R2C3", 3643, tol = 0)
  expect_manual_num_approx(res, "MSP_R2C4", 77.33, tol = 1e-2)
  expect_manual_num_approx(res, "MSP_R2C5", 75.75, tol = 1e-2)

  sec_race <- manual_section(res, "RACE_START", "RACE_END")
  expect_manual_row_approx(sec_race, "^\\s*White\\s+(?:[|│]\\s*)?", c(20180, 70.72, 3329, 70.66, 100.00), tol = 1e-2, label = "race White")
  expect_manual_row_approx(sec_race, "^\\s*Black\\s+(?:[|│]\\s*)?", c(8051,  28.22, 1325, 28.13, 100.00), tol = 1e-2, label = "race Black")
  expect_manual_row_approx(sec_race, "^\\s*Other\\s+(?:[|│]\\s*)?", c(303,    1.06,   57,  1.21, 100.00), tol = 1e-2, label = "race Other")
  expect_manual_row_approx(sec_race, "^\\s*Total\\s+(?:[|│]\\s*)?", c(28534, 100.00, 4711, 100.00, 100.00), tol = 1e-2, label = "race Total")
  expect_manual_output_match(sec_race, "\\(n\\s*=\\s*4711\\)")

  expect_manual_num_approx(res, "RACE_NP", 4711, tol = 0)
  expect_manual_num_approx(res, "RACE_R1C1", 20180, tol = 0)
  expect_manual_num_approx(res, "RACE_R1C3", 3329, tol = 0)
  expect_manual_num_approx(res, "RACE_R1C5", 100.00, tol = 1e-2)
  expect_manual_num_approx(res, "RACE_R2C1", 8051, tol = 0)
  expect_manual_num_approx(res, "RACE_R2C3", 1325, tol = 0)
  expect_manual_num_approx(res, "RACE_R2C5", 100.00, tol = 1e-2)
  expect_manual_num_approx(res, "RACE_R3C1", 303, tol = 0)
  expect_manual_num_approx(res, "RACE_R3C3", 57, tol = 0)
  expect_manual_num_approx(res, "RACE_R3C5", 100.00, tol = 1e-2)
})

test_that("xttab: Example 2 xttrans msp and xttrans msp, freq on nlswork", {
  code <- c(
    'use "nlswork.dta", clear',
    'display "TR1_START"',
    "xttrans msp",
    'display "TR1_END"',
    'display "TR1_N=" r(n_trans)',
    'display "TR1_R=" r(n_rows)',
    'display "TR1_C=" r(n_cols)',
    'display "TR2_START"',
    "xttrans msp, freq",
    'display "TR2_END"',
    'display "TR2_N=" r(n_trans)',
    'display "TR2_R=" r(n_rows)',
    'display "TR2_C=" r(n_cols)'
  )

  res <- run_manual_example(code, data = "nlswork")
  expect_identical(res$status, 0L, info = res$output)

  sec1 <- manual_section(res, "TR1_START", "TR1_END")
  expect_manual_row_approx(sec1, "^\\s*0\\s+(?:[|│]\\s*)?",     c(80.49, 19.51, 100.00), tol = 1e-2, label = "xttrans 0")
  expect_manual_row_approx(sec1, "^\\s*1\\s+(?:[|│]\\s*)?",     c(7.96,  92.04, 100.00), tol = 1e-2, label = "xttrans 1")
  expect_manual_row_approx(sec1, "^\\s*Total\\s+(?:[|│]\\s*)?", c(37.11, 62.89, 100.00), tol = 1e-2, label = "xttrans Total")
  expect_manual_num_approx(res, "TR1_N", 23796, tol = 0)
  expect_manual_num_approx(res, "TR1_R", 2, tol = 0)
  expect_manual_num_approx(res, "TR1_C", 2, tol = 0)

  sec2 <- manual_section(res, "TR2_START", "TR2_END")
  expect_manual_row_approx(sec2, "^\\s*0\\s+(?:[|│]\\s*)?",     c(7697, 1866, 9563),   tol = 0, label = "xttrans freq 0")
  expect_manual_text_match(sec2, "7,697\\s+1,866\\s+9,563\\s*\\n(?:\\s*[|│])?\\s*80\\.49\\s+19\\.51\\s+100\\.00")
  expect_manual_row_approx(sec2, "^\\s*1\\s+(?:[|│]\\s*)?",     c(1133, 13100, 14233), tol = 0, label = "xttrans freq 1")
  expect_manual_text_match(sec2, "1,133\\s+13,100\\s+14,233\\s*\\n(?:\\s*[|│])?\\s*7\\.96\\s+92\\.04\\s+100\\.00")
  expect_manual_row_approx(sec2, "^\\s*Total\\s+(?:[|│]\\s*)?", c(8830, 14966, 23796), tol = 0, label = "xttrans freq Total")
  expect_manual_text_match(sec2, "8,830\\s+14,966\\s+23,796\\s*\\n(?:\\s*[|│])?\\s*37\\.11\\s+62\\.89\\s+100\\.00")
  expect_manual_num_approx(res, "TR2_N", 23796, tol = 0)
  expect_manual_num_approx(res, "TR2_R", 2, tol = 0)
  expect_manual_num_approx(res, "TR2_C", 2, tol = 0)
})

test_that("xttab: Technical note fillin followed by xttrans msp", {
  # Output is omitted in the manual; verify rectangularization + xttrans runs cleanly.
  code <- c(
    'use "nlswork.dta", clear',
    "fillin idcode year",
    'display "FILL_START"',
    "xttrans msp",
    'display "FILL_END"',
    'display "FILL_R=" r(n_rows)',
    'display "FILL_C=" r(n_cols)',
    'display "FILL_N=" r(n_trans)'
  )

  res <- run_manual_example(code, data = "nlswork")
  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "FILL_START", "FILL_END")
  expect_manual_row_approx(sec, "^\\s*0\\s+(?:[|│]\\s*)?", c(100.00), tol = 100.0, label = "fillin xttrans row 0 present")
  expect_manual_output_match(sec, "^\\s*Total\\s+(?:[|│]\\s*)?.*100\\.00")
  expect_manual_num_approx(res, "FILL_R", 2, tol = 0)
  expect_manual_num_approx(res, "FILL_C", 2, tol = 0)
  expect_true(is.finite(manual_num(res, "FILL_N")) && manual_num(res, "FILL_N") > 0)
  expect_true(manual_num(res, "FILL_N") < 23796)
})
