# Stata 19 Multiple-Imputation Reference Manual — mi describe & mi query
# https://www.stata.com/manuals/mimidescribe.pdf

test_that("mi query and mi describe match Stata 19 output and stored results", {
  res <- run_manual_example(
    c(
      "drop _all",
      "set obs 10",
      "gen x = _n",
      "mi query",
      'display "NOTSET_STYLE=[" r(style) "]"',
      'use "miproto.dta", clear',
      "mi query",
      'display "Q_STYLE=" r(style)',
      'display "Q_M=" r(M)',
      'display "DES_START"',
      "mi describe",
      'display "DES_END"',
      'display "D_STYLE=" r(style)',
      'display "D_M=" r(M)',
      'display "D_N=" r(N)',
      'display "D_COMP=" r(N_complete)',
      'display "D_INC=" r(N_incomplete)',
      'display "D_IVARS=" r(ivars)',
      'display "D_PVARS=" r(pvars)',
      'display "D_RVARS=" r(rvars)',
      'display "D_0MISS=" r(0_miss_ivars)',
      'display "D_0HARD=" r(0_hard_ivars)',
      'display "DET_START"',
      "mi describe, detail",
      'display "DET_END"',
      'display "DET_1MISS=" r(1_miss_ivars)',
      'display "DET_2MISS=" r(2_miss_ivars)'
    ),
    data = "miproto"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "\\(data not mi set\\)")
  expect_identical(manual_tag(res, "NOTSET_STYLE"), "[]")
  expect_identical(manual_tag(res, "Q_STYLE"), "wide")
  expect_equal(manual_num(res, "Q_M"), 2)

  expect_identical(manual_tag(res, "D_STYLE"), "wide")
  expect_equal(manual_num(res, "D_M"), 2)
  expect_equal(manual_num(res, "D_N"), 2)
  expect_equal(manual_num(res, "D_COMP"), 1)
  expect_equal(manual_num(res, "D_INC"), 1)
  expect_identical(manual_tag(res, "D_IVARS"), "b")
  expect_identical(manual_tag(res, "D_PVARS"), "c")
  expect_identical(manual_tag(res, "D_RVARS"), "a")
  expect_identical(manual_tag(res, "D_0MISS"), "1")
  expect_identical(manual_tag(res, "D_0HARD"), "0")
  expect_identical(manual_tag(res, "DET_1MISS"), "0")
  expect_identical(manual_tag(res, "DET_2MISS"), "0")

  det <- manual_section(res, "DET_START", "DET_END")
  expect_manual_output_match(det, "b\\(1; 2\\*0\\)")
  expect_manual_output_match(det, "c\\(1; 2\\*0\\)")
})

test_that("mi describe distinguishes soft (.) and hard (.a) missings", {
  res <- run_manual_example(
    c(
      "drop _all",
      "input id y",
      "1 10",
      "2 .",
      "3 .a",
      "end",
      "mi set mlong",
      "mi register imputed y",
      "mi set M = 3",
      "mi describe",
      'display "COMP=" r(N_complete)',
      'display "INC=" r(N_incomplete)',
      'display "SOFT=" r(0_miss_ivars)',
      'display "HARD=" r(0_hard_ivars)'
    )
  )

  expect_identical(res$status, 0L, info = res$output)
  # Only row 2 (soft .) is incomplete; row 3 (.a) is hard missing and complete wrt imputation
  expect_equal(manual_num(res, "COMP"), 2)
  expect_equal(manual_num(res, "INC"), 1)
  expect_identical(manual_tag(res, "SOFT"), "1")
  expect_identical(manual_tag(res, "HARD"), "1")
  expect_manual_output_match(res, "y\\(1\\+1\\)")
})
