# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xt
# https://www.stata.com/manuals/xtxt.pdf
#
# Worked examples and dataset technical notes in `Remarks and examples`:
#   - Example 1: Balanced pulmonary function panel (inline data, 6 obs)
#   - Example 2: Unbalanced pulmonary function panel (inline data, 6 obs)
#   - Technical note: `nlswork.dta` describe, summarize, xtset, and _dta[iis]/_dta[tis]
#   - Technical note: Factor variables vs generated vars with `xtreg, fe` and `margins, dydx(age)`
#   - Technical note: `union.dta` describe, summarize, xtset, and _dta[iis]/_dta[tis]

test_that("xt: Example 1 balanced pulmonary function panel", {
  code <- c(
    "clear",
    "input pid yr_visit fev age sex height smokes",
    "1071 1991 1.21 25 1 69 0",
    "1071 1992 1.52 26 1 69 0",
    "1071 1993 1.32 28 1 68 0",
    "1072 1991 1.33 18 1 71 1",
    "1072 1992 1.18 20 1 71 1",
    "1072 1993 1.19 21 1 71 0",
    "end",
    'display "EX1_LIST_START"',
    "list in 1/6, separator(0) divider",
    'display "EX1_LIST_END"',
    'display "EX1_XTSET_START"',
    "xtset pid yr_visit",
    'display "EX1_XTSET_END"',
    'display "EX1_PVAR=" r(panelvar)',
    'display "EX1_TVAR=" r(timevar)',
    'display "EX1_BAL=" r(balanced)',
    'display "EX1_GAPS=" r(gaps)',
    'display "EX1_TMIN=" r(tmin)',
    'display "EX1_TMAX=" r(tmax)',
    'display "EX1_IIS=" "`_dta[iis]\'"',
    'display "EX1_TIS=" "`_dta[tis]\'"'
  )

  res <- run_manual_example(code)
  expect_identical(res$status, 0L, info = res$output)

  sec_list <- manual_section(res, "EX1_LIST_START", "EX1_LIST_END")
  expect_manual_output_match(sec_list, "pid\\s*[|│]?\\s*yr_visit\\s*[|│]?\\s*fev\\s*[|│]?\\s*age\\s*[|│]?\\s*sex\\s*[|│]?\\s*height\\s*[|│]?\\s*smokes")
  expect_manual_row_approx(sec_list, "^\\s*1\\.\\s+", c(1071, 1991, 1.21, 25, 1, 69, 0), tol = 1e-4, label = "ex1 obs 1")
  expect_manual_row_approx(sec_list, "^\\s*2\\.\\s+", c(1071, 1992, 1.52, 26, 1, 69, 0), tol = 1e-4, label = "ex1 obs 2")
  expect_manual_row_approx(sec_list, "^\\s*3\\.\\s+", c(1071, 1993, 1.32, 28, 1, 68, 0), tol = 1e-4, label = "ex1 obs 3")
  expect_manual_row_approx(sec_list, "^\\s*4\\.\\s+", c(1072, 1991, 1.33, 18, 1, 71, 1), tol = 1e-4, label = "ex1 obs 4")
  expect_manual_row_approx(sec_list, "^\\s*5\\.\\s+", c(1072, 1992, 1.18, 20, 1, 71, 1), tol = 1e-4, label = "ex1 obs 5")
  expect_manual_row_approx(sec_list, "^\\s*6\\.\\s+", c(1072, 1993, 1.19, 21, 1, 71, 0), tol = 1e-4, label = "ex1 obs 6")

  sec_xt <- manual_section(res, "EX1_XTSET_START", "EX1_XTSET_END")
  expect_manual_output_match(sec_xt, "Panel variable:\\s+pid\\s+\\(strongly balanced\\)")
  expect_manual_output_match(sec_xt, "Time variable:\\s+yr_visit,\\s+1991\\s+to\\s+1993")
  expect_manual_output_match(sec_xt, "Delta:\\s+1\\s+unit")

  expect_identical(manual_tag(res, "EX1_PVAR"), "pid")
  expect_identical(manual_tag(res, "EX1_TVAR"), "yr_visit")
  expect_identical(manual_tag(res, "EX1_BAL"), "strongly balanced")
  expect_manual_num_approx(res, "EX1_GAPS", 0, tol = 0)
  expect_manual_num_approx(res, "EX1_TMIN", 1991, tol = 0)
  expect_manual_num_approx(res, "EX1_TMAX", 1993, tol = 0)
  expect_identical(manual_tag(res, "EX1_IIS"), "pid")
  expect_identical(manual_tag(res, "EX1_TIS"), "yr_visit")
})

test_that("xt: Example 2 unbalanced pulmonary function panel", {
  code <- c(
    "clear",
    "input pid yr_visit fev age sex height smokes",
    "1071 1991 1.21 25 1 69 0",
    "1071 1992 1.52 26 1 69 0",
    "1071 1993 1.32 28 1 68 0",
    "1072 1991 1.33 18 1 71 1",
    "1072 1993 1.19 21 1 71 0",
    "1073 1991 1.47 24 0 64 0",
    "end",
    'display "EX2_LIST_START"',
    "list in 1/6, separator(0) divider",
    'display "EX2_LIST_END"',
    'display "EX2_XTSET_START"',
    "xtset pid yr_visit",
    'display "EX2_XTSET_END"',
    'display "EX2_PVAR=" r(panelvar)',
    'display "EX2_TVAR=" r(timevar)',
    'display "EX2_BAL=" r(balanced)',
    'display "EX2_GAPS=" r(gaps)',
    'display "EX2_TMIN=" r(tmin)',
    'display "EX2_TMAX=" r(tmax)'
  )

  res <- run_manual_example(code)
  expect_identical(res$status, 0L, info = res$output)

  sec_list <- manual_section(res, "EX2_LIST_START", "EX2_LIST_END")
  expect_manual_row_approx(sec_list, "^\\s*1\\.\\s+", c(1071, 1991, 1.21, 25, 1, 69, 0), tol = 1e-4, label = "ex2 obs 1")
  expect_manual_row_approx(sec_list, "^\\s*2\\.\\s+", c(1071, 1992, 1.52, 26, 1, 69, 0), tol = 1e-4, label = "ex2 obs 2")
  expect_manual_row_approx(sec_list, "^\\s*3\\.\\s+", c(1071, 1993, 1.32, 28, 1, 68, 0), tol = 1e-4, label = "ex2 obs 3")
  expect_manual_row_approx(sec_list, "^\\s*4\\.\\s+", c(1072, 1991, 1.33, 18, 1, 71, 1), tol = 1e-4, label = "ex2 obs 4")
  expect_manual_row_approx(sec_list, "^\\s*5\\.\\s+", c(1072, 1993, 1.19, 21, 1, 71, 0), tol = 1e-4, label = "ex2 obs 5")
  expect_manual_row_approx(sec_list, "^\\s*6\\.\\s+", c(1073, 1991, 1.47, 24, 0, 64, 0), tol = 1e-4, label = "ex2 obs 6")

  sec_xt <- manual_section(res, "EX2_XTSET_START", "EX2_XTSET_END")
  expect_manual_output_match(sec_xt, "Panel variable:\\s+pid\\s+\\(unbalanced\\)")
  expect_manual_output_match(sec_xt, "Time variable:\\s+yr_visit,\\s+1991\\s+to\\s+1993,\\s+but with gaps")
  expect_manual_output_match(sec_xt, "Delta:\\s+1\\s+unit")

  expect_identical(manual_tag(res, "EX2_PVAR"), "pid")
  expect_identical(manual_tag(res, "EX2_TVAR"), "yr_visit")
  expect_identical(manual_tag(res, "EX2_BAL"), "unbalanced")
  expect_manual_num_approx(res, "EX2_GAPS", 1, tol = 0)
  expect_manual_num_approx(res, "EX2_TMIN", 1991, tol = 0)
  expect_manual_num_approx(res, "EX2_TMAX", 1993, tol = 0)
})

test_that("xt: Technical note nlswork.dta describe, summarize, and xtset", {
  code <- c(
    'use "nlswork.dta", clear',
    'display "NLS_DESC_START"',
    "describe",
    'display "NLS_DESC_END"',
    'display "NLS_SUM_START"',
    "summarize",
    'display "NLS_SUM_END"',
    'display "NLS_XTSET_START"',
    "xtset idcode year",
    'display "NLS_XTSET_END"',
    'display "NLS_IIS=" "`_dta[iis]\'"',
    'display "NLS_TIS=" "`_dta[tis]\'"'
  )

  res <- run_manual_example(code, data = "nlswork")
  expect_identical(res$status, 0L, info = res$output)

  sec_desc <- manual_section(res, "NLS_DESC_START", "NLS_DESC_END")
  expect_manual_row_approx(sec_desc, ".*Observations:\\s+", 28534, tol = 0, label = "nlswork obs")
  expect_manual_row_approx(sec_desc, ".*Variables:\\s+", 21, tol = 0, label = "nlswork vars")
  expect_manual_output_match(sec_desc, "Sorted by:\\s+idcode\\s+year")

  sec_sum <- manual_section(res, "NLS_SUM_START", "NLS_SUM_END")
  expect_manual_row_approx(sec_sum, "^\\s*idcode\\s+(?:[|│]\\s*)?",   c(28534, 2601.284, 1487.359, 1, 5159),      tol = 1e-3, label = "idcode")
  expect_manual_row_approx(sec_sum, "^\\s*year\\s+(?:[|│]\\s*)?",     c(28534, 77.95865, 6.383879, 68, 88),       tol = 1e-4, label = "year")
  expect_manual_row_approx(sec_sum, "^\\s*birth_yr\\s+(?:[|│]\\s*)?", c(28534, 48.08509, 3.012837, 41, 54),       tol = 1e-4, label = "birth_yr")
  expect_manual_row_approx(sec_sum, "^\\s*age\\s+(?:[|│]\\s*)?",      c(28510, 29.04511, 6.700584, 14, 46),       tol = 1e-4, label = "age")
  expect_manual_row_approx(sec_sum, "^\\s*race\\s+(?:[|│]\\s*)?",     c(28534, 1.303392, 0.4822773, 1, 3),        tol = 1e-4, label = "race")
  expect_manual_row_approx(sec_sum, "^\\s*msp\\s+(?:[|│]\\s*)?",      c(28518, 0.6029175, 0.4893019, 0, 1),       tol = 1e-4, label = "msp")
  expect_manual_row_approx(sec_sum, "^\\s*nev_mar\\s+(?:[|│]\\s*)?",  c(28518, 0.2296795, 0.4206341, 0, 1),       tol = 1e-4, label = "nev_mar")
  expect_manual_row_approx(sec_sum, "^\\s*grade\\s+(?:[|│]\\s*)?",    c(28532, 12.53259, 2.323905, 0, 18),        tol = 1e-4, label = "grade")
  expect_manual_row_approx(sec_sum, "^\\s*collgrad\\s+(?:[|│]\\s*)?", c(28534, 0.1680451, 0.3739129, 0, 1),       tol = 1e-4, label = "collgrad")
  expect_manual_row_approx(sec_sum, "^\\s*not_smsa\\s+(?:[|│]\\s*)?", c(28526, 0.2824441, 0.4501961, 0, 1),       tol = 1e-4, label = "not_smsa")
  expect_manual_row_approx(sec_sum, "^\\s*c_city\\s+(?:[|│]\\s*)?",   c(28526, 0.357218, 0.4791882, 0, 1),        tol = 1e-4, label = "c_city")
  expect_manual_row_approx(sec_sum, "^\\s*south\\s+(?:[|│]\\s*)?",    c(28526, 0.4095562, 0.4917605, 0, 1),       tol = 1e-4, label = "south")
  expect_manual_row_approx(sec_sum, "^\\s*ind_code\\s+(?:[|│]\\s*)?", c(28193, 7.692973, 2.994025, 1, 12),        tol = 1e-4, label = "ind_code")
  expect_manual_row_approx(sec_sum, "^\\s*occ_code\\s+(?:[|│]\\s*)?", c(28413, 4.777672, 3.065435, 1, 13),        tol = 1e-4, label = "occ_code")
  expect_manual_row_approx(sec_sum, "^\\s*union\\s+(?:[|│]\\s*)?",    c(19238, 0.2344319, 0.4236542, 0, 1),       tol = 1e-4, label = "union")
  expect_manual_row_approx(sec_sum, "^\\s*wks_ue\\s+(?:[|│]\\s*)?",   c(22830, 2.548095, 7.294463, 0, 76),        tol = 1e-4, label = "wks_ue")
  expect_manual_row_approx(sec_sum, "^\\s*ttl_exp\\s+(?:[|│]\\s*)?",  c(28534, 6.215316, 4.652117, 0, 28.88461),  tol = 1e-4, label = "ttl_exp")
  expect_manual_row_approx(sec_sum, "^\\s*tenure\\s+(?:[|│]\\s*)?",   c(28101, 3.123836, 3.751409, 0, 25.91667),  tol = 1e-4, label = "tenure")
  expect_manual_row_approx(sec_sum, "^\\s*hours\\s+(?:[|│]\\s*)?",    c(28467, 36.55956, 9.869623, 1, 168),       tol = 1e-4, label = "hours")
  expect_manual_row_approx(sec_sum, "^\\s*wks_work\\s+(?:[|│]\\s*)?", c(27831, 53.98933, 29.03232, 0, 104),       tol = 1e-4, label = "wks_work")
  expect_manual_row_approx(sec_sum, "^\\s*ln_wage\\s+(?:[|│]\\s*)?",  c(28534, 1.674907, 0.4780935, 0, 5.263916), tol = 1e-4, label = "ln_wage")

  sec_xt <- manual_section(res, "NLS_XTSET_START", "NLS_XTSET_END")
  expect_manual_output_match(sec_xt, "Panel variable:\\s+idcode\\s+\\(unbalanced\\)")
  expect_manual_output_match(sec_xt, "Time variable:\\s+year,\\s+68\\s+to\\s+88,\\s+but with gaps")
  expect_manual_output_match(sec_xt, "Delta:\\s+1\\s+unit")

  expect_identical(manual_tag(res, "NLS_IIS"), "idcode")
  expect_identical(manual_tag(res, "NLS_TIS"), "year")
})

test_that("xt: Technical note factor variables vs manual square in margins dydx(age)", {
  # The manual notes (without printing numeric tables) that `xtreg ln_wage age age2, fe`
  # followed by `margins, dydx(age)` differentiates only with respect to `age`, whereas
  # `xtreg ln_wage age c.age#c.age, fe` followed by `margins, dydx(age)` includes both terms.
  code <- c(
    'use "nlswork.dta", clear',
    "generate age2 = age*age",
    "generate black = (race==2)",
    "xtreg ln_wage age age2, fe",
    'display "SEP_START"',
    "margins, dydx(age)",
    'display "SEP_END"',
    "matrix B1 = r(b)",
    'display "DYDX_SEP=" B1[1,1]',
    'display "B_AGE=" _b[age]',
    "xtreg ln_wage age c.age#c.age, fe",
    'display "FV_START"',
    "margins, dydx(age)",
    'display "FV_END"',
    "matrix B2 = r(b)",
    'display "DYDX_FV=" B2[1,1]'
  )

  res <- run_manual_example(code, data = "nlswork")
  expect_identical(res$status, 0L, info = res$output)

  dydx_sep <- manual_num(res, "DYDX_SEP")
  b_age <- manual_num(res, "B_AGE")
  dydx_fv <- manual_num(res, "DYDX_FV")
  expect_true(is.finite(dydx_sep) && is.finite(b_age) && is.finite(dydx_fv))
  expect_equal(dydx_sep, b_age, tolerance = 1e-6)
  expect_false(isTRUE(all.equal(dydx_sep, dydx_fv, tolerance = 1e-4)))
})

test_that("xt: Technical note union.dta describe, summarize, and xtset", {
  code <- c(
    'use "union.dta", clear',
    'display "UNI_DESC_START"',
    "describe",
    'display "UNI_DESC_END"',
    'display "UNI_SUM_START"',
    "summarize",
    'display "UNI_SUM_END"',
    'display "UNI_XTSET_START"',
    "xtset idcode year",
    'display "UNI_XTSET_END"',
    'display "UNI_IIS=" "`_dta[iis]\'"',
    'display "UNI_TIS=" "`_dta[tis]\'"'
  )

  res <- run_manual_example(code, data = "union")
  expect_identical(res$status, 0L, info = res$output)

  sec_desc <- manual_section(res, "UNI_DESC_START", "UNI_DESC_END")
  expect_manual_row_approx(sec_desc, ".*Observations:\\s+", 26200, tol = 0, label = "union obs")
  expect_manual_row_approx(sec_desc, ".*Variables:\\s+", 8, tol = 0, label = "union vars")
  expect_manual_output_match(sec_desc, "Sorted by:\\s+idcode\\s+year")

  sec_sum <- manual_section(res, "UNI_SUM_START", "UNI_SUM_END")
  expect_manual_row_approx(sec_sum, "^\\s*idcode\\s+(?:[|│]\\s*)?",   c(26200, 2611.582, 1484.994, 1, 5159),  tol = 1e-3, label = "idcode")
  expect_manual_row_approx(sec_sum, "^\\s*year\\s+(?:[|│]\\s*)?",     c(26200, 79.47137, 5.965499, 70, 88),   tol = 1e-4, label = "year")
  expect_manual_row_approx(sec_sum, "^\\s*age\\s+(?:[|│]\\s*)?",      c(26200, 30.43221, 6.489056, 16, 46),   tol = 1e-4, label = "age")
  expect_manual_row_approx(sec_sum, "^\\s*grade\\s+(?:[|│]\\s*)?",    c(26200, 12.76145, 2.411715, 0, 18),    tol = 1e-4, label = "grade")
  expect_manual_row_approx(sec_sum, "^\\s*not_smsa\\s+(?:[|│]\\s*)?", c(26200, 0.2837023, 0.4508027, 0, 1),   tol = 1e-4, label = "not_smsa")
  expect_manual_row_approx(sec_sum, "^\\s*south\\s+(?:[|│]\\s*)?",    c(26200, 0.4130153, 0.4923849, 0, 1),   tol = 1e-4, label = "south")
  expect_manual_row_approx(sec_sum, "^\\s*union\\s+(?:[|│]\\s*)?",    c(26200, 0.2217939, 0.4154611, 0, 1),   tol = 1e-4, label = "union")
  expect_manual_row_approx(sec_sum, "^\\s*black\\s+(?:[|│]\\s*)?",    c(26200, 0.274542, 0.4462917, 0, 1),    tol = 1e-4, label = "black")

  sec_xt <- manual_section(res, "UNI_XTSET_START", "UNI_XTSET_END")
  expect_manual_output_match(sec_xt, "Panel variable:\\s+idcode\\s+\\(unbalanced\\)")
  expect_manual_output_match(sec_xt, "Time variable:\\s+year,\\s+70\\s+to\\s+88,\\s+but with gaps")
  expect_manual_output_match(sec_xt, "Delta:\\s+1\\s+unit")

  expect_identical(manual_tag(res, "UNI_IIS"), "idcode")
  expect_identical(manual_tag(res, "UNI_TIS"), "year")
})
