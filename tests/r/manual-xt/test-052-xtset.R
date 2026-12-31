# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtset
# https://www.stata.com/manuals/xtxtset.pdf
#
# Worked examples in `Remarks and examples`:
#   - Example 1: Panel data without a time variable (inline 10 obs; string error r(109), egen group, encode)
#   - Example 2: Panel data with a time variable (`abdata.dta`, `xtset id year, yearly`, `L.wage`)
#   - Example 3: Applying time-series formats (`gymdata.dta`, `xtset id month`, `%tm` `month2`)
#   - Example 4: Clock times as double (5-row excerpt printed in manual; full 20-roomtype dataset not named/provided)
#   - Example 5: Clock times as float rounding error r(451) (same 5-row excerpt)
#   - Description/Options/Stored results check: `xtset` display, `xtset, noquery`, and `xtset, clear`

test_that("xtset: Example 1 panel data without a time variable", {
  code <- c(
    "clear",
    "input str8 state str12 city",
    '"Alabama" "Birmingham"',
    '"Alabama" "Mobile"',
    '"Alabama" "Montgomery"',
    '"Alabama" "Huntsville"',
    '"Alaska" "Anchorage"',
    '"Alaska" "Fairbanks"',
    '"Arizona" "Phoenix"',
    '"Arizona" "Tucson"',
    '"Arkansas" "Fayetteville"',
    '"Arkansas" "Fort Smith"',
    "end",
    'display "LIST1_START"',
    "list state city in 1/10, sepby(state)",
    'display "LIST1_END"',
    'display "ERR_START"',
    "capture noisily xtset state",
    'display "ERR_RC=" _rc',
    'display "ERR_END"',
    "egen statenum = group(state)",
    'display "LIST2_START"',
    "list state statenum in 1/10, sepby(state)",
    'display "LIST2_END"',
    'display "XT1_START"',
    "xtset statenum",
    'display "XT1_END"',
    'display "XT1_PVAR=" r(panelvar)',
    'display "XT1_BAL=" r(balanced)',
    'display "XT1_IMIN=" r(imin)',
    'display "XT1_IMAX=" r(imax)',
    "encode state, gen(st)",
    'display "LIST3_START"',
    "list state st in 1/10, sepby(state)",
    'display "LIST3_END"',
    'display "LIST4_START"',
    "list state st in 1/10, nolabel sepby(state)",
    'display "LIST4_END"',
    'display "XT2_START"',
    "xtset st",
    'display "XT2_END"',
    'display "XT2_PVAR=" r(panelvar)',
    'display "XT2_BAL=" r(balanced)',
    'display "XT2_IMIN=" r(imin)',
    'display "XT2_IMAX=" r(imax)'
  )

  res <- run_manual_example(code)
  expect_identical(res$status, 0L, info = res$output)

  sec_l1 <- manual_section(res, "LIST1_START", "LIST1_END")
  expect_manual_output_match(sec_l1, "1\\.\\s+Alabama\\s+Birmingham")
  expect_manual_output_match(sec_l1, "10\\.\\s+Arkansas\\s+Fort Smith")

  sec_err <- manual_section(res, "ERR_START", "ERR_END")
  expect_manual_output_match(sec_err, "string variables not allowed in varlist")
  expect_manual_output_match(sec_err, "state is a string variable")
  expect_manual_num_approx(sec_err, "ERR_RC", 109, tol = 0)

  sec_l2 <- manual_section(res, "LIST2_START", "LIST2_END")
  expect_manual_output_match(sec_l2, "1\\.\\s+Alabama\\s+1\\s*$")
  expect_manual_output_match(sec_l2, "5\\.\\s+Alaska\\s+2\\s*$")
  expect_manual_output_match(sec_l2, "7\\.\\s+Arizona\\s+3\\s*$")
  expect_manual_output_match(sec_l2, "9\\.\\s+Arkansas\\s+4\\s*$")

  sec_xt1 <- manual_section(res, "XT1_START", "XT1_END")
  expect_manual_output_match(sec_xt1, "Panel variable:\\s+statenum\\s+\\(unbalanced\\)")
  expect_identical(manual_tag(res, "XT1_PVAR"), "statenum")
  expect_identical(manual_tag(res, "XT1_BAL"), "unbalanced")
  expect_manual_num_approx(res, "XT1_IMIN", 1, tol = 0)
  expect_manual_num_approx(res, "XT1_IMAX", 4, tol = 0)

  sec_l3 <- manual_section(res, "LIST3_START", "LIST3_END")
  expect_manual_output_match(sec_l3, "1\\.\\s+Alabama\\s+Alabama\\s*$")
  expect_manual_output_match(sec_l3, "10\\.\\s+Arkansas\\s+Arkansas\\s*$")

  sec_l4 <- manual_section(res, "LIST4_START", "LIST4_END")
  expect_manual_output_match(sec_l4, "1\\.\\s+Alabama\\s+1\\s*$")
  expect_manual_output_match(sec_l4, "5\\.\\s+Alaska\\s+2\\s*$")
  expect_manual_output_match(sec_l4, "7\\.\\s+Arizona\\s+3\\s*$")
  expect_manual_output_match(sec_l4, "10\\.\\s+Arkansas\\s+4\\s*$")

  sec_xt2 <- manual_section(res, "XT2_START", "XT2_END")
  expect_manual_output_match(sec_xt2, "Panel variable:\\s+st\\s+\\(unbalanced\\)")
  expect_identical(manual_tag(res, "XT2_PVAR"), "st")
  expect_identical(manual_tag(res, "XT2_BAL"), "unbalanced")
  expect_manual_num_approx(res, "XT2_IMIN", 1, tol = 0)
  expect_manual_num_approx(res, "XT2_IMAX", 4, tol = 0)
})

test_that("xtset: Example 2 panel data with yearly time variable and lags on abdata", {
  code <- c(
    'use "abdata.dta", clear',
    'display "LIST1_START"',
    "list id year wage if id==1 | id==2, sepby(id)",
    'display "LIST1_END"',
    'display "XT_START"',
    "xtset id year, yearly",
    'display "XT_END"',
    'display "PVAR=" r(panelvar)',
    'display "TVAR=" r(timevar)',
    'display "BAL=" r(balanced)',
    'display "TMIN=" r(tmin)',
    'display "TMAX=" r(tmax)',
    'display "TDELTA=" r(tdelta)',
    'display "GAPS=" r(gaps)',
    'display "UNIT=" r(unit)',
    'display "UNIT1=" r(unit1)',
    'display "TSFMT=" r(tsfmt)',
    'display "TDELTAS=" r(tdeltas)',
    'display "TMINS=" r(tmins)',
    'display "TMAXS=" r(tmaxs)',
    'display "LIST2_START"',
    "list id year wage L.wage if id==1 | id==2, sepby(id)",
    'display "LIST2_END"'
  )

  res <- run_manual_example(code, data = "abdata")
  expect_identical(res$status, 0L, info = res$output)

  sec_l1 <- manual_section(res, "LIST1_START", "LIST1_END")
  expect_manual_row_approx(sec_l1, "^\\s*1\\.\\s+",  c(1, 1977, 13.1516), tol = 1e-4, label = "ex2 obs 1")
  expect_manual_row_approx(sec_l1, "^\\s*7\\.\\s+",  c(1, 1983, 13.7784), tol = 1e-4, label = "ex2 obs 7")
  expect_manual_row_approx(sec_l1, "^\\s*8\\.\\s+",  c(2, 1977, 14.7909), tol = 1e-4, label = "ex2 obs 8")
  expect_manual_row_approx(sec_l1, "^\\s*14\\.\\s+", c(2, 1983, 16.3051), tol = 1e-4, label = "ex2 obs 14")

  sec_xt <- manual_section(res, "XT_START", "XT_END")
  expect_manual_output_match(sec_xt, "Panel variable:\\s+id\\s+\\(unbalanced\\)")
  expect_manual_output_match(sec_xt, "Time variable:\\s+year,\\s+1976\\s+to\\s+1984")
  expect_manual_output_match(sec_xt, "Delta:\\s+1\\s+year")

  expect_identical(manual_tag(res, "PVAR"), "id")
  expect_identical(manual_tag(res, "TVAR"), "year")
  expect_identical(manual_tag(res, "BAL"), "unbalanced")
  expect_manual_num_approx(res, "TMIN", 1976, tol = 0)
  expect_manual_num_approx(res, "TMAX", 1984, tol = 0)
  expect_manual_num_approx(res, "TDELTA", 1, tol = 0)
  expect_manual_num_approx(res, "GAPS", 0, tol = 0)
  expect_identical(manual_tag(res, "UNIT"), "yearly")
  expect_identical(manual_tag(res, "UNIT1"), "y")
  expect_identical(manual_tag(res, "TSFMT"), "%ty")
  expect_identical(manual_tag(res, "TDELTAS"), "1 year")
  expect_identical(manual_tag(res, "TMINS"), "1976")
  expect_identical(manual_tag(res, "TMAXS"), "1984")

  sec_l2 <- manual_section(res, "LIST2_START", "LIST2_END")
  expect_manual_output_match(sec_l2, "^\\s*1\\.\\s+1\\s+1977\\s+13\\.1516\\s+\\.\\s*$")
  expect_manual_row_approx(sec_l2, "^\\s*2\\.\\s+",  c(1, 1978, 12.3018, 13.1516), tol = 1e-4, label = "ex2 L.wage 2")
  expect_manual_row_approx(sec_l2, "^\\s*7\\.\\s+",  c(1, 1983, 13.7784, 14.8681), tol = 1e-4, label = "ex2 L.wage 7")
  # Lag must not reach back into panel 1
  expect_manual_output_match(sec_l2, "^\\s*8\\.\\s+2\\s+1977\\s+14\\.7909\\s+\\.\\s*$")
  expect_manual_row_approx(sec_l2, "^\\s*9\\.\\s+",  c(2, 1978, 14.1036, 14.7909), tol = 1e-4, label = "ex2 L.wage 9")
  expect_manual_row_approx(sec_l2, "^\\s*14\\.\\s+", c(2, 1983, 16.3051, 16.1314), tol = 1e-4, label = "ex2 L.wage 14")
})

test_that("xtset: Example 3 applying %tm time-series format on gymdata", {
  code <- c(
    'use "gymdata.dta", clear',
    'display "LIST_START"',
    "list id month wt if id==1 | id==2, sepby(id)",
    'display "LIST_END"',
    'display "XT1_START"',
    "xtset id month",
    'display "XT1_END"',
    'display "XT1_GAPS=" r(gaps)',
    'display "XT1_TMIN=" r(tmin)',
    'display "XT1_TMAX=" r(tmax)',
    'display "XT1_UNIT=" r(unit)',
    'display "XT1_UNIT1=" r(unit1)',
    "generate month2 = month + m(2005m1) - 1",
    "format month2 %tm",
    'display "XT2_START"',
    "xtset id month2",
    'display "XT2_END"',
    'display "XT2_GAPS=" r(gaps)',
    'display "XT2_TDELTA=" r(tdelta)',
    'display "XT2_TDELTAS=" r(tdeltas)',
    'display "XT2_TMINS=" r(tmins)',
    'display "XT2_TMAXS=" r(tmaxs)',
    'display "XT2_TSFMT=" r(tsfmt)',
    'display "XT2_UNIT=" r(unit)',
    'display "XT2_UNIT1=" r(unit1)',
    'display "XT2_BAL=" r(balanced)'
  )

  res <- run_manual_example(code, data = "gymdata")
  expect_identical(res$status, 0L, info = res$output)

  sec_list <- manual_section(res, "LIST_START", "LIST_END")
  expect_manual_row_approx(sec_list, "^\\s*1\\.\\s+",  c(1, 1, 145),  tol = 0, label = "ex3 obs 1")
  expect_manual_row_approx(sec_list, "^\\s*2\\.\\s+",  c(1, 2, 144),  tol = 0, label = "ex3 obs 2")
  expect_manual_row_approx(sec_list, "^\\s*11\\.\\s+", c(1, 11, 124), tol = 0, label = "ex3 obs 11")
  expect_manual_row_approx(sec_list, "^\\s*12\\.\\s+", c(1, 12, 120), tol = 0, label = "ex3 obs 12")
  expect_manual_row_approx(sec_list, "^\\s*13\\.\\s+", c(2, 1, 144),  tol = 0, label = "ex3 obs 13")
  expect_manual_row_approx(sec_list, "^\\s*14\\.\\s+", c(2, 2, 143),  tol = 0, label = "ex3 obs 14")
  expect_manual_row_approx(sec_list, "^\\s*23\\.\\s+", c(2, 11, 122), tol = 0, label = "ex3 obs 23")
  expect_manual_row_approx(sec_list, "^\\s*24\\.\\s+", c(2, 12, 118), tol = 0, label = "ex3 obs 24")

  sec_xt1 <- manual_section(res, "XT1_START", "XT1_END")
  expect_manual_output_match(sec_xt1, "Panel variable:\\s+id\\s+\\(unbalanced\\)")
  expect_manual_output_match(sec_xt1, "Time variable:\\s+month,\\s+1\\s+to\\s+12,\\s+but with gaps")
  expect_manual_output_match(sec_xt1, "Delta:\\s+1\\s+unit")
  expect_manual_num_approx(res, "XT1_GAPS", 1, tol = 0)
  expect_manual_num_approx(res, "XT1_TMIN", 1, tol = 0)
  expect_manual_num_approx(res, "XT1_TMAX", 12, tol = 0)
  expect_identical(manual_tag(res, "XT1_UNIT"), "generic")
  expect_identical(manual_tag(res, "XT1_UNIT1"), "")

  sec_xt2 <- manual_section(res, "XT2_START", "XT2_END")
  expect_manual_output_match(sec_xt2, "Panel variable:\\s+id\\s+\\(unbalanced\\)")
  expect_manual_output_match(sec_xt2, "Time variable:\\s+month2,\\s+2005m1\\s+to\\s+2005m12,\\s+but with gaps")
  expect_manual_output_match(sec_xt2, "Delta:\\s+1\\s+month")
  expect_manual_num_approx(res, "XT2_GAPS", 1, tol = 0)
  expect_manual_num_approx(res, "XT2_TDELTA", 1, tol = 0)
  expect_identical(manual_tag(res, "XT2_TDELTAS"), "1 month")
  expect_identical(manual_tag(res, "XT2_TMINS"), "2005m1")
  expect_identical(manual_tag(res, "XT2_TMAXS"), "2005m12")
  expect_identical(manual_tag(res, "XT2_TSFMT"), "%tm")
  expect_identical(manual_tag(res, "XT2_UNIT"), "monthly")
  expect_identical(manual_tag(res, "XT2_UNIT1"), "m")
  expect_identical(manual_tag(res, "XT2_BAL"), "unbalanced")
})

test_that("xtset: Example 4 clock times stored as double (5-row manual excerpt)", {
  # The manual does not name a .dta file for Examples 4-5; it prints rows 1-5 of
  # a 20-roomtype hotel dataset. Transcribing those exact 5 printed rows.
  code <- c(
    "clear",
    "input roomtype str16 time price",
    '1 "02.13.2007 08:00" 140',
    '1 "02.13.2007 09:00" 155',
    '1 "02.13.2007 10:00" 160',
    '1 "02.13.2007 11:00" 155',
    '1 "02.13.2007 12:00" 160',
    "end",
    'generate double t = clock(time, "MDY hm")',
    "format t %20.0gc",
    'display "LIST_GC_START"',
    "list in 1/5",
    'display "LIST_GC_END"',
    "format t %tc",
    'display "LIST_TC_START"',
    "list in 1/5",
    'display "LIST_TC_END"',
    'display "XT_START"',
    "xtset roomtype t, delta(1 hour)",
    'display "XT_END"',
    'display "TDELTA=" r(tdelta)',
    'display "TDELTAS=" r(tdeltas)',
    'display "UNIT=" r(unit)',
    'display "UNIT1=" r(unit1)',
    'display "TSFMT=" r(tsfmt)',
    'display "TMINS=" r(tmins)',
    'display "BAL=" r(balanced)',
    'display "LIST_LAG_START"',
    "list t price l.price in 1/5",
    'display "LIST_LAG_END"'
  )

  res <- run_manual_example(code)
  expect_identical(res$status, 0L, info = res$output)

  sec_gc <- manual_section(res, "LIST_GC_START", "LIST_GC_END")
  expect_manual_output_match(sec_gc, "1\\.\\s+1\\s+02\\.13\\.2007 08:00\\s+140\\s+1,486,972,800,000")
  expect_manual_output_match(sec_gc, "2\\.\\s+1\\s+02\\.13\\.2007 09:00\\s+155\\s+1,486,976,400,000")
  expect_manual_output_match(sec_gc, "3\\.\\s+1\\s+02\\.13\\.2007 10:00\\s+160\\s+1,486,980,000,000")
  expect_manual_output_match(sec_gc, "4\\.\\s+1\\s+02\\.13\\.2007 11:00\\s+155\\s+1,486,983,600,000")
  expect_manual_output_match(sec_gc, "5\\.\\s+1\\s+02\\.13\\.2007 12:00\\s+160\\s+1,486,987,200,000")

  sec_tc <- manual_section(res, "LIST_TC_START", "LIST_TC_END")
  expect_manual_output_match(sec_tc, "1\\.\\s+1\\s+02\\.13\\.2007 08:00\\s+140\\s+13feb2007 08:00:00")
  expect_manual_output_match(sec_tc, "2\\.\\s+1\\s+02\\.13\\.2007 09:00\\s+155\\s+13feb2007 09:00:00")
  expect_manual_output_match(sec_tc, "3\\.\\s+1\\s+02\\.13\\.2007 10:00\\s+160\\s+13feb2007 10:00:00")
  expect_manual_output_match(sec_tc, "4\\.\\s+1\\s+02\\.13\\.2007 11:00\\s+155\\s+13feb2007 11:00:00")
  expect_manual_output_match(sec_tc, "5\\.\\s+1\\s+02\\.13\\.2007 12:00\\s+160\\s+13feb2007 12:00:00")

  sec_xt <- manual_section(res, "XT_START", "XT_END")
  expect_manual_output_match(sec_xt, "Panel variable:\\s+roomtype\\s+\\(strongly balanced\\)")
  expect_manual_output_match(sec_xt, "Time variable:\\s+t,\\s+13feb2007 08:00:00\\s+to\\s+13feb2007 12:00:00")
  expect_manual_output_match(sec_xt, "Delta:\\s+1\\s+hour")
  expect_manual_num_approx(res, "TDELTA", 3600000, tol = 0)
  expect_identical(manual_tag(res, "TDELTAS"), "1 hour")
  expect_identical(manual_tag(res, "UNIT"), "clock")
  expect_identical(manual_tag(res, "UNIT1"), "c")
  expect_identical(manual_tag(res, "TSFMT"), "%tc")
  expect_identical(manual_tag(res, "TMINS"), "13feb2007 08:00:00")
  expect_identical(manual_tag(res, "BAL"), "strongly balanced")

  sec_lag <- manual_section(res, "LIST_LAG_START", "LIST_LAG_END")
  expect_manual_output_match(sec_lag, "1\\.\\s+13feb2007 08:00:00\\s+140\\s+\\.\\s*$")
  expect_manual_output_match(sec_lag, "2\\.\\s+13feb2007 09:00:00\\s+155\\s+140\\s*$")
  expect_manual_output_match(sec_lag, "3\\.\\s+13feb2007 10:00:00\\s+160\\s+155\\s*$")
  expect_manual_output_match(sec_lag, "4\\.\\s+13feb2007 11:00:00\\s+155\\s+160\\s*$")
  expect_manual_output_match(sec_lag, "5\\.\\s+13feb2007 12:00:00\\s+160\\s+155\\s*$")
})

test_that("xtset: Example 5 clock times stored as float trigger rounding error r(451)", {
  # Same 5-row excerpt as Example 4; float rounding makes period < 1 hour (r(451)).
  code <- c(
    "clear",
    "input roomtype str16 time price",
    '1 "02.13.2007 08:00" 140',
    '1 "02.13.2007 09:00" 155',
    '1 "02.13.2007 10:00" 160',
    '1 "02.13.2007 11:00" 155',
    '1 "02.13.2007 12:00" 160',
    "end",
    'generate t = clock(time, "MDY hm")',
    "format t %20.0gc",
    'display "LIST_GC_START"',
    "list in 1/5",
    'display "LIST_GC_END"',
    "format t %tc",
    'display "LIST_TC_START"',
    "list in 1/5",
    'display "LIST_TC_END"',
    'display "ERR_START"',
    "capture noisily xtset roomtype t, delta(1 hour)",
    'display "ERR_RC=" _rc',
    'display "ERR_END"'
  )

  res <- run_manual_example(code)
  expect_identical(res$status, 0L, info = res$output)

  sec_gc <- manual_section(res, "LIST_GC_START", "LIST_GC_END")
  expect_manual_output_match(sec_gc, "1\\.\\s+1\\s+02\\.13\\.2007 08:00\\s+140\\s+1,486,972,780,544")
  expect_manual_output_match(sec_gc, "2\\.\\s+1\\s+02\\.13\\.2007 09:00\\s+155\\s+1,486,976,450,560")
  expect_manual_output_match(sec_gc, "3\\.\\s+1\\s+02\\.13\\.2007 10:00\\s+160\\s+1,486,979,989,504")
  expect_manual_output_match(sec_gc, "4\\.\\s+1\\s+02\\.13\\.2007 11:00\\s+155\\s+1,486,983,659,520")
  expect_manual_output_match(sec_gc, "5\\.\\s+1\\s+02\\.13\\.2007 12:00\\s+160\\s+1,486,987,198,464")

  sec_tc <- manual_section(res, "LIST_TC_START", "LIST_TC_END")
  expect_manual_output_match(sec_tc, "1\\.\\s+1\\s+02\\.13\\.2007 08:00\\s+140\\s+13feb2007 07:59:40")
  expect_manual_output_match(sec_tc, "2\\.\\s+1\\s+02\\.13\\.2007 09:00\\s+155\\s+13feb2007 09:00:50")
  expect_manual_output_match(sec_tc, "3\\.\\s+1\\s+02\\.13\\.2007 10:00\\s+160\\s+13feb2007 09:59:49")
  expect_manual_output_match(sec_tc, "4\\.\\s+1\\s+02\\.13\\.2007 11:00\\s+155\\s+13feb2007 11:00:59")
  expect_manual_output_match(sec_tc, "5\\.\\s+1\\s+02\\.13\\.2007 12:00\\s+160\\s+13feb2007 11:59:58")

  sec_err <- manual_section(res, "ERR_START", "ERR_END")
  expect_manual_output_match(sec_err, "time values with period less than delta\\(\\) found")
  expect_manual_num_approx(sec_err, "ERR_RC", 451, tol = 0)
})

test_that("xtset: query, noquery, and clear options", {
  code <- c(
    'use "abdata.dta", clear',
    'display "NOQ_START"',
    "xtset id year, yearly noquery",
    'display "NOQ_END"',
    'display "NOQ_PVAR=" r(panelvar)',
    'display "NOQ_TVAR=" r(timevar)',
    'display "NOQ_TDELTA=" r(tdelta)',
    'display "NOQ_TSFMT=" r(tsfmt)',
    'display "NOQ_UNIT=" r(unit)',
    'display "NOQ_UNIT1=" r(unit1)',
    'display "Q_START"',
    "xtset",
    'display "Q_END"',
    "xtset, clear",
    'display "CLR_START"',
    "capture noisily xtset",
    'display "CLR_RC=" _rc',
    'display "CLR_END"'
  )

  res <- run_manual_example(code, data = "abdata")
  expect_identical(res$status, 0L, info = res$output)

  sec_noq <- manual_section(res, "NOQ_START", "NOQ_END")
  expect_manual_output_no_match(sec_noq, "Panel variable:")
  expect_identical(manual_tag(res, "NOQ_PVAR"), "id")
  expect_identical(manual_tag(res, "NOQ_TVAR"), "year")
  expect_manual_num_approx(res, "NOQ_TDELTA", 1, tol = 0)
  expect_identical(manual_tag(res, "NOQ_TSFMT"), "%ty")
  expect_identical(manual_tag(res, "NOQ_UNIT"), "yearly")
  expect_identical(manual_tag(res, "NOQ_UNIT1"), "y")

  sec_q <- manual_section(res, "Q_START", "Q_END")
  expect_manual_output_match(sec_q, "Panel variable:\\s+id\\s+\\(unbalanced\\)")
  expect_manual_output_match(sec_q, "Time variable:\\s+year,\\s+1976\\s+to\\s+1984")
  expect_manual_output_match(sec_q, "Delta:\\s+1\\s+year")

  sec_clr <- manual_section(res, "CLR_START", "CLR_END")
  expect_manual_num_approx(sec_clr, "CLR_RC", 459, tol = 0)
})
