# Stata 19 Survival Analysis Reference Manual — stset
# https://www.stata.com/manuals/ststset.pdf
#
# Worked examples:
# - Example 1: Single-record data without censoring (kva.dta)
# - Example 2: Single-record data with censoring (kva2.dta)
# - Inline origin() examples: fixed date, variable date, numeric, and origin(event==155)
# - Inline frequency weights example ([fw=count])
# - Example 11: Constructing multiple-record Stanford heart transplant data (stan2.dta)
#   and analyzing stan3.dta with stsum and stcox
#
# Note: Examples 3-10 in the manual show partial excerpts of un-named hospital/ward
# tables ("etc.", "output omitted") without downloadable Stata Press datasets; they
# are omitted rather than fabricated.

test_that("ST manual 039 stset: Examples 1 and 2 (kva.dta and kva2.dta) match manual", {
  res <- run_manual_example(
    c(
      'use "kva.dta", clear',
      'display "EX1_LIST_BEGIN"',
      'list in 1/3',
      'display "EX1_STSET_BEGIN"',
      'stset failtime',
      'display "EX1_DESC_BEGIN"',
      'describe',
      'use "kva2.dta", clear',
      'display "EX2_LIST_BEGIN"',
      'list in 1/4',
      'display "EX2_STSET_BEGIN"',
      'stset failtime, failure(failed)'
    ),
    data = c("kva", "kva2")
  )

  expect_identical(res$status, 0L, info = res$output)

  e1l <- manual_section(res, "EX1_LIST_BEGIN", "EX1_STSET_BEGIN")
  expect_manual_row_approx(e1l, "^\\s*1\\.\\s+", c(100, 15, 0), tol = 0, label = "kva row 1")
  expect_manual_row_approx(e1l, "^\\s*2\\.\\s+", c(140, 15, 1), tol = 0, label = "kva row 2")
  expect_manual_row_approx(e1l, "^\\s*3\\.\\s+", c(97, 20, 0), tol = 0, label = "kva row 3")

  e1s <- manual_section(res, "EX1_STSET_BEGIN", "EX1_DESC_BEGIN")
  expect_manual_output_match(e1s, "Survival-time data settings")
  expect_manual_output_match(e1s, "Failure event:\\s+\\(assumed to fail at time=failtime\\)")
  expect_manual_output_match(e1s, "Observed time interval:\\s+\\(0, failtime\\]")
  expect_manual_output_match(e1s, "Exit on or before:\\s+failure")
  expect_manual_output_match(e1s, "\\b12\\s+total observations")
  expect_manual_output_match(e1s, "\\b0\\s+exclusions")
  expect_manual_output_match(e1s, "\\b12\\s+observations remaining, representing")
  expect_manual_output_match(e1s, "\\b12\\s+failures in single-record/single-failure data")
  expect_manual_output_match(e1s, "\\b896\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(e1s, "At risk from t\\s*=", 0, tol = 0, label = "kva at risk")
  expect_manual_row_approx(e1s, "Earliest observed entry t\\s*=", 0, tol = 0, label = "kva earliest entry")
  expect_manual_row_approx(e1s, "Last observed exit t\\s*=", 140, tol = 0, label = "kva last exit")

  e1d <- manual_section(res, "EX1_DESC_BEGIN", "EX2_LIST_BEGIN")
  expect_manual_output_match(e1d, "Observations:\\s+12")
  expect_manual_output_match(e1d, "Variables:\\s+7")
  expect_manual_output_match(e1d, "^\\s*_st\\s+byte")
  expect_manual_output_match(e1d, "^\\s*_d\\s+byte")
  expect_manual_output_match(e1d, "^\\s*_t\\s+int")
  expect_manual_output_match(e1d, "^\\s*_t0\\s+byte")

  e2l <- manual_section(res, "EX2_LIST_BEGIN", "EX2_STSET_BEGIN")
  expect_manual_row_approx(e2l, "^\\s*1\\.\\s+", c(100, 15, 0, 1), tol = 0, label = "kva2 row 1")
  expect_manual_row_approx(e2l, "^\\s*2\\.\\s+", c(140, 15, 1, 0), tol = 0, label = "kva2 row 2")
  expect_manual_row_approx(e2l, "^\\s*3\\.\\s+", c(97, 20, 0, 1), tol = 0, label = "kva2 row 3")
  expect_manual_row_approx(e2l, "^\\s*4\\.\\s+", c(122, 20, 1, 1), tol = 0, label = "kva2 row 4")

  e2s <- manual_section(res, "EX2_STSET_BEGIN")
  expect_manual_output_match(e2s, "Failure event:\\s+failed!=0 & failed<\\.")
  expect_manual_output_match(e2s, "Observed time interval:\\s+\\(0, failtime\\]")
  expect_manual_output_match(e2s, "Exit on or before:\\s+failure")
  expect_manual_output_match(e2s, "\\b12\\s+total observations")
  expect_manual_output_match(e2s, "\\b0\\s+exclusions")
  expect_manual_output_match(e2s, "\\b12\\s+observations remaining, representing")
  expect_manual_output_match(e2s, "\\b11\\s+failures in single-record/single-failure data")
  expect_manual_output_match(e2s, "\\b896\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(e2s, "At risk from t\\s*=", 0, tol = 0, label = "kva2 at risk")
  expect_manual_row_approx(e2s, "Earliest observed entry t\\s*=", 0, tol = 0, label = "kva2 earliest entry")
  expect_manual_row_approx(e2s, "Last observed exit t\\s*=", 140, tol = 0, label = "kva2 last exit")
})

test_that("ST manual 039 stset: inline origin() and fweight examples match manual", {
  res <- run_manual_example(
    c(
      'display "ORIG_CONST_BEGIN"',
      'clear',
      'input str9 faildate_s x1 x2',
      '"28dec1997" 12 22',
      '"12nov1997" 15 22',
      '"03feb1998" 55 22',
      'end',
      'gen faildate = date(faildate_s, "DMY")',
      'format faildate %td',
      'stset faildate, origin(time mdy(11,1,1997))',
      'list faildate x1 x2 _t0 _t',
      'display "ORIG_VAR_BEGIN"',
      'clear',
      'input str9 expdate_s str9 faildate_s x1 x2',
      '"07may1998" "22jun1998" 12 22',
      '"02feb1998" "11may1998" 11 17',
      'end',
      'gen expdate = date(expdate_s, "DMY")',
      'gen faildate = date(faildate_s, "DMY")',
      'format expdate faildate %td',
      'stset faildate, origin(time expdate)',
      'list expdate faildate x1 x2 _t0 _t',
      'display "ORIG_EV_BEGIN"',
      'clear',
      'input patid str9 date_s x1 x2 event',
      '101 "12nov1997" 15 22 127',
      '101 "28dec1997" 12 22 155',
      '101 "03feb1998" 55 22 133',
      '101 "05mar1998" 14 22 127',
      '101 "09apr1998" 12 22 133',
      '101 "03jun1998" 13 22 101',
      '102 "22nov1997" . . .',
      'end',
      'gen date = date(date_s, "DMY")',
      'format date %td',
      'stset date, id(patid) fail(event==101) origin(event==155)',
      'sort patid date',
      'list patid date x1 x2 event _t0 _t, noobs sep(0)',
      'display "FW_BEGIN"',
      'clear',
      'input failtime load bearings count',
      '100 15 0 3',
      '140 15 1 2',
      '97 20 0 1',
      'end',
      'stset failtime [fw=count]'
    )
  )

  expect_identical(res$status, 0L, info = res$output)

  oc <- manual_section(res, "ORIG_CONST_BEGIN", "ORIG_VAR_BEGIN")
  expect_manual_row_approx(oc, "^\\s*1\\.\\s+28dec1997\\s+", c(12, 22, 0, 57), tol = 0, label = "orig const 1")
  expect_manual_row_approx(oc, "^\\s*2\\.\\s+12nov1997\\s+", c(15, 22, 0, 11), tol = 0, label = "orig const 2")
  expect_manual_row_approx(oc, "^\\s*3\\.\\s+03feb1998\\s+", c(55, 22, 0, 94), tol = 0, label = "orig const 3")

  ov <- manual_section(res, "ORIG_VAR_BEGIN", "ORIG_EV_BEGIN")
  expect_manual_row_approx(ov, "^\\s*1\\.\\s+07may1998\\s+22jun1998\\s+", c(12, 22, 0, 46), tol = 0, label = "orig var 1")
  expect_manual_row_approx(ov, "^\\s*2\\.\\s+02feb1998\\s+11may1998\\s+", c(11, 17, 0, 98), tol = 0, label = "orig var 2")

  oe <- manual_section(res, "ORIG_EV_BEGIN", "FW_BEGIN")
  expect_manual_output_match(oe, "101\\s+12nov1997\\s+15\\s+22\\s+127\\s+\\.\\s+\\.")
  expect_manual_output_match(oe, "101\\s+28dec1997\\s+12\\s+22\\s+155\\s+\\.\\s+\\.")
  expect_manual_row_approx(oe, "101\\s+03feb1998\\s+", c(55, 22, 133, 0, 37), tol = 0, label = "orig ev 3")
  expect_manual_row_approx(oe, "101\\s+05mar1998\\s+", c(14, 22, 127, 37, 67), tol = 0, label = "orig ev 4")
  expect_manual_row_approx(oe, "101\\s+09apr1998\\s+", c(12, 22, 133, 67, 102), tol = 0, label = "orig ev 5")
  expect_manual_row_approx(oe, "101\\s+03jun1998\\s+", c(13, 22, 101, 102, 157), tol = 0, label = "orig ev 6")
  expect_manual_output_match(oe, "102\\s+22nov1997\\s+\\.\\s+\\.\\s+\\.\\s+\\.\\s+\\.")

  fw <- manual_section(res, "FW_BEGIN")
  expect_manual_output_match(fw, "Weight:\\s+\\[fweight=count\\]")
  expect_manual_output_match(fw, "\\b3\\s+total observations")
  expect_manual_output_match(fw, "\\b0\\s+exclusions")
  expect_manual_output_match(fw, "\\b3\\s+physical observations remaining, equal to")
  expect_manual_output_match(fw, "\\b6\\s+weighted observations, representing")
  expect_manual_output_match(fw, "\\b6\\s+failures in single-record/single-failure data")
  expect_manual_output_match(fw, "\\b677\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(fw, "At risk from t\\s*=", 0, tol = 0, label = "fw at risk")
  expect_manual_row_approx(fw, "Earliest observed entry t\\s*=", 0, tol = 0, label = "fw earliest entry")
  expect_manual_row_approx(fw, "Last observed exit t\\s*=", 140, tol = 0, label = "fw last exit")
})

test_that("ST manual 039 stset: Example 11 stan2.dta setup and stan3.dta analysis", {
  res <- run_manual_example(
    c(
      'use "stan2.dta", clear',
      'display "DESC_BEGIN"',
      'describe',
      'display "LIST_INIT_BEGIN"',
      'list id transplant wait stime died if id==44 | id==16',
      'display "EXPAND_BEGIN"',
      'expand 2 if transplant',
      'by id, sort: gen byte posttran = (_n==2)',
      'by id: gen t1 = stime if _n==_N',
      'by id: replace t1 = wait if _n==1 & transplant',
      'by id: replace died=0 if _n==1 & transplant',
      'display "STSET_ERR_BEGIN"',
      'stset t1, failure(died) id(id)',
      'display "PROB_BEGIN"',
      'by id: gen problem = t1==t1[_n-1]',
      'sort id died',
      'list id if problem',
      'list id transplant wait stime died posttran t1 if id==38',
      'display "FIX_BEGIN"',
      'replace t1 = 5.1 in 61',
      'list id transplant wait stime died posttran t1 if id==38',
      'stset t1, id(id) failure(died)',
      'use "stan3.dta", clear',
      'stset, noshow',
      'display "STSUM_BEGIN"',
      'stsum, by(posttran)',
      'display "STCOX_BEGIN"',
      'stcox age posttran surgery year'
    ),
    data = c("stan2", "stan3")
  )

  expect_identical(res$status, 0L, info = res$output)

  dsc <- manual_section(res, "DESC_BEGIN", "LIST_INIT_BEGIN")
  expect_manual_output_match(dsc, "Observations:\\s+103")
  expect_manual_output_match(dsc, "Variables:\\s+5")

  li <- manual_section(res, "LIST_INIT_BEGIN", "EXPAND_BEGIN")
  expect_manual_row_approx(li, "^\\s*33\\.\\s+", c(44, 0, 0, 40, 1), tol = 0, label = "stan2 id 44")
  expect_manual_row_approx(li, "^\\s*71\\.\\s+", c(16, 1, 28, 308, 1), tol = 0, label = "stan2 id 16")

  ex <- manual_section(res, "EXPAND_BEGIN", "STSET_ERR_BEGIN")
  expect_manual_output_match(ex, "\\(69 observations created\\)")
  expect_manual_output_match(ex, "\\(69 missing values generated\\)")
  expect_manual_output_match(ex, "\\(69 real changes made\\)")
  expect_manual_output_match(ex, "\\(45 real changes made\\)")

  se <- manual_section(res, "STSET_ERR_BEGIN", "PROB_BEGIN")
  expect_manual_output_match(se, "\\b172\\s+total observations")
  expect_manual_output_match(se, "\\b2\\s+multiple records at same instant\\s+PROBABLE ERROR")
  expect_manual_output_match(se, "\\b170\\s+observations remaining, representing")
  expect_manual_output_match(se, "\\b102\\s+subjects")
  expect_manual_output_match(se, "\\b74\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(se, "31,933\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(se, "At risk from t\\s*=", 0, tol = 0, label = "err at risk")
  expect_manual_row_approx(se, "Earliest observed entry t\\s*=", 0, tol = 0, label = "err earliest entry")
  expect_manual_row_approx(se, "Last observed exit t\\s*=", 1799, tol = 0, label = "err last exit")

  pr <- manual_section(res, "PROB_BEGIN", "FIX_BEGIN")
  expect_manual_row_approx(pr, "^\\s*61\\.\\s+", 38, tol = 0, label = "problem id 38")
  expect_manual_row_approx(pr, "^\\s*60\\.\\s+", c(38, 1, 5, 5, 0, 0, 5), tol = 0, label = "id 38 row 60")
  expect_manual_row_approx(pr, "^\\s*61\\.\\s+", c(38, 1, 5, 5, 1, 1, 5), tol = 0, label = "id 38 row 61")

  fx <- manual_section(res, "FIX_BEGIN", "STSUM_BEGIN")
  expect_manual_output_match(fx, "\\(1 real change made\\)")
  expect_manual_row_approx(fx, "^\\s*60\\.\\s+", c(38, 1, 5, 5, 0, 0, 5), tol = 0, label = "fixed id 38 row 60")
  expect_manual_row_approx(fx, "^\\s*61\\.\\s+", c(38, 1, 5, 5, 1, 1, 5.1), tol = 1e-4, label = "fixed id 38 row 61")
  expect_manual_output_match(fx, "\\b172\\s+total observations")
  expect_manual_output_match(fx, "\\b0\\s+exclusions")
  expect_manual_output_match(fx, "\\b172\\s+observations remaining, representing")
  expect_manual_output_match(fx, "\\b103\\s+subjects")
  expect_manual_output_match(fx, "\\b75\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(fx, "31,938\\.1\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(fx, "Last observed exit t\\s*=", 1799, tol = 0, label = "fixed last exit")

  ss <- manual_section(res, "STSUM_BEGIN", "STCOX_BEGIN")
  expect_manual_row_approx(ss, "^\\s*0\\s+", c(5936, 0.0050539, 103, 36, 149, 340), tol = 1e-4, label = "stsum posttran=0")
  expect_manual_row_approx(ss, "^\\s*1\\s+", c(26002.1, 0.0017306, 69, 39, 96, 979), tol = 1e-1, label = "stsum posttran=1")
  expect_manual_row_approx(ss, "^\\s*Total\\s+", c(31938.1, 0.0023483, 103, 36, 100, 979), tol = 1e-1, label = "stsum total")

  sc <- manual_section(res, "STCOX_BEGIN")
  expect_manual_output_match(sc, "Cox regression with Breslow method for ties")
  expect_manual_row_approx(sc, "No\\. of subjects\\s*=", 103, tol = 0, label = "cox subjects")
  expect_manual_row_approx(sc, "Number of obs\\s*=", 172, tol = 0, label = "cox obs")
  expect_manual_row_approx(sc, "No\\. of failures\\s*=", 75, tol = 0, label = "cox failures")
  expect_manual_row_approx(sc, "Time at risk\\s*=", 31938.1, tol = 0.1, label = "cox time at risk")
  expect_manual_row_approx(sc, "LR chi2\\(4\\)\\s*=", 17.56, tol = 0.05, label = "cox LR chi2")
  expect_manual_row_approx(sc, "Log likelihood\\s*=", -289.53378, tol = 1e-3, label = "cox ll")
  expect_manual_row_approx(sc, "Prob > chi2\\s*=", 0.0015, tol = 1e-4, label = "cox p")
  expect_manual_row_approx(sc, "^\\s*age\\s+", c(1.030224, 0.0143201, 2.14, 0.032, 1.002536, 1.058677), tol = 1e-3, label = "cox age")
  expect_manual_row_approx(sc, "^\\s*posttran\\s+", c(0.9787243, 0.3032597, -0.07, 0.945, 0.5332291, 1.796416), tol = 1e-3, label = "cox posttran")
  expect_manual_row_approx(sc, "^\\s*surgery\\s+", c(0.3738278, 0.163204, -2.25, 0.024, 0.1588759, 0.8796), tol = 1e-3, label = "cox surgery")
  expect_manual_row_approx(sc, "^\\s*year\\s+", c(0.8873107, 0.059808, -1.77, 0.076, 0.7775022, 1.012628), tol = 1e-3, label = "cox year")
})
