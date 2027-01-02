# Stata 19 Survival Analysis Reference Manual — stgen
# https://www.stata.com/manuals/ststgen.pdf
#
# Worked examples:
# - Inline function tables: nfailures(), ngaps(), gaplen(), and ever(bp<100)
# - Example 1: Dropping gap subjects with hasgap(), stratifying by nfailures(),
#   and fitting stratified Cox model (mrmf.dta)

test_that("ST manual 020 stgen: inline nfailures(), ngaps(), gaplen(), and ever() examples", {
  res <- run_manual_example(
    c(
      'display "NFAIL_BEGIN"',
      'clear',
      'input id time0 time1 fail x',
      '93 0 20 0 1',
      '93 20 30 1 1',
      '93 30 40 1 2',
      '93 40 60 0 1',
      '93 60 70 0 2',
      '93 70 80 1 1',
      'end',
      'stset time1, id(id) time0(time0) failure(fail) exit(time .)',
      'stgen nfail = nfailures()',
      'list id time0 time1 fail x nfail, noobs sep(0)',
      'display "GAP_BEGIN"',
      'clear',
      'input id time0 time1 fail x',
      '94 10 30 0 1',
      '94 30 40 0 2',
      '94 50 60 0 1',
      '94 60 70 0 2',
      '94 82 90 1 1',
      'end',
      'stset time1, id(id) time0(time0) failure(fail)',
      'stgen ngap = ngaps()',
      'stgen gl = gaplen()',
      'list id time0 time1 fail x ngap gl, noobs sep(0)',
      'display "EVER_BEGIN"',
      'clear',
      'input id t d bp',
      '27 30 0 90',
      '27 50 0 110',
      '27 60 1 85',
      '28 11 0 120',
      '28 40 1 130',
      'end',
      'stset t, failure(d) id(id)',
      'stgen everlow = ever(bp<100)',
      'list id t d bp everlow, noobs sep(0)'
    )
  )

  expect_identical(res$status, 0L, info = res$output)

  nf <- manual_section(res, "NFAIL_BEGIN", "GAP_BEGIN")
  expect_manual_row_approx(nf, "^\\s*93\\s+0\\s+20\\s+", c(0, 1, 0), tol = 0, label = "nfail row 1")
  expect_manual_row_approx(nf, "^\\s*93\\s+20\\s+30\\s+", c(1, 1, 0), tol = 0, label = "nfail row 2")
  expect_manual_row_approx(nf, "^\\s*93\\s+30\\s+40\\s+", c(1, 2, 1), tol = 0, label = "nfail row 3")
  expect_manual_row_approx(nf, "^\\s*93\\s+40\\s+60\\s+", c(0, 1, 2), tol = 0, label = "nfail row 4")
  expect_manual_row_approx(nf, "^\\s*93\\s+60\\s+70\\s+", c(0, 2, 2), tol = 0, label = "nfail row 5")
  expect_manual_row_approx(nf, "^\\s*93\\s+70\\s+80\\s+", c(1, 1, 2), tol = 0, label = "nfail row 6")

  gp <- manual_section(res, "GAP_BEGIN", "EVER_BEGIN")
  expect_manual_row_approx(gp, "^\\s*94\\s+10\\s+30\\s+", c(0, 1, 0, 0), tol = 0, label = "gap row 1")
  expect_manual_row_approx(gp, "^\\s*94\\s+30\\s+40\\s+", c(0, 2, 0, 0), tol = 0, label = "gap row 2")
  expect_manual_row_approx(gp, "^\\s*94\\s+50\\s+60\\s+", c(0, 1, 1, 10), tol = 0, label = "gap row 3")
  expect_manual_row_approx(gp, "^\\s*94\\s+60\\s+70\\s+", c(0, 2, 1, 0), tol = 0, label = "gap row 4")
  expect_manual_row_approx(gp, "^\\s*94\\s+82\\s+90\\s+", c(1, 1, 2, 12), tol = 0, label = "gap row 5")

  ev <- manual_section(res, "EVER_BEGIN")
  expect_manual_row_approx(ev, "^\\s*27\\s+30\\s+", c(0, 90, 1), tol = 0, label = "ever row 1")
  expect_manual_row_approx(ev, "^\\s*27\\s+50\\s+", c(0, 110, 1), tol = 0, label = "ever row 2")
  expect_manual_row_approx(ev, "^\\s*27\\s+60\\s+", c(1, 85, 1), tol = 0, label = "ever row 3")
  expect_manual_row_approx(ev, "^\\s*28\\s+11\\s+", c(0, 120, 0), tol = 0, label = "ever row 4")
  expect_manual_row_approx(ev, "^\\s*28\\s+40\\s+", c(1, 130, 0), tol = 0, label = "ever row 5")
})

test_that("ST manual 020 stgen: Example 1 mrmf.dta hasgap, nfailures, stratified stcox", {
  res <- run_manual_example(
    c(
      'use "mrmf.dta", clear',
      'display "ST_BEGIN"',
      'st',
      'display "DESC_BEGIN"',
      'stdescribe',
      'display "DROP_BEGIN"',
      'stgen hg = hasgap()',
      'drop if hg',
      'stgen nf = nfailures()',
      'generate byte group = nf>0',
      'display "COX_BEGIN"',
      'stcox x1 x2, strata(group) vce(robust)'
    ),
    data = "mrmf"
  )

  expect_identical(res$status, 0L, info = res$output)

  st_sec <- manual_section(res, "ST_BEGIN", "DESC_BEGIN")
  expect_manual_output_match(st_sec, "->\\s*stset t, id\\(id\\) failure\\(d\\) time0\\(t0\\) exit\\(time \\.\\) noshow")
  expect_manual_output_match(st_sec, "ID variable:\\s+id")
  expect_manual_output_match(st_sec, "Failure event:\\s+d!=0 & d<\\.")
  expect_manual_output_match(st_sec, "Observed time interval:\\s+\\(t0, t\\]")
  expect_manual_output_match(st_sec, "Exit on or before:\\s+time \\.")

  desc_sec <- manual_section(res, "DESC_BEGIN", "DROP_BEGIN")
  expect_manual_row_approx(desc_sec, "Number of subjects\\s+", 926, tol = 0, label = "subjects")
  expect_manual_row_approx(desc_sec, "Number of records\\s+", c(1734, 1.87257, 1, 2, 4), tol = 1e-4, label = "records")
  expect_manual_row_approx(desc_sec, "Entry time \\(first\\)\\s+", c(0, 0, 0, 0), tol = 0, label = "entry")
  expect_manual_row_approx(desc_sec, "Exit time \\(final\\)\\s+", c(470.6857, 1, 477, 960), tol = 1e-3, label = "exit")
  expect_manual_row_approx(desc_sec, "Subjects with gap\\s+", 6, tol = 0, label = "subj gap")
  expect_manual_row_approx(desc_sec, "Time on gap\\s+", c(411, 68.5, 16, 57.5, 133), tol = 1e-4, label = "time gap")
  expect_manual_row_approx(desc_sec, "Time at risk\\s+", c(435444, 470.2419, 1, 477, 960), tol = 1e-3, label = "tr")
  expect_manual_row_approx(desc_sec, "Failures\\s+", c(808, 0.8725702, 0, 1, 3), tol = 1e-5, label = "fail")

  drop_sec <- manual_section(res, "DROP_BEGIN", "COX_BEGIN")
  expect_manual_output_match(drop_sec, "\\(14 observations deleted\\)")

  cox_sec <- manual_section(res, "COX_BEGIN")
  expect_manual_output_match(cox_sec, "Stratified Cox regression with Breslow method for ties")
  expect_manual_output_match(cox_sec, "Strata variable:\\s+group")
  expect_manual_row_approx(cox_sec, "No\\. of subjects\\s*=", 920, tol = 0, label = "cox subjects")
  expect_manual_row_approx(cox_sec, "Number of obs\\s*=", 1720, tol = 0, label = "cox obs")
  expect_manual_row_approx(cox_sec, "No\\. of failures\\s*=", 800, tol = 0, label = "cox failures")
  expect_manual_row_approx(cox_sec, "Time at risk\\s*=", 432153, tol = 0, label = "cox time at risk")
  expect_manual_row_approx(cox_sec, "Wald chi2\\(2\\)\\s*=", 102.78, tol = 0.05, label = "cox Wald")
  expect_manual_row_approx(cox_sec, "Log pseudolikelihood\\s*=", -4444.4596, tol = 1e-3, label = "cox ll")
  expect_manual_row_approx(cox_sec, "Prob > chi2\\s*=", 0.0000, tol = 1e-4, label = "cox p")
  expect_manual_output_match(cox_sec, "920 clusters in id")
  expect_manual_row_approx(cox_sec, "^\\s*x1\\s+", c(2.087903, 0.1961725, 7.84, 0.000, 1.736738, 2.510074), tol = 1e-3, label = "cox x1")
  expect_manual_row_approx(cox_sec, "^\\s*x2\\s+", c(0.2765613, 0.052277, -6.80, 0.000, 0.1909383, 0.4005806), tol = 1e-3, label = "cox x2")
})
