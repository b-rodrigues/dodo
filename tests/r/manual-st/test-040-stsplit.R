# Stata 19 Survival Analysis Reference Manual — stsplit
# https://www.stata.com/manuals/ststsplit.pdf
#
# Worked examples:
# - Inline yr0/yr1 example: splitting on analysis time and on age with after(time=yrborn)
# - Example 1: Splitting on age (diet.dta)
# - Example 2: Splitting on age and time in study (Lexis expansion) (diet.dta)
# - Example 3: Explanatory variables that change with time (stanford.dta)
# - Example 4: Splitting on failure times to test PH assumption (ocancer.dta)
# - Example 5: Cox exactp regression vs. conditional logistic regression (cancer.dta)
# - Example 6: Joining data split with stsplit using stjoin (diet.dta)

test_that("ST manual 040 stsplit: inline yr0/yr1 analysis-time and age splits", {
  res <- run_manual_example(
    c(
      'display "AT_BEGIN"',
      'clear',
      'input id yr0 yr1 yrborn x1 event',
      '1 1990 1995 1960 5 52',
      '2 1993 1997 1964 3 47',
      'end',
      'stset yr1, id(id) origin(time yr0) failure(event==47)',
      'stsplit cat, at(2 4 6 8)',
      'order id _t0 _t yr0 yr1 yrborn x1 event _d cat',
      'list id-cat, sep(0)',
      'display "AGE_BEGIN"',
      'clear',
      'input id yr0 yr1 yrborn x1 event',
      '1 1990 1995 1960 5 52',
      '2 1993 1997 1964 3 47',
      'end',
      'stset yr1, id(id) origin(time yr0) failure(event==47)',
      'stsplit acat, at(30 32 34) after(time=yrborn)',
      'order id _t0 _t yr0 yr1 yrborn x1 event _d acat',
      'list id-acat, noobs sep(0)',
      'display "BOTH_BEGIN"',
      'stsplit cat, at(2 4 6 8)',
      'order id _t0 _t yr0 yr1 yrborn x1 event _d acat cat',
      'list id-cat, noobs sep(0)'
    )
  )

  expect_identical(res$status, 0L, info = res$output)

  at_sec <- manual_section(res, "AT_BEGIN", "AGE_BEGIN")
  expect_manual_output_match(at_sec, "\\(3 observations \\(episodes\\) created\\)")
  expect_manual_output_match(at_sec, "1\\.\\s+1\\s+0\\s+2\\s+1990\\s+1992\\s+1960\\s+5\\s+\\.\\s+0\\s+0")
  expect_manual_output_match(at_sec, "2\\.\\s+1\\s+2\\s+4\\s+1990\\s+1994\\s+1960\\s+5\\s+\\.\\s+0\\s+2")
  expect_manual_output_match(at_sec, "3\\.\\s+1\\s+4\\s+5\\s+1990\\s+1995\\s+1960\\s+5\\s+52\\s+0\\s+4")
  expect_manual_output_match(at_sec, "4\\.\\s+2\\s+0\\s+2\\s+1993\\s+1995\\s+1964\\s+3\\s+\\.\\s+0\\s+0")
  expect_manual_output_match(at_sec, "5\\.\\s+2\\s+2\\s+4\\s+1993\\s+1997\\s+1964\\s+3\\s+47\\s+1\\s+2")

  age_sec <- manual_section(res, "AGE_BEGIN", "BOTH_BEGIN")
  expect_manual_output_match(age_sec, "1\\s+0\\s+2\\s+1990\\s+1992\\s+1960\\s+5\\s+\\.\\s+0\\s+30")
  expect_manual_output_match(age_sec, "1\\s+2\\s+4\\s+1990\\s+1994\\s+1960\\s+5\\s+\\.\\s+0\\s+32")
  expect_manual_output_match(age_sec, "1\\s+4\\s+5\\s+1990\\s+1995\\s+1960\\s+5\\s+52\\s+0\\s+34")
  expect_manual_output_match(age_sec, "2\\s+0\\s+1\\s+1993\\s+1994\\s+1964\\s+3\\s+\\.\\s+0\\s+0")
  expect_manual_output_match(age_sec, "2\\s+1\\s+3\\s+1993\\s+1996\\s+1964\\s+3\\s+\\.\\s+0\\s+30")
  expect_manual_output_match(age_sec, "2\\s+3\\s+4\\s+1993\\s+1997\\s+1964\\s+3\\s+47\\s+1\\s+32")

  both_sec <- manual_section(res, "BOTH_BEGIN")
  expect_manual_output_match(both_sec, "1\\s+0\\s+2\\s+1990\\s+1992\\s+1960\\s+5\\s+\\.\\s+0\\s+30\\s+0")
  expect_manual_output_match(both_sec, "1\\s+2\\s+4\\s+1990\\s+1994\\s+1960\\s+5\\s+\\.\\s+0\\s+32\\s+2")
  expect_manual_output_match(both_sec, "1\\s+4\\s+5\\s+1990\\s+1995\\s+1960\\s+5\\s+52\\s+0\\s+34\\s+4")
  expect_manual_output_match(both_sec, "2\\s+0\\s+1\\s+1993\\s+1994\\s+1964\\s+3\\s+\\.\\s+0\\s+0\\s+0")
  expect_manual_output_match(both_sec, "2\\s+1\\s+2\\s+1993\\s+1995\\s+1964\\s+3\\s+\\.\\s+0\\s+30\\s+0")
  expect_manual_output_match(both_sec, "2\\s+2\\s+3\\s+1993\\s+1996\\s+1964\\s+3\\s+\\.\\s+0\\s+30\\s+2")
  expect_manual_output_match(both_sec, "2\\s+3\\s+4\\s+1993\\s+1997\\s+1964\\s+3\\s+47\\s+1\\s+32\\s+2")
})

test_that("ST manual 040 stsplit: Examples 1 and 2 diet.dta age and study-time splits", {
  res <- run_manual_example(
    c(
      'use "diet.dta", clear',
      'display "DESC_BEGIN"',
      'describe',
      'display "STSET_BEGIN"',
      'stset dox, failure(fail) origin(time dob) enter(time doe) scale(365.25) id(id)',
      'display "LIST1_BEGIN"',
      'list id dob doe dox fail _t0 _t if id==1 | id==34',
      'display "SPLIT1_BEGIN"',
      'stsplit ageband, at(40(10)70)',
      'list id _t0 _t ageband fail height if id==1 | id==34',
      'display "SPLIT2_BEGIN"',
      'stsplit timeband, at(0(5)25) after(time=doe)',
      'list id _t0 _t ageband fail if id==1 | id==34'
    ),
    data = "diet"
  )

  expect_identical(res$status, 0L, info = res$output)

  dsc <- manual_section(res, "DESC_BEGIN", "STSET_BEGIN")
  expect_manual_output_match(dsc, "Observations:\\s+337")
  expect_manual_output_match(dsc, "Variables:\\s+11")

  ss <- manual_section(res, "STSET_BEGIN", "LIST1_BEGIN")
  expect_manual_output_match(ss, "\\b337\\s+total observations")
  expect_manual_output_match(ss, "\\b0\\s+exclusions")
  expect_manual_output_match(ss, "\\b337\\s+observations remaining, representing")
  expect_manual_output_match(ss, "\\b337\\s+subjects")
  expect_manual_output_match(ss, "\\b80\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(ss, "4,603\\.669\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(ss, "At risk from t\\s*=", 0, tol = 0, label = "diet at risk")
  expect_manual_row_approx(ss, "Earliest observed entry t\\s*=", 30.07529, tol = 1e-4, label = "diet earliest entry")
  expect_manual_row_approx(ss, "Last observed exit t\\s*=", 69.99863, tol = 1e-4, label = "diet last exit")

  l1 <- manual_section(res, "LIST1_BEGIN", "SPLIT1_BEGIN")
  expect_manual_row_approx(l1, "^\\s*1\\.\\s+1\\s+04jan1915\\s+16aug1964\\s+01dec1976\\s+", c(0, 49.615332, 61.908282), tol = 1e-4, label = "diet id 1")
  expect_manual_row_approx(l1, "^\\s*34\\.\\s+34\\s+12jun1899\\s+16apr1959\\s+31dec1966\\s+", c(3, 59.841205, 67.550992), tol = 1e-4, label = "diet id 34")

  s1 <- manual_section(res, "SPLIT1_BEGIN", "SPLIT2_BEGIN")
  expect_manual_output_match(s1, "\\(418 observations \\(episodes\\) created\\)")
  expect_manual_output_match(s1, "1\\.\\s+1\\s+49\\.615332\\s+50\\s+40\\s+\\.\\s+175\\.387")
  expect_manual_output_match(s1, "2\\.\\s+1\\s+50\\s+60\\s+50\\s+\\.\\s+175\\.387")
  expect_manual_output_match(s1, "3\\.\\s+1\\s+60\\s+61\\.908282\\s+60\\s+0\\s+175\\.387")
  expect_manual_output_match(s1, "61\\.\\s+34\\s+59\\.841205\\s+60\\s+50\\s+\\.\\s+177\\.8")
  expect_manual_output_match(s1, "62\\.\\s+34\\s+60\\s+67\\.550992\\s+60\\s+3\\s+177\\.8")

  s2 <- manual_section(res, "SPLIT2_BEGIN")
  expect_manual_output_match(s2, "\\(767 observations \\(episodes\\) created\\)")
  expect_manual_output_match(s2, "1\\.\\s+1\\s+49\\.615332\\s+50\\s+40\\s+\\.")
  expect_manual_output_match(s2, "2\\.\\s+1\\s+50\\s+54\\.615332\\s+50\\s+\\.")
  expect_manual_output_match(s2, "3\\.\\s+1\\s+54\\.615332\\s+59\\.615332\\s+50\\s+\\.")
  expect_manual_output_match(s2, "4\\.\\s+1\\s+59\\.615332\\s+60\\s+50\\s+\\.")
  expect_manual_output_match(s2, "5\\.\\s+1\\s+60\\s+61\\.908282\\s+60\\s+0")
  expect_manual_output_match(s2, "111\\.\\s+34\\s+59\\.841205\\s+60\\s+50\\s+\\.")
  expect_manual_output_match(s2, "112\\.\\s+34\\s+60\\s+64\\.841205\\s+60\\s+\\.")
  expect_manual_output_match(s2, "113\\.\\s+34\\s+64\\.841205\\s+67\\.550992\\s+60\\s+3")
})

test_that("ST manual 040 stsplit: Example 3 stanford.dta time-varying posttran split", {
  res <- run_manual_example(
    c(
      'use "stanford.dta", clear',
      'generate enter = 320 - wait',
      'generate exit = 320 + stime',
      'display "STSET1_BEGIN"',
      'stset exit, enter(time enter) failure(died) id(id)',
      'display "SPLIT_BEGIN"',
      'stsplit posttran, at(0,320)',
      'replace posttran=0 if transplant==0',
      'replace posttran=1 if posttran==320',
      'generate t1 =_t - _t0',
      'list id enter exit _t0 _t posttran if id==16 | id==44',
      'display "STSET2_BEGIN"',
      'stset t1, failure(died) id(id)'
    ),
    data = "stanford"
  )

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "STSET1_BEGIN", "SPLIT_BEGIN")
  expect_manual_output_match(s1, "\\b103\\s+total observations")
  expect_manual_output_match(s1, "\\b103\\s+subjects")
  expect_manual_output_match(s1, "\\b75\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(s1, "34,589\\.1\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(s1, "At risk from t\\s*=", 0, tol = 0, label = "s1 at risk")
  expect_manual_row_approx(s1, "Earliest observed entry t\\s*=", 10, tol = 0, label = "s1 earliest entry")
  expect_manual_row_approx(s1, "Last observed exit t\\s*=", 2119, tol = 0, label = "s1 last exit")

  sp <- manual_section(res, "SPLIT_BEGIN", "STSET2_BEGIN")
  expect_manual_output_match(sp, "\\(69 observations \\(episodes\\) created\\)")
  expect_manual_output_match(sp, "\\(34 real changes made\\)")
  expect_manual_output_match(sp, "\\(69 real changes made\\)")
  expect_manual_row_approx(sp, "^\\s*41\\.\\s+", c(44, 320, 360, 320, 360, 0), tol = 0, label = "stanford id 44")
  expect_manual_row_approx(sp, "^\\s*110\\.\\s+", c(16, 292, 320, 292, 320, 0), tol = 0, label = "stanford id 16 pre")
  expect_manual_row_approx(sp, "^\\s*111\\.\\s+", c(16, 292, 628, 320, 628, 1), tol = 0, label = "stanford id 16 post")

  s2 <- manual_section(res, "STSET2_BEGIN")
  expect_manual_output_match(s2, "\\b172\\s+total observations")
  expect_manual_output_match(s2, "\\b0\\s+exclusions")
  expect_manual_output_match(s2, "\\b172\\s+observations remaining, representing")
  expect_manual_output_match(s2, "\\b103\\s+subjects")
  expect_manual_output_match(s2, "\\b75\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(s2, "31,938\\.1\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(s2, "At risk from t\\s*=", 0, tol = 0, label = "s2 at risk")
  expect_manual_row_approx(s2, "Earliest observed entry t\\s*=", 0, tol = 0, label = "s2 earliest entry")
  expect_manual_row_approx(s2, "Last observed exit t\\s*=", 1799, tol = 0, label = "s2 last exit")
})

test_that("ST manual 040 stsplit: Example 4 ocancer.dta split at failures + stcox", {
  res <- run_manual_example(
    c(
      'use "ocancer.dta", clear',
      'display "LIST_BEGIN"',
      'list patient time cens treat age rdisea in 1/6, separator(0)',
      'display "STSET_BEGIN"',
      'stset time, failure(cens) id(patient)',
      'display "COX1_BEGIN"',
      'stcox age treat, nolog nohr',
      'display "SPLIT_BEGIN"',
      'stsplit, at(failures)',
      'generate tage = age * _t',
      'display "COX2_BEGIN"',
      'stcox age treat tage, nolog nohr'
    ),
    data = "ocancer"
  )

  expect_identical(res$status, 0L, info = res$output)

  li <- manual_section(res, "LIST_BEGIN", "STSET_BEGIN")
  expect_manual_row_approx(li, "^\\s*1\\.\\s+", c(1, 156, 1, 1, 66, 2), tol = 0, label = "ocancer row 1")
  expect_manual_row_approx(li, "^\\s*2\\.\\s+", c(2, 1040, 0, 1, 38, 2), tol = 0, label = "ocancer row 2")
  expect_manual_row_approx(li, "^\\s*3\\.\\s+", c(3, 59, 1, 1, 72, 2), tol = 0, label = "ocancer row 3")
  expect_manual_row_approx(li, "^\\s*4\\.\\s+", c(4, 421, 0, 2, 53, 2), tol = 0, label = "ocancer row 4")
  expect_manual_row_approx(li, "^\\s*5\\.\\s+", c(5, 329, 1, 1, 43, 2), tol = 0, label = "ocancer row 5")
  expect_manual_row_approx(li, "^\\s*6\\.\\s+", c(6, 769, 0, 2, 59, 2), tol = 0, label = "ocancer row 6")

  ss <- manual_section(res, "STSET_BEGIN", "COX1_BEGIN")
  expect_manual_output_match(ss, "\\b26\\s+total observations")
  expect_manual_output_match(ss, "\\b26\\s+subjects")
  expect_manual_output_match(ss, "\\b12\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(ss, "15,588\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(ss, "Last observed exit t\\s*=", 1227, tol = 0, label = "ocancer last exit")

  c1 <- manual_section(res, "COX1_BEGIN", "SPLIT_BEGIN")
  expect_manual_output_match(c1, "Cox regression with no ties")
  expect_manual_row_approx(c1, "No\\. of subjects\\s*=", 26, tol = 0, label = "c1 subjects")
  expect_manual_row_approx(c1, "Number of obs\\s*=", 26, tol = 0, label = "c1 obs")
  expect_manual_row_approx(c1, "No\\. of failures\\s*=", 12, tol = 0, label = "c1 failures")
  expect_manual_row_approx(c1, "Time at risk\\s*=", 15588, tol = 0, label = "c1 tr")
  expect_manual_row_approx(c1, "LR chi2\\(2\\)\\s*=", 15.82, tol = 0.05, label = "c1 LR")
  expect_manual_row_approx(c1, "Log likelihood\\s*=", -27.073767, tol = 1e-3, label = "c1 ll")
  expect_manual_row_approx(c1, "Prob > chi2\\s*=", 0.0004, tol = 1e-4, label = "c1 p")
  expect_manual_row_approx(c1, "^\\s*age\\s+", c(0.1465698, 0.0458537, 3.20, 0.001, 0.0566982, 0.2364415), tol = 1e-3, label = "c1 age")
  expect_manual_row_approx(c1, "^\\s*treat\\s+", c(-0.7959324, 0.6329411, -1.26, 0.209, -2.036474, 0.4446094), tol = 1e-3, label = "c1 treat")

  sp <- manual_section(res, "SPLIT_BEGIN", "COX2_BEGIN")
  expect_manual_output_match(sp, "\\(12 failure times\\)")
  expect_manual_output_match(sp, "\\(218 observations \\(episodes\\) created\\)")

  c2 <- manual_section(res, "COX2_BEGIN")
  expect_manual_row_approx(c2, "No\\. of subjects\\s*=", 26, tol = 0, label = "c2 subjects")
  expect_manual_row_approx(c2, "Number of obs\\s*=", 244, tol = 0, label = "c2 obs")
  expect_manual_row_approx(c2, "No\\. of failures\\s*=", 12, tol = 0, label = "c2 failures")
  expect_manual_row_approx(c2, "Time at risk\\s*=", 15588, tol = 0, label = "c2 tr")
  expect_manual_row_approx(c2, "LR chi2\\(3\\)\\s*=", 16.36, tol = 0.05, label = "c2 LR")
  expect_manual_row_approx(c2, "Log likelihood\\s*=", -26.806607, tol = 1e-3, label = "c2 ll")
  expect_manual_row_approx(c2, "Prob > chi2\\s*=", 0.0010, tol = 1e-4, label = "c2 p")
  expect_manual_row_approx(c2, "^\\s*age\\s+", c(0.2156499, 0.1126093, 1.92, 0.055, -0.0050602, 0.43636), tol = 1e-3, label = "c2 age")
  expect_manual_row_approx(c2, "^\\s*treat\\s+", c(-0.6635945, 0.6695492, -0.99, 0.322, -1.975887, 0.6486978), tol = 1e-3, label = "c2 treat")
  expect_manual_row_approx(c2, "^\\s*tage\\s+", c(-0.0002031, 0.0002832, -0.72, 0.473, -0.0007582, 0.000352), tol = 1e-4, label = "c2 tage")
})

test_that("ST manual 040 stsplit: Example 5 cancer.dta stcox exactp vs clogit", {
  res <- run_manual_example(
    c(
      'use "cancer.dta", clear',
      'generate id =_n',
      'display "STSET_BEGIN"',
      'stset studytim, failure(died) id(id)',
      'display "COX_BEGIN"',
      'stcox age drug, nolog nohr exactp',
      'display "SPLIT_BEGIN"',
      'stsplit, at(failures) riskset(RS)',
      'display "CLOGIT_BEGIN"',
      'clogit _d age drug, group(RS) nolog'
    ),
    data = "cancer"
  )

  expect_identical(res$status, 0L, info = res$output)

  ss <- manual_section(res, "STSET_BEGIN", "COX_BEGIN")
  expect_manual_output_match(ss, "\\b48\\s+total observations")
  expect_manual_output_match(ss, "\\b48\\s+subjects")
  expect_manual_output_match(ss, "\\b31\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(ss, "\\b744\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(ss, "Last observed exit t\\s*=", 39, tol = 0, label = "cancer last exit")

  cx <- manual_section(res, "COX_BEGIN", "SPLIT_BEGIN")
  expect_manual_output_match(cx, "Cox regression with exact partial likelihood method for ties")
  expect_manual_row_approx(cx, "No\\. of subjects\\s*=", 48, tol = 0, label = "cox subjects")
  expect_manual_row_approx(cx, "Number of obs\\s*=", 48, tol = 0, label = "cox obs")
  expect_manual_row_approx(cx, "No\\. of failures\\s*=", 31, tol = 0, label = "cox failures")
  expect_manual_row_approx(cx, "Time at risk\\s*=", 744, tol = 0, label = "cox tr")
  expect_manual_row_approx(cx, "LR chi2\\(2\\)\\s*=", 38.13, tol = 0.05, label = "cox LR")
  expect_manual_row_approx(cx, "Log likelihood\\s*=", -73.10556, tol = 1e-3, label = "cox ll")
  expect_manual_row_approx(cx, "Prob > chi2\\s*=", 0.0000, tol = 1e-4, label = "cox p")
  expect_manual_row_approx(cx, "^\\s*age\\s+", c(0.1169906, 0.0374955, 3.12, 0.002, 0.0435008, 0.1904805), tol = 1e-3, label = "cox age")
  expect_manual_row_approx(cx, "^\\s*drug\\s+", c(-1.664873, 0.3437487, -4.84, 0.000, -2.338608, -0.9911376), tol = 1e-3, label = "cox drug")

  sp <- manual_section(res, "SPLIT_BEGIN", "CLOGIT_BEGIN")
  expect_manual_output_match(sp, "\\(21 failure times\\)")
  expect_manual_output_match(sp, "\\(534 observations \\(episodes\\) created\\)")

  cl <- manual_section(res, "CLOGIT_BEGIN")
  expect_manual_output_match(cl, "note: multiple positive outcomes within groups encountered\\.")
  expect_manual_output_match(cl, "Conditional \\(fixed-effects\\) logistic regression")
  expect_manual_row_approx(cl, "Number of obs\\s*=", 573, tol = 0, label = "clogit obs")
  expect_manual_row_approx(cl, "LR chi2\\(2\\)\\s*=", 38.13, tol = 0.05, label = "clogit LR")
  expect_manual_row_approx(cl, "Prob > chi2\\s*=", 0.0000, tol = 1e-4, label = "clogit p")
  expect_manual_row_approx(cl, "Log likelihood\\s*=", -73.10556, tol = 1e-3, label = "clogit ll")
  expect_manual_row_approx(cl, "Pseudo R2\\s*=", 0.2069, tol = 1e-3, label = "clogit R2")
  expect_manual_row_approx(cl, "^\\s*age\\s+", c(0.1169906, 0.0374955, 3.12, 0.002, 0.0435008, 0.1904805), tol = 1e-3, label = "clogit age")
  expect_manual_row_approx(cl, "^\\s*drug\\s+", c(-1.664873, 0.3437487, -4.84, 0.000, -2.338608, -0.9911376), tol = 1e-3, label = "clogit drug")
})

test_that("ST manual 040 stsplit: Example 6 diet.dta stjoin after stsplit", {
  res <- run_manual_example(
    c(
      'use "diet.dta", clear',
      'stset dox, failure(fail) origin(time dob) enter(time doe) scale(365.25) id(id)',
      'display "SPLIT_BEGIN"',
      'stsplit ageband, at(40(10)70)',
      'display "JOIN1_BEGIN"',
      'stjoin',
      'display "JOIN2_BEGIN"',
      'drop ageband',
      'stjoin'
    ),
    data = "diet"
  )

  expect_identical(res$status, 0L, info = res$output)

  sp <- manual_section(res, "SPLIT_BEGIN", "JOIN1_BEGIN")
  expect_manual_output_match(sp, "\\(418 observations \\(episodes\\) created\\)")

  j1 <- manual_section(res, "JOIN1_BEGIN", "JOIN2_BEGIN")
  expect_manual_output_match(j1, "\\(option censored\\(0\\) assumed\\)")
  expect_manual_output_match(j1, "\\(no observations eliminated\\)")

  j2 <- manual_section(res, "JOIN2_BEGIN")
  expect_manual_output_match(j2, "\\(option censored\\(0\\) assumed\\)")
  expect_manual_output_match(j2, "\\(418 observations eliminated\\)")
})
