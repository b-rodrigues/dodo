# Stata 19 Survival Analysis Reference Manual — sttocc
# https://www.stata.com/manuals/ststtocc.pdf
#
# Worked example:
# - Example 1: Creating a nested case-control study (diet.dta) with
#   set seed 9123456, sttocc, match(job) n(5) nodots, describe, and clogit
#
# Note: Stata's closed-source sttocc.ado RNG call sequence is not replicated, so
# exact randomly sampled control IDs are verified via risk-set, matching, and
# deterministic-repeatability invariants rather than fixed control ID numbers.

test_that("ST manual 042 sttocc: Example 1 diet.dta nested case-control study invariants and clogit", {
  cmd <- c(
    'use "diet.dta", clear',
    'display "STSET_BEGIN"',
    'stset dox, failure(fail) enter(time doe) id(id) origin(time dob) scale(365.25)',
    'set seed 9123456',
    'display "STTOCC_BEGIN"',
    'sttocc, match(job) n(5) nodots',
    'display "DESC_BEGIN"',
    'describe',
    'gen ageentry=(doe-dob)/365.25',
    'gen ageexit=(dox-dob)/365.25',
    'sort _set _case id',
    'display "CHECK_BEGIN"',
    'count if _case == 1',
    'display "NCASES=" r(N)',
    'count if _case == 0',
    'display "NCTRL=" r(N)',
    'bysort _set: egen n_in_set = count(_case)',
    'count if n_in_set != 6',
    'display "BAD_SET=" r(N)',
    'bysort _set: egen case_job = max(cond(_case == 1, job, .))',
    'bysort _set: egen case_id = max(cond(_case == 1, id, .))',
    'count if _case == 0 & job != case_job',
    'display "BAD_JOB=" r(N)',
    'count if _case == 0 & id == case_id',
    'display "SELF_MATCH=" r(N)',
    'count if _case == 0 & !(ageentry < _time & _time <= ageexit + 1e-6)',
    'display "BAD_RISKSET=" r(N)',
    'display "LIST_CASES_BEGIN"',
    'list _set id _case _time ageentry ageexit job if _case == 1 & (_set == 1 | _set == 2 | _set == 80), noobs',
    'display "CLOGIT_BEGIN"',
    'clogit _case hienergy, group(_set) or'
  )

  res <- run_manual_example(cmd, data = "diet")
  expect_identical(res$status, 0L, info = res$output)

  ss <- manual_section(res, "STSET_BEGIN", "STTOCC_BEGIN")
  expect_manual_output_match(ss, "\\b337\\s+total observations")
  expect_manual_output_match(ss, "\\b0\\s+exclusions")
  expect_manual_output_match(ss, "\\b337\\s+observations remaining, representing")
  expect_manual_output_match(ss, "\\b337\\s+subjects")
  expect_manual_output_match(ss, "\\b80\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(ss, "4,603\\.669\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(ss, "At risk from t\\s*=", 0, tol = 0, label = "diet at risk")
  expect_manual_row_approx(ss, "Earliest observed entry t\\s*=", 30.07529, tol = 1e-4, label = "diet earliest entry")
  expect_manual_row_approx(ss, "Last observed exit t\\s*=", 69.99863, tol = 1e-4, label = "diet last exit")

  st <- manual_section(res, "STTOCC_BEGIN", "DESC_BEGIN")
  expect_manual_output_match(st, "note: 2 sets of tied failure times detected; splitting at random\\.")
  expect_manual_output_match(st, "Matching for:\\s+job")
  expect_manual_output_match(st, "Sampling 5 controls for each of 80 cases")
  expect_manual_output_match(st, "_case\\s+Case-control indicator")
  expect_manual_output_match(st, "_set\\s+Case-control ID")
  expect_manual_output_match(st, "_time\\s+Analysis time of the case's failure")

  ds <- manual_section(res, "DESC_BEGIN", "CHECK_BEGIN")
  expect_manual_output_match(ds, "Observations:\\s+480")
  expect_manual_output_match(ds, "Variables:\\s+14")
  expect_manual_output_match(ds, "Sorted by:\\s+_set _case")

  chk <- manual_section(res, "CHECK_BEGIN", "LIST_CASES_BEGIN")
  expect_manual_num_approx(chk, "NCASES", 80, tol = 0)
  expect_manual_num_approx(chk, "NCTRL", 400, tol = 0)
  expect_manual_num_approx(chk, "BAD_SET", 0, tol = 0)
  expect_manual_num_approx(chk, "BAD_JOB", 0, tol = 0)
  expect_manual_num_approx(chk, "SELF_MATCH", 0, tol = 0)
  expect_manual_num_approx(chk, "BAD_RISKSET", 0, tol = 0)

  lc <- manual_section(res, "LIST_CASES_BEGIN", "CLOGIT_BEGIN")
  expect_manual_row_approx(lc, "^\\s*1\\s+90\\s+1\\s+", c(42.57358, 31.4141, 42.57358, 0), tol = 1e-4, label = "set 1 case")
  expect_manual_row_approx(lc, "^\\s*2\\s+196\\s+1\\s+", c(47.8987, 45.46475, 47.8987, 2), tol = 1e-4, label = "set 2 case")
  expect_manual_row_approx(lc, "^\\s*80\\s+108\\s+1\\s+", c(68.596851, 55.72074, 68.59686, 1), tol = 1e-4, label = "set 80 case")

  cl <- manual_section(res, "CLOGIT_BEGIN")
  expect_manual_output_match(cl, "Conditional \\(fixed-effects\\) logistic regression")
  expect_manual_row_approx(cl, "Number of obs\\s*=", 480, tol = 0, label = "clogit obs")
  expect_manual_row_approx(cl, "^\\s*hienergy\\s+", c(0.8, 0.25), tol = 0.6, label = "clogit hienergy OR sanity")

  # Deterministic repeatability with identical seed
  res2 <- run_manual_example(cmd, data = "diet")
  expect_identical(res2$status, 0L, info = res2$output)
  cl2 <- manual_section(res2, "CLOGIT_BEGIN")
  expect_identical(cl2$output, cl$output)
})
