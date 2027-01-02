# Stata 19 Survival Analysis Reference Manual — stdescribe
# https://www.stata.com/manuals/ststdescribe.pdf
#
# Worked examples:
# - Single-record survival data (page2.dta)
# - Multiple-record Stanford heart transplant data (stan3.dta), overall and if !transplant / if transplant
# - Multiple-failure data with gaps (mfail2.dta)

test_that("ST manual 018 stdescribe: single-record page2.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "page2.dta", clear',
      'display "DESC_BEGIN"',
      'stdescribe',
      'display "NSUB=" r(N_sub)',
      'display "NTOT=" r(N_total)',
      'display "NMIN=" r(N_min)',
      'display "NMEAN=" r(N_mean)',
      'display "NMED=" r(N_med)',
      'display "NMAX=" r(N_max)',
      'display "T0MIN=" r(t0_min)',
      'display "T0MEAN=" r(t0_mean)',
      'display "T0MED=" r(t0_med)',
      'display "T0MAX=" r(t0_max)',
      'display "T1MIN=" r(t1_min)',
      'display "T1MEAN=" r(t1_mean)',
      'display "T1MED=" r(t1_med)',
      'display "T1MAX=" r(t1_max)',
      'display "NGAP=" r(N_gap)',
      'display "TR=" r(tr)',
      'display "TRMIN=" r(tr_min)',
      'display "TRMEAN=" r(tr_mean)',
      'display "TRMED=" r(tr_med)',
      'display "TRMAX=" r(tr_max)',
      'display "NFAIL=" r(N_fail)',
      'display "FMIN=" r(f_min)',
      'display "FMEAN=" r(f_mean)',
      'display "FMED=" r(f_med)',
      'display "FMAX=" r(f_max)'
    ),
    data = "page2"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "DESC_BEGIN")
  expect_manual_output_match(sec, "Failure _d:\\s+dead")
  expect_manual_output_match(sec, "Analysis time _t:\\s+time")
  expect_manual_row_approx(sec, "Number of subjects\\s+", 40, tol = 0, label = "subjects")
  expect_manual_row_approx(sec, "Number of records\\s+", c(40, 1, 1, 1, 1), tol = 0, label = "records")
  expect_manual_row_approx(sec, "Entry time \\(first\\)\\s+", c(0, 0, 0, 0), tol = 0, label = "entry")
  expect_manual_row_approx(sec, "Exit time \\(final\\)\\s+", c(227.95, 142, 231, 344), tol = 1e-2, label = "exit")
  expect_manual_row_approx(sec, "Subjects with gap\\s+", 0, tol = 0, label = "subj gap")
  expect_manual_row_approx(sec, "Time on gap\\s+", 0, tol = 0, label = "time gap")
  expect_manual_row_approx(sec, "Time at risk\\s+", c(9118, 227.95, 142, 231, 344), tol = 1e-2, label = "time at risk")
  expect_manual_row_approx(sec, "Failures\\s+", c(36, 0.9, 0, 1, 1), tol = 1e-4, label = "failures")

  expect_manual_num_approx(sec, "NSUB", 40, tol = 0)
  expect_manual_num_approx(sec, "NTOT", 40, tol = 0)
  expect_manual_num_approx(sec, "NMIN", 1, tol = 0)
  expect_manual_num_approx(sec, "NMEAN", 1, tol = 1e-6)
  expect_manual_num_approx(sec, "NMED", 1, tol = 0)
  expect_manual_num_approx(sec, "NMAX", 1, tol = 0)
  expect_manual_num_approx(sec, "T0MIN", 0, tol = 0)
  expect_manual_num_approx(sec, "T0MEAN", 0, tol = 1e-6)
  expect_manual_num_approx(sec, "T0MED", 0, tol = 0)
  expect_manual_num_approx(sec, "T0MAX", 0, tol = 0)
  expect_manual_num_approx(sec, "T1MIN", 142, tol = 0)
  expect_manual_num_approx(sec, "T1MEAN", 227.95, tol = 1e-2)
  expect_manual_num_approx(sec, "T1MED", 231, tol = 1e-4)
  expect_manual_num_approx(sec, "T1MAX", 344, tol = 0)
  expect_manual_num_approx(sec, "NGAP", 0, tol = 0)
  expect_manual_num_approx(sec, "TR", 9118, tol = 1e-4)
  expect_manual_num_approx(sec, "TRMIN", 142, tol = 0)
  expect_manual_num_approx(sec, "TRMEAN", 227.95, tol = 1e-2)
  expect_manual_num_approx(sec, "TRMED", 231, tol = 1e-4)
  expect_manual_num_approx(sec, "TRMAX", 344, tol = 0)
  expect_manual_num_approx(sec, "NFAIL", 36, tol = 0)
  expect_manual_num_approx(sec, "FMIN", 0, tol = 0)
  expect_manual_num_approx(sec, "FMEAN", 0.9, tol = 1e-4)
  expect_manual_num_approx(sec, "FMED", 1, tol = 0)
  expect_manual_num_approx(sec, "FMAX", 1, tol = 0)
})

test_that("ST manual 018 stdescribe: multiple-record stan3.dta overall and by transplant", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'display "ALL_BEGIN"',
      'stdescribe',
      'stset, noshow',
      'display "NO_TR_BEGIN"',
      'stdescribe if !transplant',
      'display "TR_BEGIN"',
      'stdescribe if transplant'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  all_sec <- manual_section(res, "ALL_BEGIN", "NO_TR_BEGIN")
  expect_manual_output_match(all_sec, "Failure _d:\\s+died")
  expect_manual_output_match(all_sec, "Analysis time _t:\\s+t1")
  expect_manual_output_match(all_sec, "ID variable:\\s+id")
  expect_manual_row_approx(all_sec, "Number of subjects\\s+", 103, tol = 0, label = "all subjects")
  expect_manual_row_approx(all_sec, "Number of records\\s+", c(172, 1.669903, 1, 2, 2), tol = 1e-5, label = "all records")
  expect_manual_row_approx(all_sec, "Entry time \\(first\\)\\s+", c(0, 0, 0, 0), tol = 0, label = "all entry")
  expect_manual_row_approx(all_sec, "Exit time \\(final\\)\\s+", c(310.0786, 1, 90, 1799), tol = 1e-3, label = "all exit")
  expect_manual_row_approx(all_sec, "Subjects with gap\\s+", 0, tol = 0, label = "all subj gap")
  expect_manual_row_approx(all_sec, "Time on gap\\s+", 0, tol = 0, label = "all time gap")
  expect_manual_row_approx(all_sec, "Time at risk\\s+", c(31938.1, 310.0786, 1, 90, 1799), tol = 1e-1, label = "all tr")
  expect_manual_row_approx(all_sec, "Failures\\s+", c(75, 0.7281553, 0, 1, 1), tol = 1e-5, label = "all fail")

  notr <- manual_section(res, "NO_TR_BEGIN", "TR_BEGIN")
  expect_manual_output_no_match(notr, "Failure _d:")
  expect_manual_row_approx(notr, "Number of subjects\\s+", 34, tol = 0, label = "notr subjects")
  expect_manual_row_approx(notr, "Number of records\\s+", c(34, 1, 1, 1, 1), tol = 0, label = "notr records")
  expect_manual_row_approx(notr, "Entry time \\(first\\)\\s+", c(0, 0, 0, 0), tol = 0, label = "notr entry")
  expect_manual_row_approx(notr, "Exit time \\(final\\)\\s+", c(96.61765, 1, 21, 1400), tol = 1e-4, label = "notr exit")
  expect_manual_row_approx(notr, "Subjects with gap\\s+", 0, tol = 0, label = "notr subj gap")
  expect_manual_row_approx(notr, "Time on gap\\s+", 0, tol = 0, label = "notr time gap")
  expect_manual_row_approx(notr, "Time at risk\\s+", c(3285, 96.61765, 1, 21, 1400), tol = 1e-4, label = "notr tr")
  expect_manual_row_approx(notr, "Failures\\s+", c(30, 0.8823529, 0, 1, 1), tol = 1e-5, label = "notr fail")

  tr <- manual_section(res, "TR_BEGIN")
  expect_manual_output_no_match(tr, "Failure _d:")
  expect_manual_row_approx(tr, "Number of subjects\\s+", 69, tol = 0, label = "tr subjects")
  expect_manual_row_approx(tr, "Number of records\\s+", c(138, 2, 2, 2, 2), tol = 0, label = "tr records")
  expect_manual_row_approx(tr, "Entry time \\(first\\)\\s+", c(0, 0, 0, 0), tol = 0, label = "tr entry")
  expect_manual_row_approx(tr, "Exit time \\(final\\)\\s+", c(415.2623, 5.1, 207, 1799), tol = 1e-3, label = "tr exit")
  expect_manual_row_approx(tr, "Subjects with gap\\s+", 0, tol = 0, label = "tr subj gap")
  expect_manual_row_approx(tr, "Time on gap\\s+", 0, tol = 0, label = "tr time gap")
  expect_manual_row_approx(tr, "Time at risk\\s+", c(28653.1, 415.2623, 5.1, 207, 1799), tol = 1e-1, label = "tr tr")
  expect_manual_row_approx(tr, "Failures\\s+", c(45, 0.6521739, 0, 1, 1), tol = 1e-5, label = "tr fail")
})

test_that("ST manual 018 stdescribe: multiple-failure mfail2.dta with gaps matches manual", {
  res <- run_manual_example(
    c(
      'use "mfail2.dta", clear',
      'display "MF_BEGIN"',
      'stdescribe',
      'display "GAP=" r(gap)',
      'display "GAPMEAN=" r(gap_mean)',
      'display "GAPMIN=" r(gap_min)',
      'display "GAPMED=" r(gap_med)',
      'display "GAPMAX=" r(gap_max)'
    ),
    data = "mfail2"
  )

  expect_identical(res$status, 0L, info = res$output)

  sec <- manual_section(res, "MF_BEGIN")
  expect_manual_row_approx(sec, "Number of subjects\\s+", 926, tol = 0, label = "mf subjects")
  expect_manual_row_approx(sec, "Number of records\\s+", c(1734, 1.87257, 1, 2, 4), tol = 1e-4, label = "mf records")
  expect_manual_row_approx(sec, "Entry time \\(first\\)\\s+", c(0, 0, 0, 0), tol = 0, label = "mf entry")
  expect_manual_row_approx(sec, "Exit time \\(final\\)\\s+", c(470.6857, 1, 477, 960), tol = 1e-3, label = "mf exit")
  expect_manual_row_approx(sec, "Subjects with gap\\s+", 6, tol = 0, label = "mf subj gap")
  expect_manual_row_approx(sec, "Time on gap\\s+", c(411, 68.5, 16, 57.5, 133), tol = 1e-4, label = "mf time gap")
  expect_manual_row_approx(sec, "Time at risk\\s+", c(435444, 470.2419, 1, 477, 960), tol = 1e-3, label = "mf tr")
  expect_manual_row_approx(sec, "Failures\\s+", c(808, 0.8725702, 0, 1, 3), tol = 1e-5, label = "mf fail")

  expect_manual_num_approx(sec, "GAP", 411, tol = 0)
  expect_manual_num_approx(sec, "GAPMEAN", 68.5, tol = 1e-4)
  expect_manual_num_approx(sec, "GAPMIN", 16, tol = 0)
  expect_manual_num_approx(sec, "GAPMED", 57.5, tol = 1e-4)
  expect_manual_num_approx(sec, "GAPMAX", 133, tol = 0)
})
