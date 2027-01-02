# Stata 19 Survival Analysis Reference Manual — stsum
# https://www.stata.com/manuals/ststsum.pdf
#
# Worked examples:
# - Single-failure data (page2.dta): stsum, stsum by(group), and r() stored results
# - Multiple-record data (stan3.dta): stsum, stsum by(posttran), stvary posttran
# - Multiple-failure data (mfail2.dta): st, stsum, stgen nf = nfailures(), stsum by(nf),
#   and replicated-process clock reset with newid and stsum by(nf)

test_that("ST manual 041 stsum: single-failure page2.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "page2.dta", clear',
      'stset, noshow',
      'display "SUM1_BEGIN"',
      'stsum',
      'display "RISK=" r(risk)',
      'display "IR=" r(ir)',
      'display "NSUB=" r(N_sub)',
      'display "P25=" r(p25)',
      'display "P50=" r(p50)',
      'display "P75=" r(p75)',
      'display "SUM2_BEGIN"',
      'stsum, by(group)'
    ),
    data = "page2"
  )

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "SUM1_BEGIN", "SUM2_BEGIN")
  expect_manual_row_approx(s1, "^\\s*Total\\s+", c(9118, 0.0039482, 40, 198, 232, 261), tol = 1e-4, label = "page2 total")
  expect_manual_num_approx(s1, "RISK", 9118, tol = 1e-4)
  expect_manual_num_approx(s1, "IR", 0.0039482, tol = 1e-6)
  expect_manual_num_approx(s1, "NSUB", 40, tol = 0)
  expect_manual_num_approx(s1, "P25", 198, tol = 1e-4)
  expect_manual_num_approx(s1, "P50", 232, tol = 1e-4)
  expect_manual_num_approx(s1, "P75", 261, tol = 1e-4)

  s2 <- manual_section(res, "SUM2_BEGIN")
  expect_manual_row_approx(s2, "^\\s*1\\s+", c(4095, 0.0041514, 19, 190, 216, 234), tol = 1e-4, label = "group 1")
  expect_manual_row_approx(s2, "^\\s*2\\s+", c(5023, 0.0037826, 21, 232, 233, 280), tol = 1e-4, label = "group 2")
  expect_manual_row_approx(s2, "^\\s*Total\\s+", c(9118, 0.0039482, 40, 198, 232, 261), tol = 1e-4, label = "group total")
})

test_that("ST manual 041 stsum: multiple-record stan3.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'display "SUM1_BEGIN"',
      'stsum',
      'display "SUM2_BEGIN"',
      'stsum, by(posttran) noshow',
      'stset, noshow',
      'display "VARY_BEGIN"',
      'stvary posttran'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "SUM1_BEGIN", "SUM2_BEGIN")
  expect_manual_output_match(s1, "Failure _d:\\s+died")
  expect_manual_output_match(s1, "Analysis time _t:\\s+t1")
  expect_manual_output_match(s1, "ID variable:\\s+id")
  expect_manual_row_approx(s1, "^\\s*Total\\s+", c(31938.1, 0.0023483, 103, 36, 100, 979), tol = 1e-1, label = "stan3 total")

  s2 <- manual_section(res, "SUM2_BEGIN", "VARY_BEGIN")
  expect_manual_output_no_match(s2, "Failure _d:")
  expect_manual_row_approx(s2, "^\\s*0\\s+", c(5936, 0.0050539, 103, 36, 149, 340), tol = 1e-4, label = "posttran 0")
  expect_manual_row_approx(s2, "^\\s*1\\s+", c(26002.1, 0.0017306, 69, 39, 96, 979), tol = 1e-1, label = "posttran 1")
  expect_manual_row_approx(s2, "^\\s*Total\\s+", c(31938.1, 0.0023483, 103, 36, 100, 979), tol = 1e-1, label = "posttran total")

  vs <- manual_section(res, "VARY_BEGIN")
  expect_manual_row_approx(vs, "^\\s*posttran\\s+", c(34, 69, 103, 0, 0), tol = 0, label = "stvary posttran")
})

test_that("ST manual 041 stsum: multiple-failure mfail2.dta and clock-reset match manual", {
  res <- run_manual_example(
    c(
      'use "mfail2.dta", clear',
      'display "ST_BEGIN"',
      'st',
      'display "SUM1_BEGIN"',
      'stsum',
      'display "SUM2_BEGIN"',
      'stgen nf = nfailures()',
      'stsum, by(nf)',
      'display "RESET_BEGIN"',
      'egen newid = group(id nf)',
      'sort newid t',
      'by newid: replace t = t - t0[1]',
      'by newid: generate newt0 = t0 - t0[1]',
      'stset t, failure(d) id(newid) time0(newt0)',
      'display "SUM3_BEGIN"',
      'stsum, by(nf)'
    ),
    data = "mfail2"
  )

  expect_identical(res$status, 0L, info = res$output)

  st_sec <- manual_section(res, "ST_BEGIN", "SUM1_BEGIN")
  expect_manual_output_match(st_sec, "->\\s*stset t, id\\(id\\) failure\\(d\\) time0\\(t0\\) exit\\(time \\.\\) noshow")

  s1 <- manual_section(res, "SUM1_BEGIN", "SUM2_BEGIN")
  expect_manual_row_approx(s1, "^\\s*Total\\s+", c(435444, 0.0018556, 926, 201, 420, 703), tol = 1e-4, label = "mfail2 total")

  s2 <- manual_section(res, "SUM2_BEGIN", "RESET_BEGIN")
  expect_manual_row_approx(s2, "^\\s*0\\s+", c(263746, 0.0020057, 926, 196, 399, 604), tol = 1e-4, label = "nf 0")
  expect_manual_row_approx(s2, "^\\s*1\\s+", c(121890, 0.0018131, 529, 252, 503, 816), tol = 1e-4, label = "nf 1")
  expect_manual_row_approx(s2, "^\\s*2\\s+", c(38807, 0.0014946, 221, 415, 687), tol = 1e-4, label = "nf 2")
  expect_manual_output_match(s2, "^\\s*2\\s*\\|?\\s+38,807\\s+\\.0014946\\s+221\\s+415\\s+687\\s+\\.")
  expect_manual_output_match(s2, "^\\s*3\\s*\\|?\\s+11,001\\s+0\\s+58\\s+\\.\\s+\\.\\s+\\.")
  expect_manual_row_approx(s2, "^\\s*Total\\s+", c(435444, 0.0018556, 926, 201, 420, 703), tol = 1e-4, label = "nf total")

  rs <- manual_section(res, "RESET_BEGIN", "SUM3_BEGIN")
  expect_manual_output_match(rs, "\\(808 real changes made\\)")
  expect_manual_output_match(rs, "1,734\\s+total observations")
  expect_manual_output_match(rs, "\\b0\\s+exclusions")
  expect_manual_output_match(rs, "1,734\\s+observations remaining, representing")
  expect_manual_output_match(rs, "1,734\\s+subjects")
  expect_manual_output_match(rs, "\\b808\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(rs, "435,444\\s+total analysis time at risk and under observation")
  expect_manual_row_approx(rs, "At risk from t\\s*=", 0, tol = 0, label = "reset at risk")
  expect_manual_row_approx(rs, "Earliest observed entry t\\s*=", 0, tol = 0, label = "reset earliest entry")
  expect_manual_row_approx(rs, "Last observed exit t\\s*=", 797, tol = 0, label = "reset last exit")

  s3 <- manual_section(res, "SUM3_BEGIN")
  expect_manual_output_match(s3, "Failure _d:\\s+d")
  expect_manual_output_match(s3, "Analysis time _t:\\s+t")
  expect_manual_output_match(s3, "ID variable:\\s+newid")
  expect_manual_row_approx(s3, "^\\s*0\\s+", c(263746, 0.0020057, 926, 196, 399, 604), tol = 1e-4, label = "reset nf 0")
  expect_manual_row_approx(s3, "^\\s*1\\s+", c(121890, 0.0018131, 529, 194, 384, 580), tol = 1e-4, label = "reset nf 1")
  expect_manual_row_approx(s3, "^\\s*2\\s+", c(38807, 0.0014946, 221, 210, 444, 562), tol = 1e-4, label = "reset nf 2")
  expect_manual_output_match(s3, "^\\s*3\\s*\\|?\\s+11,001\\s+0\\s+58\\s+\\.\\s+\\.\\s+\\.")
  expect_manual_row_approx(s3, "^\\s*Total\\s+", c(435444, 0.0018556, 1734, 201, 404, 602), tol = 1e-4, label = "reset nf total")
})
