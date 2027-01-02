# Stata 19 Survival Analysis Reference Manual — stci
# https://www.stata.com/manuals/ststci.pdf
#
# Worked examples:
# - Single-failure data: page2.dta (median, by, p(25), sts graph, rmean, emean, emean graph)
# - Multiple-record single-failure data: stan3.dta (stci, by(posttran), stvary posttran)
# - Multiple-failure data: mfail2.dta (stci, stgen nf, by(nf), reset clock, stci by(nf), rmean by(nf))

test_that("ST manual 012 stci: single-failure data page2.dta match manual", {
  res <- run_manual_example(
    c(
      'use "page2.dta", clear',
      'stset, noshow',
      'display "MED_BEGIN"',
      'stci',
      'display "MED_R N_sub=" r(N_sub) " p50=" r(p50) " se=" r(se) " lb=" r(lb) " ub=" r(ub)',
      'display "MEDBY_BEGIN"',
      'stci, by(group)',
      'display "P25_BEGIN"',
      'stci, p(25)',
      'display "P25_R p25=" r(p25) " se=" r(se) " lb=" r(lb) " ub=" r(ub)',
      'display "P25BY_BEGIN"',
      'stci, p(25) by(group)',
      'display "GRAPH_BEGIN"',
      'sts graph, by(group)',
      'graph export "stci_page2_km.svg", replace',
      'display "RMEAN_BEGIN"',
      'stci, rmean by(group)',
      'display "EMEAN_BEGIN"',
      'stci, emean',
      'display "EMEAN_R emean=" r(emean)',
      'display "EMEANG_BEGIN"',
      'stci, emean graph',
      'graph export "stci_page2_emean.svg", replace'
    ),
    data = "page2"
  )

  expect_identical(res$status, 0L, info = res$output)

  med <- manual_section(res, "MED_BEGIN", "MEDBY_BEGIN")
  expect_manual_row_approx(med, "^\\s*Total\\s+", c(40, 232, 2.562933, 213, 239), tol = 1e-3, label = "med total")
  expect_manual_num_approx(med, "N_sub", 40, tol = 0, label = "med r(N_sub)")
  expect_manual_num_approx(med, "p50", 232, tol = 0, label = "med r(p50)")
  expect_manual_num_approx(med, "se", 2.562933, tol = 1e-3, label = "med r(se)")
  expect_manual_num_approx(med, "lb", 213, tol = 0, label = "med r(lb)")
  expect_manual_num_approx(med, "ub", 239, tol = 0, label = "med r(ub)")

  medby <- manual_section(res, "MEDBY_BEGIN", "P25_BEGIN")
  expect_manual_row_approx(medby, "^\\s*1\\s+", c(19, 216, 7.661029, 190, 234), tol = 1e-3, label = "med g1")
  expect_manual_row_approx(medby, "^\\s*2\\s+", c(21, 233, 3.081611, 232, 280), tol = 1e-3, label = "med g2")
  expect_manual_row_approx(medby, "^\\s*Total\\s+", c(40, 232, 2.562933, 213, 239), tol = 1e-3, label = "medby total")

  p25 <- manual_section(res, "P25_BEGIN", "P25BY_BEGIN")
  expect_manual_row_approx(p25, "^\\s*Total\\s+", c(40, 198, 10.76878, 164, 220), tol = 1e-3, label = "p25 total")
  expect_manual_num_approx(p25, "p25", 198, tol = 0, label = "p25 r(p25)")
  expect_manual_num_approx(p25, "se", 10.76878, tol = 1e-3, label = "p25 r(se)")
  expect_manual_num_approx(p25, "lb", 164, tol = 0, label = "p25 r(lb)")
  expect_manual_num_approx(p25, "ub", 220, tol = 0, label = "p25 r(ub)")

  p25by <- manual_section(res, "P25BY_BEGIN", "GRAPH_BEGIN")
  expect_manual_row_approx(p25by, "^\\s*1\\s+", c(19, 190, 13.43601, 143, 213), tol = 1e-3, label = "p25 g1")
  expect_manual_row_approx(p25by, "^\\s*2\\s+", c(21, 232, 19.42378, 142, 233), tol = 1e-3, label = "p25 g2")
  expect_manual_row_approx(p25by, "^\\s*Total\\s+", c(40, 198, 10.76878, 164, 220), tol = 1e-3, label = "p25by total")

  rmean <- manual_section(res, "RMEAN_BEGIN", "EMEAN_BEGIN")
  expect_manual_row_approx(rmean, "^\\s*1\\s+", c(19, 218.7566, 9.122424, 200.877, 236.636), tol = 2e-3, label = "rmean g1")
  expect_manual_row_approx(rmean, "^\\s*2\\s+", c(21, 241.8571, 11.34728, 219.617, 264.097), tol = 2e-3, label = "rmean g2")
  expect_manual_row_approx(rmean, "^\\s*Total\\s+", c(40, 231.3522, 7.700819, 216.259, 246.446), tol = 2e-3, label = "rmean total")
  expect_manual_output_match(rmean, "\\(\\*\\) largest observed analysis time is censored, mean is underestimated")

  emean <- manual_section(res, "EMEAN_BEGIN", "EMEANG_BEGIN")
  expect_manual_row_approx(emean, "^\\s*Total\\s+", c(40, 234.2557), tol = 2e-3, label = "emean total")
  expect_manual_num_approx(emean, "emean", 234.2557, tol = 2e-3, label = "emean r(emean)")

  expect_manual_plot_saved(res, "stci_page2_km.svg")
  expect_manual_plot_saved(res, "stci_page2_emean.svg")
  expect_manual_plots_distinct(res, c("stci_page2_km.svg", "stci_page2_emean.svg"))
})

test_that("ST manual 012 stci: multiple-record stan3.dta match manual", {
  res <- run_manual_example(
    c(
      'use "stan3.dta", clear',
      'stset, noshow',
      'display "S1_BEGIN"',
      'stci',
      'display "S2_BEGIN"',
      'stci, by(posttran)',
      'display "S3_BEGIN"',
      'stvary posttran'
    ),
    data = "stan3"
  )

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "S1_BEGIN", "S2_BEGIN")
  expect_manual_row_approx(s1, "^\\s*Total\\s+", c(103, 100, 38.64425, 69, 219), tol = 1e-3, label = "stan3 total")

  s2 <- manual_section(res, "S2_BEGIN", "S3_BEGIN")
  expect_manual_row_approx(s2, "^\\s*0\\s+", c(103, 149, 43.81077, 69, 340), tol = 1e-3, label = "stan3 posttran 0")
  expect_manual_row_approx(s2, "^\\s*1\\s+", c(69, 96, 58.71712, 45, 285), tol = 1e-3, label = "stan3 posttran 1")
  expect_manual_row_approx(s2, "^\\s*Total\\s+", c(103, 100, 38.64425, 69, 219), tol = 1e-3, label = "stan3 by total")

  s3 <- manual_section(res, "S3_BEGIN")
  expect_manual_row_approx(s3, "^\\s*posttran\\s+", c(34, 69, 103, 0, 0), tol = 0, label = "stvary posttran")
})

test_that("ST manual 012 stci: multiple-failure mfail2.dta match manual", {
  res <- run_manual_example(
    c(
      'use "mfail2.dta", clear',
      'display "ST_BEGIN"',
      'st',
      'display "MF1_BEGIN"',
      'stci',
      'display "MF2_BEGIN"',
      'stgen nf = nfailures()',
      'stci, by(nf)',
      'display "RESET_BEGIN"',
      'egen newid = group(id nf)',
      'sort newid t',
      'by newid: replace t = t - t0[1]',
      'by newid: gen newt0 = t0 - t0[1]',
      'stset t, failure(d) id(newid) time0(newt0)',
      'display "MF3_BEGIN"',
      'stci, by(nf)',
      'display "MF4_BEGIN"',
      'stci, rmean by(nf)'
    ),
    data = "mfail2"
  )

  expect_identical(res$status, 0L, info = res$output)

  mf1 <- manual_section(res, "MF1_BEGIN", "MF2_BEGIN")
  expect_manual_row_approx(mf1, "^\\s*Total\\s+", c(926, 420, 13.42537, 394, 451), tol = 1e-3, label = "mf1 total")

  mf2 <- manual_section(res, "MF2_BEGIN", "RESET_BEGIN")
  expect_manual_row_approx(mf2, "^\\s*0\\s+", c(926, 399, 13.91796, 381, 430), tol = 1e-3, label = "mf2 nf=0")
  expect_manual_row_approx(mf2, "^\\s*1\\s+", c(529, 503, 28.53425, 425, 543), tol = 1e-3, label = "mf2 nf=1")
  expect_manual_row_approx(mf2, "^\\s*2\\s+", c(221, 687, 69.38412, 549, 817), tol = 1e-3, label = "mf2 nf=2")
  expect_manual_output_match(mf2, "^\\s*3\\s+58\\s+\\.\\s+\\.\\s+\\.\\s+\\.")
  expect_manual_row_approx(mf2, "^\\s*Total\\s+", c(926, 420, 13.42537, 394, 451), tol = 1e-3, label = "mf2 total")

  rst <- manual_section(res, "RESET_BEGIN", "MF3_BEGIN")
  expect_manual_output_match(rst, "808 real changes made")
  expect_manual_output_match(rst, "1,734\\s+subjects")
  expect_manual_output_match(rst, "808\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(rst, "435,444\\s+total analysis time at risk")

  mf3 <- manual_section(res, "MF3_BEGIN", "MF4_BEGIN")
  expect_manual_row_approx(mf3, "^\\s*0\\s+", c(926, 399, 13.91796, 381, 430), tol = 1e-3, label = "mf3 nf=0")
  expect_manual_row_approx(mf3, "^\\s*1\\s+", c(529, 384, 18.22987, 359, 431), tol = 1e-3, label = "mf3 nf=1")
  expect_manual_row_approx(mf3, "^\\s*2\\s+", c(221, 444, 29.80391, 325, 515), tol = 1e-3, label = "mf3 nf=2")
  expect_manual_output_match(mf3, "^\\s*3\\s+58\\s+\\.\\s+\\.\\s+\\.\\s+\\.")
  expect_manual_row_approx(mf3, "^\\s*Total\\s+", c(1734, 404, 10.29992, 386, 430), tol = 1e-3, label = "mf3 total")

  mf4 <- manual_section(res, "MF4_BEGIN")
  expect_manual_row_approx(mf4, "^\\s*0\\s+", c(926, 399.1802, 8.872794, 381.79, 416.571), tol = 2e-3, label = "mf4 nf=0")
  expect_manual_row_approx(mf4, "^\\s*1\\s+", c(529, 397.0077, 13.36058, 370.821, 423.194), tol = 2e-3, label = "mf4 nf=1")
  expect_manual_row_approx(mf4, "^\\s*2\\s+", c(221, 397.8051, 25.78559, 347.266, 448.344), tol = 2e-3, label = "mf4 nf=2")
  expect_manual_row_approx(mf4, "^\\s*3\\s+", c(58, 471, 0, 471, 471), tol = 1e-3, label = "mf4 nf=3")
  expect_manual_row_approx(mf4, "^\\s*Total\\s+", c(1734, 404.7006, 7.021657, 390.938, 418.463), tol = 2e-3, label = "mf4 total")
  expect_manual_output_match(mf4, "\\(\\*\\) largest observed analysis time is censored, mean is underestimated")
})
