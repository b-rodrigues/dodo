# Stata 19 Base Reference Manual — qreg
# https://www.stata.com/manuals/rqreg.pdf
#
# Examples covered:
#   Example 1: twogrp median regression (+ regress, rreg, if _n!=5, stored results)
#   Example 2: auto median regression (all rows and columns)
#   Example 3: quantile(.25) and quantile(.75) regressions + heteroskedastic DGP (.05, .95)
#   Example 4: vce(robust), invalid vce(robust, residual), bsqreg (default 20 and reps(1000))
#   Example 5: sqreg, cross-quantile test/lincom/accumulate, and iqreg (+ stored results)
#   Schematic p. 17 commands: qreg/iqreg/sqreg/test on synthetic y x1 x2 data
#   Examples 6-9: Weibull DGP (n = 100,000) for quantiles .5, .25, and .8

test_that("qreg Ex 1: twogrp conditional median, regress, rreg, and stored results", {
  res <- run_manual_example(
    c(
      'use "twogrp.dta"',
      "list",
      "qreg y x",
      'display "E_N=" e(N)',
      'display "E_DFM=" e(df_m)',
      'display "E_DFR=" e(df_r)',
      'display "E_Q=" e(q)',
      'display "E_R2P=" e(r2_p)',
      'display "E_ADEV=" e(sum_adev)',
      'display "E_RDEV=" e(sum_rdev)',
      'display "E_SUMW=" e(sum_w)',
      'display "E_CONVCODE=" e(convcode)',
      'display "E_RANK=" e(rank)',
      'display "E_CMD=" e(cmd)',
      'display "E_DEPVAR=" e(depvar)',
      'display "E_BWMETHOD=" e(bwmethod)',
      'display "E_DENMETHOD=" e(denmethod)',
      'display "E_VCE=" e(vce)',
      "matrix list r(table)",
      "regress y x",
      "rreg y x, genwt(wt)",
      "qreg y x if _n!=5"
    ),
    data = c("twogrp")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Median\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+10")
  expect_manual_output_match(res, "Raw\\s+sum\\s+of\\s+deviations\\s+78\\.5")
  expect_manual_output_match(res, "Min\\s+sum\\s+of\\s+deviations\\s+55\\s+Pseudo\\s+R2\\s+=\\s+0\\.2994")
  expect_manual_row_approx(
    res, "^\\s*x\\s+",
    c(17, 18.23213, 0.93, 0.378, -25.04338, 59.04338),
    tol = c(1e-5, 1e-4, 0.01, 1e-3, 1e-4, 1e-4), label = "qreg Ex1 x"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(3, 12.89207, 0.23, 0.822, -26.72916, 32.72916),
    tol = c(1e-5, 1e-4, 0.01, 1e-3, 1e-4, 1e-4), label = "qreg Ex1 _cons"
  )
  # OLS comparison (exact manual table)
  expect_manual_row_approx(
    res, "^\\s*x\\s+",
    c(-1, 18.6794, -0.05, 0.959, -44.07477, 42.07477),
    tol = c(1e-5, 1e-4, 0.01, 1e-3, 1e-4, 1e-4), label = "regress Ex1 x"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(20.6, 13.20833, 1.56, 0.157, -9.858465, 51.05847),
    tol = c(1e-5, 1e-4, 0.01, 1e-3, 1e-4, 1e-4), label = "regress Ex1 _cons"
  )
  # rreg comparison (tight per-column tolerance matching rreg test)
  expect_manual_row_approx(
    res, "^\\s*x\\s+",
    c(18.16597, 2.023114, 8.98, 0.000, 13.50066, 22.83128),
    tol = c(1e-4, 0.03, 0.15, 1e-4, 0.06, 0.06), label = "rreg Ex1 x"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(2.000003, 1.430558, 1.40, 0.200, -1.298869, 5.298875),
    tol = c(1e-4, 0.02, 0.03, 0.01, 0.05, 0.05), label = "rreg Ex1 _cons"
  )
  # Dropping outlier _n==5
  expect_manual_output_match(res, "Median\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+9")
  expect_manual_row_approx(res, "^\\s*x\\s+", c(18), tol = 1e-5, label = "qreg Ex1 no-outlier x")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(2), tol = 1e-5, label = "qreg Ex1 no-outlier _cons")

  # Stored results from manual pp. 24-25
  expect_equal(manual_num(res, "E_N"), 10)
  expect_equal(manual_num(res, "E_DFM"), 1)
  expect_equal(manual_num(res, "E_DFR"), 8)
  expect_equal(manual_num(res, "E_Q"), 0.5)
  expect_equal(manual_num(res, "E_ADEV"), 55, tolerance = 1e-6)
  expect_equal(manual_num(res, "E_RDEV"), 78.5, tolerance = 1e-6)
  expect_equal(manual_num(res, "E_RANK"), 2)
  expect_identical(manual_tag(res, "E_CMD"), "qreg")
  expect_identical(manual_tag(res, "E_DEPVAR"), "y")
  expect_equal(manual_num(res, "E_R2P"), 1 - 55 / 78.5, tolerance = 1e-6)
  expect_equal(manual_num(res, "E_SUMW"), 10)
  expect_equal(manual_num(res, "E_CONVCODE"), 0)
  expect_identical(manual_tag(res, "E_BWMETHOD"), "hsheather")
  expect_identical(manual_tag(res, "E_DENMETHOD"), "fitted")
  expect_identical(manual_tag(res, "E_VCE"), "iid")
})

test_that("qreg Ex 2-3: auto median, q(.25), and q(.75) full tables", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "qreg price weight length foreign",
      "qreg price weight length foreign, quantile(.25)",
      "qreg price weight length foreign, quantile(.75)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Ex 2: median (manual p. 11)
  expect_manual_output_match(res, "Median\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_row_approx(res, "Raw sum of deviations", c(71102.5), tol = 0.05, label = "Ex2 raw")
  expect_manual_row_approx(res, "Min sum of deviations", c(54411.29), tol = 0.05, label = "Ex2 min")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.2347")
  expect_manual_row_approx(
    res, "^\\s*weight\\s+",
    c(3.933588, 1.328718, 2.96, 0.004, 1.283543, 6.583632),
    tol = c(1e-4, 1e-4, 0.01, 1e-3, 1e-4, 1e-4), label = "Ex2 weight"
  )
  expect_manual_row_approx(
    res, "^\\s*length\\s+",
    c(-41.25191, 45.46469, -0.91, 0.367, -131.9284, 49.42456),
    tol = c(1e-3, 1e-3, 0.01, 1e-3, 1e-3, 1e-3), label = "Ex2 length"
  )
  expect_manual_row_approx(
    res, "^\\s*foreign\\s+",
    c(3377.771, 885.4198, 3.81, 0.000, 1611.857, 5143.685),
    tol = c(0.01, 0.01, 0.01, 1e-3, 0.01, 0.01), label = "Ex2 foreign"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(344.6489, 5182.394, 0.07, 0.947, -9991.31, 10680.61),
    tol = c(0.01, 0.01, 0.01, 1e-3, 0.05, 0.05), label = "Ex2 _cons"
  )

  # Ex 3: q(.25) (manual p. 12)
  expect_manual_output_match(res, "\\.25\\s+Quantile\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_row_approx(res, "Raw sum of deviations", c(41912.75), tol = 0.05, label = "Ex3 q25 raw")
  expect_manual_row_approx(res, "Min sum of deviations", c(34801.78), tol = 0.05, label = "Ex3 q25 min")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.1697")
  expect_manual_row_approx(
    res, "^\\s*weight\\s+",
    c(1.831789, 0.6328903, 2.89, 0.005, 0.5695289, 3.094049),
    tol = c(1e-4, 1e-4, 0.01, 1e-3, 1e-4, 1e-4), label = "Ex3 q25 weight"
  )
  expect_manual_row_approx(
    res, "^\\s*length\\s+",
    c(2.84556, 21.65558, 0.13, 0.896, -40.34514, 46.03626),
    tol = c(1e-3, 1e-3, 0.01, 1e-3, 1e-3, 1e-3), label = "Ex3 q25 length"
  )
  expect_manual_row_approx(
    res, "^\\s*foreign\\s+",
    c(2209.925, 421.7401, 5.24, 0.000, 1368.791, 3051.059),
    tol = c(0.01, 0.01, 0.01, 1e-3, 0.01, 0.01), label = "Ex3 q25 foreign"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(-1879.775, 2468.46, -0.76, 0.449, -6802.963, 3043.413),
    tol = c(0.01, 0.05, 0.01, 1e-3, 0.05, 0.05), label = "Ex3 q25 _cons"
  )

  # Ex 3: q(.75) (manual p. 12)
  expect_manual_output_match(res, "\\.75\\s+Quantile\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+74")
  expect_manual_row_approx(res, "Raw sum of deviations", c(79860.75), tol = 0.05, label = "Ex3 q75 raw")
  expect_manual_row_approx(res, "Min sum of deviations", c(49197.97), tol = 0.05, label = "Ex3 q75 min")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.3840")
  expect_manual_row_approx(
    res, "^\\s*weight\\s+",
    c(9.22291, 1.785767, 5.16, 0.000, 5.66131, 12.78451),
    tol = c(1e-4, 1e-3, 0.01, 1e-3, 1e-3, 1e-3), label = "Ex3 q75 weight"
  )
  expect_manual_row_approx(
    res, "^\\s*length\\s+",
    c(-220.7833, 61.10352, -3.61, 0.001, -342.6504, -98.91616),
    tol = c(1e-3, 0.01, 0.01, 1e-3, 0.01, 0.01), label = "Ex3 q75 length"
  )
  expect_manual_row_approx(
    res, "^\\s*foreign\\s+",
    c(3595.133, 1189.984, 3.02, 0.004, 1221.785, 5968.482),
    tol = c(0.01, 0.1, 0.01, 1e-3, 0.2, 0.2), label = "Ex3 q75 foreign"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(20242.9, 6965.02, 2.91, 0.005, 6351.61, 34134.2),
    tol = c(0.05, 0.5, 0.01, 1e-3, 1.0, 1.0), label = "Ex3 q75 _cons"
  )
})

test_that("qreg Ex 3 technical note: heteroskedastic simulation q(.05) and q(.95)", {
  res <- run_manual_example(
    c(
      "drop _all",
      "set obs 10000",
      "set seed 50550",
      "generate x = .1 + .9 * runiform()",
      "generate y = x * runiform()^2",
      "qreg y x, quantile(.05)",
      "qreg y x, quantile(.95)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # .05 quantile (manual p. 13)
  expect_manual_output_match(res, "\\.05\\s+Quantile\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+10,000")
  expect_manual_row_approx(res, "Raw sum of deviations", c(89.68001), tol = 0.01, label = "q05 raw")
  expect_manual_row_approx(res, "Min sum of deviations", c(89.61679), tol = 0.005, label = "q05 min")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.0007")
  expect_manual_row_approx(
    res, "^\\s*x\\s+",
    c(0.0028667, 0.0004395, 6.52, 0.000, 0.0020052, 0.0037283),
    tol = c(1e-6, 1e-6, 0.01, 1e-3, 1e-6, 1e-6), label = "q05 x"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(-0.0001135, 0.0002661, -0.43, 0.670, -0.0006352, 0.0004081),
    tol = c(1e-6, 1e-6, 0.01, 1e-3, 1e-6, 1e-6), label = "q05 _cons"
  )
  # .95 quantile (manual p. 13)
  expect_manual_output_match(res, "\\.95\\s+Quantile\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+10,000")
  expect_manual_row_approx(res, "Raw sum of deviations", c(275.9779), tol = 0.01, label = "q95 raw")
  expect_manual_row_approx(res, "Min sum of deviations", c(169.0591), tol = 0.01, label = "q95 min")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.3874")
  expect_manual_row_approx(
    res, "^\\s*x\\s+",
    c(0.9010814, 0.008758, 102.89, 0.000, 0.883914, 0.9182488),
    tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5), label = "q95 x"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(-0.0004053, 0.0053028, -0.08, 0.939, -0.0107999, 0.0099893),
    tol = c(1e-5, 1e-5, 0.01, 1e-3, 1e-5, 1e-5), label = "q95 _cons"
  )
})

test_that("qreg Ex 4: vce(robust), disallowed vce(robust, residual), and bsqreg", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "qreg price weight length foreign, vce(robust)",
      "capture noisily qreg price weight length foreign, vce(robust, residual)",
      'display "RC_ROB_RESID=" _rc',
      "set seed 1001",
      "bsqreg price weight length foreign",
      'display "BS20_REPS=" e(reps)',
      "bsqreg price weight length i.foreign, reps(1000)",
      'display "BS1000_REPS=" e(reps)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Robust")
  # Manual p. 14 exact vce(robust) table (Huber sandwich / Koenker 2005)
  expect_manual_row_approx(
    res, "^\\s*weight\\s+",
    c(3.933588, 1.694477, 2.32, 0.023, 0.55406, 7.313116),
    tol = c(1e-4, 1e-3, 0.01, 1e-3, 1e-3, 1e-3), label = "Ex4 robust weight"
  )
  expect_manual_row_approx(
    res, "^\\s*length\\s+",
    c(-41.25191, 51.73571, -0.80, 0.428, -144.4355, 61.93171),
    tol = c(1e-3, 0.01, 0.01, 1e-3, 0.01, 0.01), label = "Ex4 robust length"
  )
  expect_manual_row_approx(
    res, "^\\s*foreign\\s+",
    c(3377.771, 728.5115, 4.64, 0.000, 1924.801, 4830.741),
    tol = c(0.01, 0.1, 0.01, 1e-3, 0.1, 0.1), label = "Ex4 robust foreign"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(344.6489, 5096.528, 0.07, 0.946, -9820.055, 10509.35),
    tol = c(0.05, 0.5, 0.01, 1e-3, 0.5, 0.5), label = "Ex4 robust _cons"
  )
  # Manual p. 5 explicitly forbids vce(robust, residual)
  expect_true(manual_num(res, "RC_ROB_RESID") != 0,
              info = "Expected non-zero return code for disallowed vce(robust, residual)")
  # bsqreg default (20 reps) and reps(1000) exact point estimates
  expect_manual_output_match(res, "bootstrap\\(20\\)")
  expect_manual_output_match(res, "bootstrap\\(1000\\)")
  expect_equal(manual_num(res, "BS20_REPS"), 20)
  expect_equal(manual_num(res, "BS1000_REPS"), 1000)
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(3.933588), tol = 1e-4, label = "bsqreg weight")
  expect_manual_row_approx(res, "^\\s*length\\s+", c(-41.25191), tol = 1e-3, label = "bsqreg length")
  expect_manual_row_approx(res, "^\\s*Foreign\\s+", c(3377.771), tol = 0.01, label = "bsqreg Foreign")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(344.6489), tol = 0.01, label = "bsqreg _cons")
})

test_that("qreg Ex 5: sqreg, cross-quantile test, lincom, accumulate, and iqreg", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "set seed 1001",
      "sqreg price weight length foreign, q(.25 .5 .75) reps(100)",
      'display "SQ_NQ=" e(n_q)',
      'display "SQ_Q1=" e(q1)',
      'display "SQ_Q2=" e(q2)',
      'display "SQ_Q3=" e(q3)',
      'display "SQ_EQ=" e(eqnames)',
      'display "SQ_REPS=" e(reps)',
      'display "SQ_R2P1=" e(r2_p_q1)',
      'display "SQ_RDV1=" e(sumrdv1)',
      'display "SQ_ADV1=" e(sumadv1)',
      "test [q25]weight = [q75]weight",
      "lincom [q75]weight-[q25]weight",
      "quietly test [q25]weight = [q50]weight",
      "quietly test [q25]weight = [q75]weight, accumulate",
      "quietly test [q25]length = [q50]length, accumulate",
      "test [q25]length = [q75]length, accumulate",
      "set seed 1001",
      "iqreg price weight length foreign, q(.25 .75) reps(100) nolog",
      'display "IQ_Q0=" e(q0)',
      'display "IQ_Q1=" e(q1)',
      'display "IQ_R2P0=" e(r2_p_q0)',
      'display "IQ_R2P1=" e(r2_p_q1)',
      'display "IQ_SR0=" e(sumrdev0)',
      'display "IQ_SR1=" e(sumrdev1)',
      'display "IQ_SA0=" e(sumadev0)',
      'display "IQ_SA1=" e(sumadev1)'
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Simultaneous\\s+quantile\\s+regression")
  expect_manual_output_match(res, "\\.25\\s+Pseudo\\s+R2\\s+=\\s+0\\.1697")
  expect_manual_output_match(res, "\\.50\\s+Pseudo\\s+R2\\s+=\\s+0\\.2347")
  expect_manual_output_match(res, "\\.75\\s+Pseudo\\s+R2\\s+=\\s+0\\.3840")
  expect_manual_output_match(res, "q25")
  expect_manual_output_match(res, "q50")
  expect_manual_output_match(res, "q75")
  expect_manual_output_match(res, "F\\(\\s*1,\\s*70\\)\\s*=")
  expect_manual_output_match(res, "F\\(\\s*4,\\s*70\\)\\s*=")
  # Exact point estimate of [q75]weight - [q25]weight = 9.22291 - 1.831789 = 7.391121
  expect_manual_row_approx(res, "^\\s*\\(1\\)\\s+", c(7.391121), tol = 1e-4, label = "lincom weight diff")
  # Manual p. 19: lincom after sqreg prints t statistic (not z)
  expect_manual_output_match(res, "Std\\. err\\.\\s+t\\s+P>\\|t\\|")
  # iqreg point estimates & header Pseudo R2s (manual p. 19)
  expect_manual_output_match(res, "Interquantile\\s+regression")
  expect_manual_output_match(res, "\\.75\\s+Pseudo\\s+R2\\s+=\\s+0\\.3840")
  expect_manual_output_match(res, "\\.25\\s+Pseudo\\s+R2\\s+=\\s+0\\.1697")
  expect_manual_row_approx(res, "^\\s*weight\\s+", c(7.391121), tol = 1e-4, label = "iqreg weight")
  expect_manual_row_approx(res, "^\\s*length\\s+", c(-223.6288), tol = 1e-3, label = "iqreg length")
  expect_manual_row_approx(res, "^\\s*foreign\\s+", c(1385.208), tol = 0.01, label = "iqreg foreign")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(22122.68), tol = 0.05, label = "iqreg _cons")

  # Stored results from manual p. 25-26
  expect_equal(manual_num(res, "SQ_NQ"), 3)
  expect_equal(manual_num(res, "SQ_Q1"), 0.25)
  expect_equal(manual_num(res, "SQ_Q2"), 0.5)
  expect_equal(manual_num(res, "SQ_Q3"), 0.75)
  expect_identical(manual_tag(res, "SQ_EQ"), "q25 q50 q75")
  expect_equal(manual_num(res, "SQ_REPS"), 100)
  expect_equal(manual_num(res, "SQ_R2P1"), 0.1697, tolerance = 1e-3)
  expect_equal(manual_num(res, "SQ_RDV1"), 41912.75, tolerance = 5)
  expect_equal(manual_num(res, "SQ_ADV1"), 34801.78, tolerance = 0.5)
  expect_equal(manual_num(res, "IQ_Q0"), 0.25)
  expect_equal(manual_num(res, "IQ_Q1"), 0.75)
  expect_equal(manual_num(res, "IQ_R2P0"), 0.1697, tolerance = 1e-3)
  expect_equal(manual_num(res, "IQ_R2P1"), 0.3840, tolerance = 1e-3)
  expect_equal(manual_num(res, "IQ_SR0"), 41912.75, tolerance = 5)
  expect_equal(manual_num(res, "IQ_SR1"), 79860.75, tolerance = 5)
  expect_equal(manual_num(res, "IQ_SA0"), 34801.78, tolerance = 0.5)
  expect_equal(manual_num(res, "IQ_SA1"), 49197.97, tolerance = 0.5)
})

test_that("qreg schematic p. 17: qreg/iqreg/sqreg algebraic identity on y x1 x2", {
  res <- run_manual_example(
    c(
      "clear",
      "set obs 60",
      "set seed 2025",
      "generate x1 = rnormal()",
      "generate x2 = rnormal()",
      "generate y = 1 + 2*x1 - x2 + (1 + 0.5*abs(x1))*rnormal()",
      "qreg y x1 x2, quantile(.25)",
      "scalar b25_x1 = _b[x1]",
      "qreg y x1 x2, quantile(.75)",
      "scalar b75_x1 = _b[x1]",
      "iqreg y x1 x2, quantiles(.25 .75)",
      'display "DIFF_IQ=" (_b[x1] - (b75_x1 - b25_x1))',
      "sqreg y x1 x2, quantiles(.25 .75)",
      'display "DIFF_SQ25=" (_b[q25:x1] - b25_x1)',
      'display "DIFF_SQ75=" (_b[q75:x1] - b75_x1)',
      "test [q25]x1 = [q75]x1",
      "sqreg y x1 x2, quantiles(.5)",
      'display "SQ1_NQ=" e(n_q)',
      "sqreg y x1 x2, quantiles(.25 .5 .75)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "DIFF_IQ"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "DIFF_SQ25"), 0, tolerance = 1e-6)
  expect_equal(manual_num(res, "DIFF_SQ75"), 0, tolerance = 1e-6)
  expect_manual_output_match(res, "\\[q25\\]x1 - \\[q75\\]x1 = 0")
  expect_equal(manual_num(res, "SQ1_NQ"), 1)
  expect_manual_output_match(res, "q50")
})

test_that("qreg Ex 6-9: Weibull DGP (n = 100,000) quantiles .5, .25, and .8", {
  res <- run_manual_example(
    c(
      "clear",
      "set seed 1234571",
      "set obs 100000",
      "generate double tau = runiform()",
      "generate double x = 1 + sqrt(rchi2(1))",
      "generate double lambda = 1 + 1.5*x",
      "generate double k = 2",
      "generate double y = lambda*((-ln(1-tau))^(1/k))",
      "qreg y x, quantile(.5)",
      "qreg y x, quantile(.25)",
      "qreg y x, quantile(.8)"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  # Ex 7: q(.5) (manual p. 22)
  expect_manual_output_match(res, "Median\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+100,000")
  expect_manual_row_approx(res, "Raw sum of deviations", c(73861.64), tol = 1.0, label = "Ex7 raw")
  expect_manual_row_approx(res, "Min sum of deviations", c(68229.51), tol = 1.0, label = "Ex7 min")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.0763")
  expect_manual_row_approx(
    res, "^\\s*x\\s+",
    c(1.266062, 0.0117759, 107.51, 0.000, 1.242981, 1.289143),
    tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "Ex7 x"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(0.8083315, 0.0222972, 36.25, 0.000, 0.7646291, 0.8520338),
    tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "Ex7 _cons"
  )
  # Ex 8: q(.25) (manual p. 23)
  expect_manual_output_match(res, "\\.25\\s+Quantile\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+100,000")
  expect_manual_row_approx(res, "Raw sum of deviations", c(51945.91), tol = 1.0, label = "Ex8 raw")
  expect_manual_row_approx(res, "Min sum of deviations", c(49765.53), tol = 1.0, label = "Ex8 min")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.0420")
  expect_manual_row_approx(
    res, "^\\s*x\\s+",
    c(0.8207143, 0.0106425, 77.12, 0.000, 0.799855, 0.8415735),
    tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "Ex8 x"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(0.5075988, 0.0201512, 25.19, 0.000, 0.4681026, 0.547095),
    tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "Ex8 _cons"
  )
  # Ex 9: q(.8) (manual p. 24)
  expect_manual_output_match(res, "\\.80?\\s+Quantile\\s+regression\\s+Number\\s+of\\s+obs\\s+=\\s+100,000")
  expect_manual_row_approx(res, "Raw sum of deviations", c(60129.76), tol = 1.0, label = "Ex9 raw")
  expect_manual_row_approx(res, "Min sum of deviations", c(51898.27), tol = 1.0, label = "Ex9 min")
  expect_manual_output_match(res, "Pseudo\\s+R2\\s+=\\s+0\\.1369")
  expect_manual_row_approx(
    res, "^\\s*x\\s+",
    c(1.911771, 0.014834, 128.88, 0.000, 1.882697, 1.940846),
    tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "Ex9 x"
  )
  expect_manual_row_approx(
    res, "^\\s*_cons\\s+",
    c(1.254583, 0.0280877, 44.67, 0.000, 1.199531, 1.309634),
    tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "Ex9 _cons"
  )
})
