# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtabond
# https://www.stata.com/manuals/xtxtabond.pdf
#
# Examples 1-9 all use abdata (140 UK firms, 1976-1984 unbalanced panel):
#   1: One-step homoskedastic estimator, estat sargan, estat abond
#   2: One-step robust VCE estimator, estat abond
#   3: Wald model test after example 2 (test l.n l2.n ...)
#   4: Two-step estimator with Windmeijer WC-robust VCE, estat abond
#   5: Including a constant term (estimated from level errors)
#   6: Predetermined covariates (strict definition via pre(..., lagstruct()))
#   7: Endogenous covariates (via endogenous(..., lagstruct()))
#   8: Restricting the number of GMM-type instruments
#   9: Missing observations in the middle of panels vs. if qualifier

test_that("xtabond: example 1 one-step estimator, estat sargan, and estat abond", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX1_START"',
      "xtabond n l(0/1).w l(0/2).(k ys) yr1980-yr1984 year, lags(2) noconstant",
      'display "EX1_CMD=" e(cmd)',
      'display "EX1_DEPVAR=" e(depvar)',
      'display "EX1_IVAR=" e(ivar)',
      'display "EX1_TVAR=" e(tvar)',
      'display "EX1_VCE=" e(vce)',
      'display "EX1_N=" e(N)',
      'display "EX1_NG=" e(N_g)',
      'display "EX1_DFM=" e(df_m)',
      'display "EX1_GMIN=" e(g_min)',
      'display "EX1_GAVG=" e(g_avg)',
      'display "EX1_GMAX=" e(g_max)',
      'display "EX1_CHI2=" e(chi2)',
      'display "EX1_ZRANK=" e(zrank)',
      'display "EX1_ARTESTS=" e(artests)',
      'display "EX1_ARM1=" e(arm1)',
      'display "EX1_ARM2=" e(arm2)',
      'display "EX1_SARGAN=" e(sargan)',
      'display "EX1_SARGAN_START"',
      "estat sargan",
      'display "EX1_ABOND_START"',
      "estat abond",
      'display "EX1_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  s <- manual_section(res, "EX1_START", "EX1_SARGAN_START")
  expect_manual_output_match(s, "Arellano-\\s*Bond dynamic panel-data estimation")
  expect_manual_output_match(s, "Number of obs\\s*=\\s*611")
  expect_manual_output_match(s, "Group variable:\\s*id")
  expect_manual_output_match(s, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s, "Time variable:\\s*year")
  expect_manual_output_match(s, "min\\s*=\\s*4")
  expect_manual_output_match(s, "avg\\s*=\\s*4\\.364286")
  expect_manual_output_match(s, "max\\s*=\\s*6")
  expect_manual_output_match(s, "Number of instruments\\s*=\\s*41")
  expect_manual_output_match(s, "Wald chi2\\(16\\)\\s*=\\s*1757\\.07")
  expect_manual_output_match(s, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(s, "One-step results")

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  # n block
  expect_manual_row_approx(s, "^\\s*L1\\.\\s*[|│]?", c(.6862261, .1486163, 4.62, 0.000, .3949435, .9775088),
                           tol = tol6, occurrence = 1, label = "ex1 L.n")
  expect_manual_row_approx(s, "^\\s*L2\\.\\s*[|│]?", c(-.0853582, .0444365, -1.92, 0.055, -.1724523, .0017358),
                           tol = tol6, occurrence = 1, label = "ex1 L2.n")
  # w block
  expect_manual_row_approx(s, "^\\s*--\\.\\s*[|│]?", c(-.6078208, .0657694, -9.24, 0.000, -.7367265, -.4789151),
                           tol = tol6, occurrence = 1, label = "ex1 w")
  expect_manual_row_approx(s, "^\\s*L1\\.\\s*[|│]?", c(.3926237, .1092374, 3.59, 0.000, .1785222, .6067251),
                           tol = tol6, occurrence = 2, label = "ex1 L.w")
  # k block
  expect_manual_row_approx(s, "^\\s*--\\.\\s*[|│]?", c(.3568456, .0370314, 9.64, 0.000, .2842653, .4294259),
                           tol = tol6, occurrence = 2, label = "ex1 k")
  expect_manual_row_approx(s, "^\\s*L1\\.\\s*[|│]?", c(-.0580012, .0583051, -0.99, 0.320, -.172277, .0562747),
                           tol = tol6, occurrence = 3, label = "ex1 L.k")
  expect_manual_row_approx(s, "^\\s*L2\\.\\s*[|│]?", c(-.0199475, .0416274, -0.48, 0.632, -.1015357, .0616408),
                           tol = tol6, occurrence = 2, label = "ex1 L2.k")
  # ys block
  expect_manual_row_approx(s, "^\\s*--\\.\\s*[|│]?", c(.6085073, .1345412, 4.52, 0.000, .3448115, .8722031),
                           tol = tol6, occurrence = 3, label = "ex1 ys")
  expect_manual_row_approx(s, "^\\s*L1\\.\\s*[|│]?", c(-.7111651, .1844599, -3.86, 0.000, -1.0727, -.3496304),
                           tol = tol6, occurrence = 4, label = "ex1 L.ys")
  expect_manual_row_approx(s, "^\\s*L2\\.\\s*[|│]?", c(.1057969, .1428568, 0.74, 0.459, -.1741974, .3857912),
                           tol = tol6, occurrence = 3, label = "ex1 L2.ys")
  # year dummies & trend
  expect_manual_row_approx(s, "^\\s*yr1980\\s*[|│]?", c(.0029062, .0212705, 0.14, 0.891, -.0387832, .0445957),
                           tol = tol6, label = "ex1 yr1980")
  expect_manual_row_approx(s, "^\\s*yr1981\\s*[|│]?", c(-.0404378, .0354707, -1.14, 0.254, -.1099591, .0290836),
                           tol = tol6, label = "ex1 yr1981")
  expect_manual_row_approx(s, "^\\s*yr1982\\s*[|│]?", c(-.0652767, .048209, -1.35, 0.176, -.1597646, .0292111),
                           tol = tol6, label = "ex1 yr1982")
  expect_manual_row_approx(s, "^\\s*yr1983\\s*[|│]?", c(-.0690928, .0627354, -1.10, 0.271, -.1920521, .0538664),
                           tol = tol6, label = "ex1 yr1983")
  expect_manual_row_approx(s, "^\\s*yr1984\\s*[|│]?", c(-.0650302, .0781322, -0.83, 0.405, -.2181665, .0881061),
                           tol = tol6, label = "ex1 yr1984")
  expect_manual_row_approx(s, "^\\s*year\\s*[|│]?", c(.0095545, .0142073, 0.67, 0.501, -.0182912, .0374002),
                           tol = tol6, label = "ex1 year")

  expect_manual_output_match(s, "Instruments for differenced equation")
  expect_manual_output_match(s, "GMM-type:\\s*L\\(2/\\.\\)\\.n")
  expect_manual_output_match(s, "Standard:\\s*D\\.w LD\\.w D\\.k LD\\.k L2D\\.k D\\.ys LD\\.ys L2D\\.ys D\\.yr1980")
  expect_manual_output_match(s, "D\\.yr1981 D\\.yr1982 D\\.yr1983 D\\.yr1984 D\\.year")

  expect_identical(manual_tag(res, "EX1_CMD"), "xtabond")
  expect_identical(manual_tag(res, "EX1_DEPVAR"), "n")
  expect_identical(manual_tag(res, "EX1_IVAR"), "id")
  expect_identical(manual_tag(res, "EX1_TVAR"), "year")
  expect_identical(manual_tag(res, "EX1_VCE"), "gmm")
  expect_manual_num_approx(res, "EX1_N", 611, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_NG", 140, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_DFM", 16, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_GMIN", 4, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_GAVG", 4.364286, tol = 1e-5)
  expect_manual_num_approx(res, "EX1_GMAX", 6, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_CHI2", 1757.07, tol = 1e-2)
  expect_manual_num_approx(res, "EX1_ZRANK", 41, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_ARTESTS", 2, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_ARM1", -3.9394, tol = 1e-3)
  expect_manual_num_approx(res, "EX1_ARM2", -.54239, tol = 1e-3)
  expect_manual_num_approx(res, "EX1_SARGAN", 65.81806, tol = 1e-4)

  ss <- manual_section(res, "EX1_SARGAN_START", "EX1_ABOND_START")
  expect_manual_output_match(ss, "Sargan test of overidentifying restrictions")
  expect_manual_output_match(ss, "H0: Overidentifying restrictions are valid")
  expect_manual_output_match(ss, "chi2\\(25\\)\\s*=\\s*65\\.81806")
  expect_manual_output_match(ss, "Prob > chi2\\s*=\\s*0\\.0000")

  sa <- manual_section(res, "EX1_ABOND_START", "EX1_END")
  expect_manual_output_match(sa, "Arellano-\\s*Bond test for zero autocorrelation in first-differenced errors")
  expect_manual_output_match(sa, "H0: No autocorrelation")
  expect_manual_row_approx(sa, "^\\s*1\\s*[|│]?", c(-3.9394, 0.0001), tol = c(1e-3, 1e-4), label = "ex1 abond order 1")
  expect_manual_row_approx(sa, "^\\s*2\\s*[|│]?", c(-.54239, 0.5876), tol = c(1e-3, 1e-4), label = "ex1 abond order 2")
})

test_that("xtabond: examples 2 and 3 one-step robust VCE, estat abond, and Wald test", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX2_START"',
      "xtabond n l(0/1).w l(0/2).(k ys) yr1980-yr1984 year, lags(2) vce(robust) noconstant",
      'display "EX2_VCE=" e(vce)',
      'display "EX2_VCETYPE=" e(vcetype)',
      'display "EX2_CHI2=" e(chi2)',
      'display "EX2_ARM1=" e(arm1)',
      'display "EX2_ARM2=" e(arm2)',
      'display "EX2_ABOND_START"',
      "estat abond",
      'display "EX3_START"',
      "test l.n l2.n w l.w k l.k l2.k ys l.ys l2.ys",
      'display "EX3_CHI2=" r(chi2)',
      'display "EX3_DF=" r(df)',
      'display "EX3_P=" r(p)',
      'display "EX3_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  s2 <- manual_section(res, "EX2_START", "EX2_ABOND_START")
  expect_manual_output_match(s2, "Number of obs\\s*=\\s*611")
  expect_manual_output_match(s2, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s2, "Number of instruments\\s*=\\s*41")
  expect_manual_output_match(s2, "Wald chi2\\(16\\)\\s*=\\s*1727\\.45")
  expect_manual_output_match(s2, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(s2, "One-step results")
  expect_manual_output_match(s2, "Std\\. err\\. adjusted for clustering on id")
  expect_manual_output_match(s2, "Robust")

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(s2, "^\\s*L1\\.\\s*[|│]?", c(.6862261, .1445943, 4.75, 0.000, .4028266, .9696257),
                           tol = tol6, occurrence = 1, label = "ex2 L.n")
  expect_manual_row_approx(s2, "^\\s*L2\\.\\s*[|│]?", c(-.0853582, .0560155, -1.52, 0.128, -.1951467, .0244302),
                           tol = tol6, occurrence = 1, label = "ex2 L2.n")
  expect_manual_row_approx(s2, "^\\s*--\\.\\s*[|│]?", c(-.6078208, .1782055, -3.41, 0.001, -.9570972, -.2585445),
                           tol = tol6, occurrence = 1, label = "ex2 w")
  expect_manual_row_approx(s2, "^\\s*L1\\.\\s*[|│]?", c(.3926237, .1679931, 2.34, 0.019, .0633632, .7218842),
                           tol = tol6, occurrence = 2, label = "ex2 L.w")
  expect_manual_row_approx(s2, "^\\s*--\\.\\s*[|│]?", c(.3568456, .0590203, 6.05, 0.000, .241168, .4725233),
                           tol = tol6, occurrence = 2, label = "ex2 k")
  expect_manual_row_approx(s2, "^\\s*L1\\.\\s*[|│]?", c(-.0580012, .0731797, -0.79, 0.428, -.2014308, .0854284),
                           tol = tol6, occurrence = 3, label = "ex2 L.k")
  expect_manual_row_approx(s2, "^\\s*L2\\.\\s*[|│]?", c(-.0199475, .0327126, -0.61, 0.542, -.0840631, .0441681),
                           tol = tol6, occurrence = 2, label = "ex2 L2.k")
  expect_manual_row_approx(s2, "^\\s*--\\.\\s*[|│]?", c(.6085073, .1725313, 3.53, 0.000, .2703522, .9466624),
                           tol = tol6, occurrence = 3, label = "ex2 ys")
  expect_manual_row_approx(s2, "^\\s*L1\\.\\s*[|│]?", c(-.7111651, .2317163, -3.07, 0.002, -1.165321, -.2570095),
                           tol = tol6, occurrence = 4, label = "ex2 L.ys")
  expect_manual_row_approx(s2, "^\\s*L2\\.\\s*[|│]?", c(.1057969, .1412021, 0.75, 0.454, -.1709542, .382548),
                           tol = tol6, occurrence = 3, label = "ex2 L2.ys")
  expect_manual_row_approx(s2, "^\\s*yr1980\\s*[|│]?", c(.0029062, .0158028, 0.18, 0.854, -.0280667, .0338791),
                           tol = tol6, label = "ex2 yr1980")
  expect_manual_row_approx(s2, "^\\s*yr1981\\s*[|│]?", c(-.0404378, .0280582, -1.44, 0.150, -.0954307, .0145552),
                           tol = tol6, label = "ex2 yr1981")
  expect_manual_row_approx(s2, "^\\s*yr1982\\s*[|│]?", c(-.0652767, .0365451, -1.79, 0.074, -.1369038, .0063503),
                           tol = tol6, label = "ex2 yr1982")
  expect_manual_row_approx(s2, "^\\s*yr1983\\s*[|│]?", c(-.0690928, .047413, -1.46, 0.145, -.1620205, .0238348),
                           tol = tol6, label = "ex2 yr1983")
  expect_manual_row_approx(s2, "^\\s*yr1984\\s*[|│]?", c(-.0650302, .0576305, -1.13, 0.259, -.1779839, .0479235),
                           tol = tol6, label = "ex2 yr1984")
  expect_manual_row_approx(s2, "^\\s*year\\s*[|│]?", c(.0095545, .0102896, 0.93, 0.353, -.0106127, .0297217),
                           tol = tol6, label = "ex2 year")

  expect_identical(manual_tag(res, "EX2_VCE"), "robust")
  expect_identical(manual_tag(res, "EX2_VCETYPE"), "Robust")
  expect_manual_num_approx(res, "EX2_CHI2", 1727.45, tol = 1e-2)
  expect_manual_num_approx(res, "EX2_ARM1", -3.5996, tol = 1e-3)
  expect_manual_num_approx(res, "EX2_ARM2", -.51603, tol = 1e-3)

  sa <- manual_section(res, "EX2_ABOND_START", "EX3_START")
  expect_manual_row_approx(sa, "^\\s*1\\s*[|│]?", c(-3.5996, 0.0003), tol = c(1e-3, 1e-4), label = "ex2 abond order 1")
  expect_manual_row_approx(sa, "^\\s*2\\s*[|│]?", c(-.51603, 0.6058), tol = c(1e-3, 1e-4), label = "ex2 abond order 2")

  s3 <- manual_section(res, "EX3_START", "EX3_END")
  expect_manual_output_match(s3, "chi2\\(\\s*10\\)\\s*=\\s*408\\.29")
  expect_manual_output_match(s3, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_num_approx(res, "EX3_CHI2", 408.29, tol = 1e-2)
  expect_manual_num_approx(res, "EX3_DF", 10, tol = 1e-6)
  expect_manual_num_approx(res, "EX3_P", 0.0000, tol = 1e-4)
})

test_that("xtabond: example 4 two-step estimator with Windmeijer WC-robust VCE", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX4_START"',
      "xtabond n l(0/1).w l(0/2).(k ys) yr1980-yr1984 year, lags(2) twostep vce(robust) noconstant",
      'display "EX4_TWOSTEP=" e(twostep)',
      'display "EX4_VCE=" e(vce)',
      'display "EX4_VCETYPE=" e(vcetype)',
      'display "EX4_CHI2=" e(chi2)',
      'display "EX4_ABOND_START"',
      "estat abond",
      'display "EX4_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  s4 <- manual_section(res, "EX4_START", "EX4_ABOND_START")
  expect_manual_output_match(s4, "Number of obs\\s*=\\s*611")
  expect_manual_output_match(s4, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s4, "Number of instruments\\s*=\\s*41")
  expect_manual_output_match(s4, "Wald chi2\\(16\\)\\s*=\\s*1104\\.72")
  expect_manual_output_match(s4, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(s4, "Two-step results")
  expect_manual_output_match(s4, "WC-robust")
  expect_manual_output_match(s4, "Std\\. err\\. adjusted for clustering on id")

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(s4, "^\\s*L1\\.\\s*[|│]?", c(.6287089, .1934138, 3.25, 0.001, .2496248, 1.007793),
                           tol = tol6, occurrence = 1, label = "ex4 L.n")
  expect_manual_row_approx(s4, "^\\s*L2\\.\\s*[|│]?", c(-.0651882, .0450501, -1.45, 0.148, -.1534847, .0231084),
                           tol = tol6, occurrence = 1, label = "ex4 L2.n")
  expect_manual_row_approx(s4, "^\\s*--\\.\\s*[|│]?", c(-.5257597, .1546107, -3.40, 0.001, -.828791, -.2227284),
                           tol = tol6, occurrence = 1, label = "ex4 w")
  expect_manual_row_approx(s4, "^\\s*L1\\.\\s*[|│]?", c(.3112899, .2030006, 1.53, 0.125, -.086584, .7091638),
                           tol = tol6, occurrence = 2, label = "ex4 L.w")
  expect_manual_row_approx(s4, "^\\s*--\\.\\s*[|│]?", c(.2783619, .0728019, 3.82, 0.000, .1356728, .4210511),
                           tol = tol6, occurrence = 2, label = "ex4 k")
  expect_manual_row_approx(s4, "^\\s*L1\\.\\s*[|│]?", c(.0140994, .0924575, 0.15, 0.879, -.167114, .1953129),
                           tol = tol6, occurrence = 3, label = "ex4 L.k")
  expect_manual_row_approx(s4, "^\\s*L2\\.\\s*[|│]?", c(-.0402484, .0432745, -0.93, 0.352, -.1250649, .0445681),
                           tol = tol6, occurrence = 2, label = "ex4 L2.k")
  expect_manual_row_approx(s4, "^\\s*--\\.\\s*[|│]?", c(.5919243, .1730916, 3.42, 0.001, .252671, .9311776),
                           tol = tol6, occurrence = 3, label = "ex4 ys")
  expect_manual_row_approx(s4, "^\\s*L1\\.\\s*[|│]?", c(-.5659863, .2611008, -2.17, 0.030, -1.077734, -.0542381),
                           tol = tol6, occurrence = 4, label = "ex4 L.ys")
  expect_manual_row_approx(s4, "^\\s*L2\\.\\s*[|│]?", c(.1005433, .1610987, 0.62, 0.533, -.2152043, .4162908),
                           tol = tol6, occurrence = 3, label = "ex4 L2.ys")
  expect_manual_row_approx(s4, "^\\s*yr1980\\s*[|│]?", c(.0006378, .0168042, 0.04, 0.970, -.0322978, .0335734),
                           tol = tol6, label = "ex4 yr1980")
  expect_manual_row_approx(s4, "^\\s*yr1981\\s*[|│]?", c(-.0550044, .0313389, -1.76, 0.079, -.1164275, .0064187),
                           tol = tol6, label = "ex4 yr1981")
  expect_manual_row_approx(s4, "^\\s*yr1982\\s*[|│]?", c(-.075978, .0419276, -1.81, 0.070, -.1581545, .0061986),
                           tol = tol6, label = "ex4 yr1982")
  expect_manual_row_approx(s4, "^\\s*yr1983\\s*[|│]?", c(-.0740708, .0528381, -1.40, 0.161, -.1776315, .02949),
                           tol = tol6, label = "ex4 yr1983")
  expect_manual_row_approx(s4, "^\\s*yr1984\\s*[|│]?", c(-.0906606, .0642615, -1.41, 0.158, -.2166108, .0352896),
                           tol = tol6, label = "ex4 yr1984")
  expect_manual_row_approx(s4, "^\\s*year\\s*[|│]?", c(.0112155, .0116783, 0.96, 0.337, -.0116735, .0341045),
                           tol = tol6, label = "ex4 year")

  expect_identical(manual_tag(res, "EX4_TWOSTEP"), "twostep")
  expect_identical(manual_tag(res, "EX4_VCE"), "robust")
  expect_identical(manual_tag(res, "EX4_VCETYPE"), "WC-robust")
  expect_manual_num_approx(res, "EX4_CHI2", 1104.72, tol = 1e-2)

  sa <- manual_section(res, "EX4_ABOND_START", "EX4_END")
  expect_manual_row_approx(sa, "^\\s*1\\s*[|│]?", c(-2.1255, 0.0335), tol = c(1e-3, 1e-4), label = "ex4 abond order 1")
  expect_manual_row_approx(sa, "^\\s*2\\s*[|│]?", c(-.35166, 0.7251), tol = c(1e-3, 1e-4), label = "ex4 abond order 2")
})

test_that("xtabond: example 5 including a constant term", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX5_START"',
      "xtabond n l(0/1).w l(0/2).(k ys) yr1980-yr1984 year, lags(2) twostep vce(robust)",
      'display "EX5_ZRANK=" e(zrank)',
      'display "EX5_DFM=" e(df_m)',
      'display "EX5_CHI2=" e(chi2)',
      'display "EX5_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  s5 <- manual_section(res, "EX5_START", "EX5_END")
  expect_manual_output_match(s5, "Number of obs\\s*=\\s*611")
  expect_manual_output_match(s5, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s5, "Number of instruments\\s*=\\s*42")
  expect_manual_output_match(s5, "Wald chi2\\(16\\)\\s*=\\s*1104\\.72")
  expect_manual_output_match(s5, "Prob > chi2\\s*=\\s*0\\.0000")

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(s5, "^\\s*L1\\.\\s*[|│]?", c(.6287089, .1934138, 3.25, 0.001, .2496248, 1.007793),
                           tol = tol6, occurrence = 1, label = "ex5 L.n")
  expect_manual_row_approx(s5, "^\\s*L2\\.\\s*[|│]?", c(-.0651882, .0450501, -1.45, 0.148, -.1534847, .0231084),
                           tol = tol6, occurrence = 1, label = "ex5 L2.n")
  expect_manual_row_approx(s5, "^\\s*--\\.\\s*[|│]?", c(-.5257597, .1546107, -3.40, 0.001, -.828791, -.2227284),
                           tol = tol6, occurrence = 1, label = "ex5 w")
  expect_manual_row_approx(s5, "^\\s*L1\\.\\s*[|│]?", c(.3112899, .2030006, 1.53, 0.125, -.086584, .7091638),
                           tol = tol6, occurrence = 2, label = "ex5 L.w")
  expect_manual_row_approx(s5, "^\\s*--\\.\\s*[|│]?", c(.2783619, .0728019, 3.82, 0.000, .1356728, .4210511),
                           tol = tol6, occurrence = 2, label = "ex5 k")
  expect_manual_row_approx(s5, "^\\s*L1\\.\\s*[|│]?", c(.0140994, .0924575, 0.15, 0.879, -.167114, .1953129),
                           tol = tol6, occurrence = 3, label = "ex5 L.k")
  expect_manual_row_approx(s5, "^\\s*L2\\.\\s*[|│]?", c(-.0402484, .0432745, -0.93, 0.352, -.1250649, .0445681),
                           tol = tol6, occurrence = 2, label = "ex5 L2.k")
  expect_manual_row_approx(s5, "^\\s*--\\.\\s*[|│]?", c(.5919243, .1730916, 3.42, 0.001, .252671, .9311776),
                           tol = tol6, occurrence = 3, label = "ex5 ys")
  expect_manual_row_approx(s5, "^\\s*L1\\.\\s*[|│]?", c(-.5659863, .2611008, -2.17, 0.030, -1.077734, -.0542381),
                           tol = tol6, occurrence = 4, label = "ex5 L.ys")
  expect_manual_row_approx(s5, "^\\s*L2\\.\\s*[|│]?", c(.1005433, .1610987, 0.62, 0.533, -.2152043, .4162908),
                           tol = tol6, occurrence = 3, label = "ex5 L2.ys")
  expect_manual_row_approx(s5, "^\\s*yr1980\\s*[|│]?", c(.0006378, .0168042, 0.04, 0.970, -.0322978, .0335734),
                           tol = tol6, label = "ex5 yr1980")
  expect_manual_row_approx(s5, "^\\s*yr1981\\s*[|│]?", c(-.0550044, .0313389, -1.76, 0.079, -.1164275, .0064187),
                           tol = tol6, label = "ex5 yr1981")
  expect_manual_row_approx(s5, "^\\s*yr1982\\s*[|│]?", c(-.075978, .0419276, -1.81, 0.070, -.1581545, .0061986),
                           tol = tol6, label = "ex5 yr1982")
  expect_manual_row_approx(s5, "^\\s*yr1983\\s*[|│]?", c(-.0740708, .0528381, -1.40, 0.161, -.1776315, .02949),
                           tol = tol6, label = "ex5 yr1983")
  expect_manual_row_approx(s5, "^\\s*yr1984\\s*[|│]?", c(-.0906606, .0642615, -1.41, 0.158, -.2166108, .0352896),
                           tol = tol6, label = "ex5 yr1984")
  expect_manual_row_approx(s5, "^\\s*year\\s*[|│]?", c(.0112155, .0116783, 0.96, 0.337, -.0116735, .0341045),
                           tol = tol6, label = "ex5 year")
  expect_manual_row_approx(s5, "^\\s*_cons\\s*[|│]?", c(-21.53725, 23.23138, -0.93, 0.354, -67.06992, 23.99542),
                           tol = tol6, label = "ex5 _cons")

  expect_manual_output_match(s5, "Instruments for level equation")
  expect_manual_output_match(s5, "Standard:\\s*_cons")
  expect_manual_num_approx(res, "EX5_ZRANK", 42, tol = 1e-6)
  expect_manual_num_approx(res, "EX5_DFM", 16, tol = 1e-6)
  expect_manual_num_approx(res, "EX5_CHI2", 1104.72, tol = 1e-2)
})

test_that("xtabond: example 6 predetermined covariates", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX6_START"',
      "xtabond n l(0/1).ys yr1980-yr1984 year, lags(2) twostep pre(w, lag(1,.)) pre(k, lag(2,.)) noconstant vce(robust)",
      'display "EX6_ZRANK=" e(zrank)',
      'display "EX6_CHI2=" e(chi2)',
      'display "EX6_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  s6 <- manual_section(res, "EX6_START", "EX6_END")
  expect_manual_output_match(s6, "Number of obs\\s*=\\s*611")
  expect_manual_output_match(s6, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s6, "Number of instruments\\s*=\\s*83")
  expect_manual_output_match(s6, "Wald chi2\\(15\\)\\s*=\\s*958\\.30")
  expect_manual_output_match(s6, "Prob > chi2\\s*=\\s*0\\.0000")

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(s6, "^\\s*L1\\.\\s*[|│]?", c(.8580958, .1265515, 6.78, 0.000, .6100594, 1.106132),
                           tol = tol6, occurrence = 1, label = "ex6 L.n")
  expect_manual_row_approx(s6, "^\\s*L2\\.\\s*[|│]?", c(-.081207, .0760703, -1.07, 0.286, -.2303022, .0678881),
                           tol = tol6, occurrence = 1, label = "ex6 L2.n")
  expect_manual_row_approx(s6, "^\\s*--\\.\\s*[|│]?", c(-.6910855, .1387684, -4.98, 0.000, -.9630666, -.4191044),
                           tol = tol6, occurrence = 1, label = "ex6 w")
  expect_manual_row_approx(s6, "^\\s*L1\\.\\s*[|│]?", c(.5961712, .1497338, 3.98, 0.000, .3026982, .8896441),
                           tol = tol6, occurrence = 2, label = "ex6 L.w")
  expect_manual_row_approx(s6, "^\\s*--\\.\\s*[|│]?", c(.4140654, .1382788, 2.99, 0.003, .1430439, .6850868),
                           tol = tol6, occurrence = 2, label = "ex6 k")
  expect_manual_row_approx(s6, "^\\s*L1\\.\\s*[|│]?", c(-.1537048, .1220244, -1.26, 0.208, -.3928681, .0854586),
                           tol = tol6, occurrence = 3, label = "ex6 L.k")
  expect_manual_row_approx(s6, "^\\s*L2\\.\\s*[|│]?", c(-.1025833, .0710886, -1.44, 0.149, -.2419143, .0367477),
                           tol = tol6, occurrence = 2, label = "ex6 L2.k")
  expect_manual_row_approx(s6, "^\\s*--\\.\\s*[|│]?", c(.6936392, .1728623, 4.01, 0.000, .3548354, 1.032443),
                           tol = tol6, occurrence = 3, label = "ex6 ys")
  expect_manual_row_approx(s6, "^\\s*L1\\.\\s*[|│]?", c(-.8773678, .2183085, -4.02, 0.000, -1.305245, -.449491),
                           tol = tol6, occurrence = 4, label = "ex6 L.ys")
  expect_manual_row_approx(s6, "^\\s*yr1980\\s*[|│]?", c(-.0072451, .017163, -0.42, 0.673, -.0408839, .0263938),
                           tol = tol6, label = "ex6 yr1980")
  expect_manual_row_approx(s6, "^\\s*yr1981\\s*[|│]?", c(-.0609608, .030207, -2.02, 0.044, -.1201655, -.0017561),
                           tol = tol6, label = "ex6 yr1981")
  expect_manual_row_approx(s6, "^\\s*yr1982\\s*[|│]?", c(-.1130369, .0454826, -2.49, 0.013, -.2021812, -.0238926),
                           tol = tol6, label = "ex6 yr1982")
  expect_manual_row_approx(s6, "^\\s*yr1983\\s*[|│]?", c(-.1335249, .0600213, -2.22, 0.026, -.2511645, -.0158853),
                           tol = tol6, label = "ex6 yr1983")
  expect_manual_row_approx(s6, "^\\s*yr1984\\s*[|│]?", c(-.1623177, .0725434, -2.24, 0.025, -.3045001, -.0201352),
                           tol = tol6, label = "ex6 yr1984")
  expect_manual_row_approx(s6, "^\\s*year\\s*[|│]?", c(.0264501, .0119329, 2.22, 0.027, .003062, .0498381),
                           tol = tol6, label = "ex6 year")

  expect_manual_output_match(s6, "GMM-type:\\s*L\\(2/\\.\\)\\.n L\\(1/\\.\\)\\.L\\.w L\\(1/\\.\\)\\.L2\\.k")
  expect_manual_output_match(s6, "Standard:\\s*D\\.ys LD\\.ys D\\.yr1980 D\\.yr1981 D\\.yr1982 D\\.yr1983 D\\.yr1984")
  expect_manual_num_approx(res, "EX6_ZRANK", 83, tol = 1e-6)
  expect_manual_num_approx(res, "EX6_CHI2", 958.30, tol = 1e-2)
})

test_that("xtabond: example 7 endogenous covariates", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX7_START"',
      "xtabond n l(0/1).ys yr1980-yr1984 year, lags(2) twostep endogenous(w, lag(1,.)) endogenous(k, lag(2,.)) noconstant vce(robust)",
      'display "EX7_ZRANK=" e(zrank)',
      'display "EX7_CHI2=" e(chi2)',
      'display "EX7_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  s7 <- manual_section(res, "EX7_START", "EX7_END")
  expect_manual_output_match(s7, "Number of obs\\s*=\\s*611")
  expect_manual_output_match(s7, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s7, "Number of instruments\\s*=\\s*71")
  expect_manual_output_match(s7, "Wald chi2\\(15\\)\\s*=\\s*967\\.61")
  expect_manual_output_match(s7, "Prob > chi2\\s*=\\s*0\\.0000")

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(s7, "^\\s*L1\\.\\s*[|│]?", c(.6640937, .1278908, 5.19, 0.000, .4134323, .914755),
                           tol = tol6, occurrence = 1, label = "ex7 L.n")
  expect_manual_row_approx(s7, "^\\s*L2\\.\\s*[|│]?", c(-.041283, .081801, -0.50, 0.614, -.2016101, .1190441),
                           tol = tol6, occurrence = 1, label = "ex7 L2.n")
  expect_manual_row_approx(s7, "^\\s*--\\.\\s*[|│]?", c(-.7143942, .13083, -5.46, 0.000, -.9708162, -.4579721),
                           tol = tol6, occurrence = 1, label = "ex7 w")
  expect_manual_row_approx(s7, "^\\s*L1\\.\\s*[|│]?", c(.3644198, .184758, 1.97, 0.049, .0023008, .7265388),
                           tol = tol6, occurrence = 2, label = "ex7 L.w")
  expect_manual_row_approx(s7, "^\\s*--\\.\\s*[|│]?", c(.5028874, .1205419, 4.17, 0.000, .2666296, .7391452),
                           tol = tol6, occurrence = 2, label = "ex7 k")
  expect_manual_row_approx(s7, "^\\s*L1\\.\\s*[|│]?", c(-.2160842, .0972855, -2.22, 0.026, -.4067603, -.025408),
                           tol = tol6, occurrence = 3, label = "ex7 L.k")
  expect_manual_row_approx(s7, "^\\s*L2\\.\\s*[|│]?", c(-.0549654, .0793673, -0.69, 0.489, -.2105225, .1005917),
                           tol = tol6, occurrence = 2, label = "ex7 L2.k")
  expect_manual_row_approx(s7, "^\\s*--\\.\\s*[|│]?", c(.5989356, .1779731, 3.37, 0.001, .2501148, .9477564),
                           tol = tol6, occurrence = 3, label = "ex7 ys")
  expect_manual_row_approx(s7, "^\\s*L1\\.\\s*[|│]?", c(-.6770367, .1961166, -3.45, 0.001, -1.061418, -.2926553),
                           tol = tol6, occurrence = 4, label = "ex7 L.ys")
  expect_manual_row_approx(s7, "^\\s*yr1980\\s*[|│]?", c(-.0061122, .0155287, -0.39, 0.694, -.0365478, .0243235),
                           tol = tol6, label = "ex7 yr1980")
  expect_manual_row_approx(s7, "^\\s*yr1981\\s*[|│]?", c(-.04715, .0298348, -1.58, 0.114, -.1056252, .0113251),
                           tol = tol6, label = "ex7 yr1981")
  expect_manual_row_approx(s7, "^\\s*yr1982\\s*[|│]?", c(-.0817646, .0486049, -1.68, 0.093, -.1770285, .0134993),
                           tol = tol6, label = "ex7 yr1982")
  expect_manual_row_approx(s7, "^\\s*yr1983\\s*[|│]?", c(-.0939251, .0675804, -1.39, 0.165, -.2263802, .0385299),
                           tol = tol6, label = "ex7 yr1983")
  expect_manual_row_approx(s7, "^\\s*yr1984\\s*[|│]?", c(-.117228, .0804716, -1.46, 0.145, -.2749493, .0404934),
                           tol = tol6, label = "ex7 yr1984")
  expect_manual_row_approx(s7, "^\\s*year\\s*[|│]?", c(.0208857, .0103485, 2.02, 0.044, .0006031, .0411684),
                           tol = tol6, label = "ex7 year")

  expect_manual_output_match(s7, "GMM-type:\\s*L\\(2/\\.\\)\\.n L\\(2/\\.\\)\\.L\\.w L\\(2/\\.\\)\\.L2\\.k")
  expect_manual_num_approx(res, "EX7_ZRANK", 71, tol = 1e-6)
  expect_manual_num_approx(res, "EX7_CHI2", 967.61, tol = 1e-2)
})

test_that("xtabond: example 8 restricting the number of instruments", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX8_START"',
      "xtabond n l(0/1).ys yr1980-yr1984 year, lags(2) twostep pre(w, lag(1,3)) pre(k, lag(2,3)) noconstant vce(robust)",
      'display "EX8_ZRANK=" e(zrank)',
      'display "EX8_CHI2=" e(chi2)',
      'display "EX8_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  s8 <- manual_section(res, "EX8_START", "EX8_END")
  expect_manual_output_match(s8, "Number of obs\\s*=\\s*611")
  expect_manual_output_match(s8, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s8, "Number of instruments\\s*=\\s*67")
  expect_manual_output_match(s8, "Wald chi2\\(15\\)\\s*=\\s*1116\\.89")
  expect_manual_output_match(s8, "Prob > chi2\\s*=\\s*0\\.0000")

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(s8, "^\\s*L1\\.\\s*[|│]?", c(.931121, .1456964, 6.39, 0.000, .6455612, 1.216681),
                           tol = tol6, occurrence = 1, label = "ex8 L.n")
  expect_manual_row_approx(s8, "^\\s*L2\\.\\s*[|│]?", c(-.0759918, .0854356, -0.89, 0.374, -.2434425, .0914589),
                           tol = tol6, occurrence = 1, label = "ex8 L2.n")
  expect_manual_row_approx(s8, "^\\s*--\\.\\s*[|│]?", c(-.6475372, .1687931, -3.84, 0.000, -.9783656, -.3167089),
                           tol = tol6, occurrence = 1, label = "ex8 w")
  expect_manual_row_approx(s8, "^\\s*L1\\.\\s*[|│]?", c(.6906238, .1789698, 3.86, 0.000, .3398493, 1.041398),
                           tol = tol6, occurrence = 2, label = "ex8 L.w")
  expect_manual_row_approx(s8, "^\\s*--\\.\\s*[|│]?", c(.3788106, .1848137, 2.05, 0.040, .0165824, .7410389),
                           tol = tol6, occurrence = 2, label = "ex8 k")
  expect_manual_row_approx(s8, "^\\s*L1\\.\\s*[|│]?", c(-.2158533, .1446198, -1.49, 0.136, -.4993028, .0675962),
                           tol = tol6, occurrence = 3, label = "ex8 L.k")
  expect_manual_row_approx(s8, "^\\s*L2\\.\\s*[|│]?", c(-.0914584, .0852267, -1.07, 0.283, -.2584997, .0755829),
                           tol = tol6, occurrence = 2, label = "ex8 L2.k")
  expect_manual_row_approx(s8, "^\\s*--\\.\\s*[|│]?", c(.7324964, .176748, 4.14, 0.000, .3860766, 1.078916),
                           tol = tol6, occurrence = 3, label = "ex8 ys")
  expect_manual_row_approx(s8, "^\\s*L1\\.\\s*[|│]?", c(-.9428141, .2735472, -3.45, 0.001, -1.478957, -.4066715),
                           tol = tol6, occurrence = 4, label = "ex8 L.ys")
  expect_manual_row_approx(s8, "^\\s*yr1980\\s*[|│]?", c(-.0102389, .0172473, -0.59, 0.553, -.0440431, .0235652),
                           tol = tol6, label = "ex8 yr1980")
  expect_manual_row_approx(s8, "^\\s*yr1981\\s*[|│]?", c(-.0763495, .0296992, -2.57, 0.010, -.1345589, -.0181402),
                           tol = tol6, label = "ex8 yr1981")
  expect_manual_row_approx(s8, "^\\s*yr1982\\s*[|│]?", c(-.1373829, .0441833, -3.11, 0.002, -.2239806, -.0507853),
                           tol = tol6, label = "ex8 yr1982")
  expect_manual_row_approx(s8, "^\\s*yr1983\\s*[|│]?", c(-.1825149, .0613674, -2.97, 0.003, -.3027928, -.0622369),
                           tol = tol6, label = "ex8 yr1983")
  expect_manual_row_approx(s8, "^\\s*yr1984\\s*[|│]?", c(-.2314023, .0753669, -3.07, 0.002, -.3791186, -.083686),
                           tol = tol6, label = "ex8 yr1984")
  expect_manual_row_approx(s8, "^\\s*year\\s*[|│]?", c(.0310012, .0119167, 2.60, 0.009, .0076448, .0543576),
                           tol = tol6, label = "ex8 year")

  expect_manual_output_match(s8, "GMM-type:\\s*L\\(2/\\.\\)\\.n L\\(1/3\\)\\.L\\.w L\\(1/3\\)\\.L2\\.k")
  expect_manual_num_approx(res, "EX8_ZRANK", 67, tol = 1e-6)
  expect_manual_num_approx(res, "EX8_CHI2", 1116.89, tol = 1e-2)
})

test_that("xtabond: example 9 missing observations in middle of panels vs if qualifier", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX9A_START"',
      "replace n=. if year==1980",
      "xtabond n l(0/1).w l(0/2).(k ys) yr1980-yr1984 year, lags(2) noconstant vce(robust)",
      'display "EX9A_N=" e(N)',
      'display "EX9A_NG=" e(N_g)',
      'display "EX9A_ZRANK=" e(zrank)',
      'display "EX9A_CHI2=" e(chi2)',
      'display "EX9B_START"',
      'use "abdata.dta", clear',
      "xtabond n l(0/1).w l(0/2).(k ys) yr1980-yr1984 year if year!=1980, lags(2) noconstant vce(robust)",
      'display "EX9B_N=" e(N)',
      'display "EX9B_NG=" e(N_g)',
      'display "EX9B_ZRANK=" e(zrank)',
      'display "EX9B_CHI2=" e(chi2)',
      'display "EX9_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)

  s9a <- manual_section(res, "EX9A_START", "EX9B_START")
  expect_manual_output_match(s9a, "\\(140 real changes made, 140 to missing\\)")
  expect_manual_output_match(s9a, "note: yr1980 omitted from div\\(\\) because of collinearity")
  expect_manual_output_match(s9a, "note: yr1981 omitted from div\\(\\) because of collinearity")
  expect_manual_output_match(s9a, "note: yr1982 omitted from div\\(\\) because of collinearity")
  expect_manual_output_match(s9a, "note: yr1980 omitted because of collinearity")
  expect_manual_output_match(s9a, "note: yr1981 omitted because of collinearity")
  expect_manual_output_match(s9a, "note: yr1982 omitted because of collinearity")
  expect_manual_output_match(s9a, "Number of obs\\s*=\\s*115")
  expect_manual_output_match(s9a, "Number of groups\\s*=\\s*101")
  expect_manual_output_match(s9a, "min\\s*=\\s*1")
  expect_manual_output_match(s9a, "avg\\s*=\\s*1\\.138614")
  expect_manual_output_match(s9a, "max\\s*=\\s*2")
  expect_manual_output_match(s9a, "Number of instruments\\s*=\\s*18")
  expect_manual_output_match(s9a, "Wald chi2\\(12\\)\\s*=\\s*44\\.48")
  expect_manual_output_match(s9a, "Prob > chi2\\s*=\\s*0\\.0000")

  expect_manual_row_approx(s9a, "^\\s*L1\\.\\s*[|│]?", c(.1790577, .2204682, 0.81, 0.417, -.253052, .6111674),
                           tol = tol6, occurrence = 1, label = "ex9a L.n")
  expect_manual_row_approx(s9a, "^\\s*L2\\.\\s*[|│]?", c(.0214253, .0488476, 0.44, 0.661, -.0743143, .1171649),
                           tol = tol6, occurrence = 1, label = "ex9a L2.n")
  expect_manual_row_approx(s9a, "^\\s*--\\.\\s*[|│]?", c(-.2513405, .1402114, -1.79, 0.073, -.5261498, .0234689),
                           tol = tol6, occurrence = 1, label = "ex9a w")
  expect_manual_row_approx(s9a, "^\\s*L1\\.\\s*[|│]?", c(.1983952, .1445875, 1.37, 0.170, -.0849912, .4817815),
                           tol = tol6, occurrence = 2, label = "ex9a L.w")
  expect_manual_row_approx(s9a, "^\\s*--\\.\\s*[|│]?", c(.3983149, .0883352, 4.51, 0.000, .2251811, .5714488),
                           tol = tol6, occurrence = 2, label = "ex9a k")
  expect_manual_row_approx(s9a, "^\\s*L1\\.\\s*[|│]?", c(-.025125, .0909236, -0.28, 0.782, -.203332, .1530821),
                           tol = tol6, occurrence = 3, label = "ex9a L.k")
  expect_manual_row_approx(s9a, "^\\s*L2\\.\\s*[|│]?", c(-.0359338, .0623382, -0.58, 0.564, -.1581144, .0862468),
                           tol = tol6, occurrence = 2, label = "ex9a L2.k")
  expect_manual_row_approx(s9a, "^\\s*--\\.\\s*[|│]?", c(.3663201, .3824893, 0.96, 0.338, -.3833451, 1.115985),
                           tol = tol6, occurrence = 3, label = "ex9a ys")
  expect_manual_row_approx(s9a, "^\\s*L1\\.\\s*[|│]?", c(-.6319976, .4823958, -1.31, 0.190, -1.577476, .3134807),
                           tol = tol6, occurrence = 4, label = "ex9a L.ys")
  expect_manual_row_approx(s9a, "^\\s*L2\\.\\s*[|│]?", c(.5318404, .4105269, 1.30, 0.195, -.2727775, 1.336458),
                           tol = tol6, occurrence = 3, label = "ex9a L2.ys")
  expect_manual_row_approx(s9a, "^\\s*yr1983\\s*[|│]?", c(-.0047543, .024855, -0.19, 0.848, -.0534692, .0439606),
                           tol = tol6, label = "ex9a yr1983")
  expect_manual_output_match(s9a, "^\\s*yr1984\\s*[|│]?\\s+0\\s+\\(omitted\\)")
  expect_manual_row_approx(s9a, "^\\s*year\\s*[|│]?", c(.0014465, .010355, 0.14, 0.889, -.0188489, .0217419),
                           tol = tol6, label = "ex9a year")
  expect_manual_output_match(s9a, "Standard:\\s*D\\.w LD\\.w D\\.k LD\\.k L2D\\.k D\\.ys LD\\.ys L2D\\.ys D\\.yr1983")
  expect_manual_output_match(s9a, "D\\.yr1984 D\\.year")

  expect_manual_num_approx(res, "EX9A_N", 115, tol = 1e-6)
  expect_manual_num_approx(res, "EX9A_NG", 101, tol = 1e-6)
  expect_manual_num_approx(res, "EX9A_ZRANK", 18, tol = 1e-6)
  expect_manual_num_approx(res, "EX9A_CHI2", 44.48, tol = 1e-2)

  s9b <- manual_section(res, "EX9B_START", "EX9_END")
  expect_manual_output_match(s9b, "note: yr1980 omitted from div\\(\\) because of collinearity")
  expect_manual_output_match(s9b, "note: yr1980 omitted because of collinearity")
  expect_manual_output_match(s9b, "Number of obs\\s*=\\s*473")
  expect_manual_output_match(s9b, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s9b, "min\\s*=\\s*3")
  expect_manual_output_match(s9b, "avg\\s*=\\s*3\\.378571")
  expect_manual_output_match(s9b, "max\\s*=\\s*5")
  expect_manual_output_match(s9b, "Number of instruments\\s*=\\s*37")
  expect_manual_output_match(s9b, "Wald chi2\\(15\\)\\s*=\\s*1041\\.61")
  expect_manual_output_match(s9b, "Prob > chi2\\s*=\\s*0\\.0000")

  expect_manual_row_approx(s9b, "^\\s*L1\\.\\s*[|│]?", c(.7210062, .1321214, 5.46, 0.000, .4620531, .9799593),
                           tol = tol6, occurrence = 1, label = "ex9b L.n")
  expect_manual_row_approx(s9b, "^\\s*L2\\.\\s*[|│]?", c(-.0960646, .0570547, -1.68, 0.092, -.2078898, .0157606),
                           tol = tol6, occurrence = 1, label = "ex9b L2.n")
  expect_manual_row_approx(s9b, "^\\s*--\\.\\s*[|│]?", c(-.6684175, .1739484, -3.84, 0.000, -1.00935, -.3274849),
                           tol = tol6, occurrence = 1, label = "ex9b w")
  expect_manual_row_approx(s9b, "^\\s*L1\\.\\s*[|│]?", c(.482322, .1647185, 2.93, 0.003, .1594797, .8051642),
                           tol = tol6, occurrence = 2, label = "ex9b L.w")
  expect_manual_row_approx(s9b, "^\\s*--\\.\\s*[|│]?", c(.3802777, .0728546, 5.22, 0.000, .2374853, .5230701),
                           tol = tol6, occurrence = 2, label = "ex9b k")
  expect_manual_row_approx(s9b, "^\\s*L1\\.\\s*[|│]?", c(-.104598, .088597, -1.18, 0.238, -.278245, .069049),
                           tol = tol6, occurrence = 3, label = "ex9b L.k")
  expect_manual_row_approx(s9b, "^\\s*L2\\.\\s*[|│]?", c(-.0272055, .0379994, -0.72, 0.474, -.101683, .0472721),
                           tol = tol6, occurrence = 2, label = "ex9b L2.k")
  expect_manual_row_approx(s9b, "^\\s*--\\.\\s*[|│]?", c(.4655989, .1864368, 2.50, 0.013, .1001895, .8310082),
                           tol = tol6, occurrence = 3, label = "ex9b ys")
  expect_manual_row_approx(s9b, "^\\s*L1\\.\\s*[|│]?", c(-.8562492, .2187886, -3.91, 0.000, -1.285067, -.4274315),
                           tol = tol6, occurrence = 4, label = "ex9b L.ys")
  expect_manual_row_approx(s9b, "^\\s*L2\\.\\s*[|│]?", c(.0896556, .1440035, 0.62, 0.534, -.192586, .3718972),
                           tol = tol6, occurrence = 3, label = "ex9b L2.ys")
  expect_manual_row_approx(s9b, "^\\s*yr1981\\s*[|│]?", c(-.0711626, .0205299, -3.47, 0.001, -.1114005, -.0309247),
                           tol = tol6, label = "ex9b yr1981")
  expect_manual_row_approx(s9b, "^\\s*yr1982\\s*[|│]?", c(-.1212749, .0334659, -3.62, 0.000, -.1868669, -.0556829),
                           tol = tol6, label = "ex9b yr1982")
  expect_manual_row_approx(s9b, "^\\s*yr1983\\s*[|│]?", c(-.1470248, .0461714, -3.18, 0.001, -.2375191, -.0565305),
                           tol = tol6, label = "ex9b yr1983")
  expect_manual_row_approx(s9b, "^\\s*yr1984\\s*[|│]?", c(-.1519021, .0543904, -2.79, 0.005, -.2585054, -.0452988),
                           tol = tol6, label = "ex9b yr1984")
  expect_manual_row_approx(s9b, "^\\s*year\\s*[|│]?", c(.0203277, .0108732, 1.87, 0.062, -.0009833, .0416387),
                           tol = tol6, label = "ex9b year")
  expect_manual_output_match(s9b, "Standard:\\s*D\\.w LD\\.w D\\.k LD\\.k L2D\\.k D\\.ys LD\\.ys L2D\\.ys D\\.yr1981")
  expect_manual_output_match(s9b, "D\\.yr1982 D\\.yr1983 D\\.yr1984 D\\.year")

  expect_manual_num_approx(res, "EX9B_N", 473, tol = 1e-6)
  expect_manual_num_approx(res, "EX9B_NG", 140, tol = 1e-6)
  expect_manual_num_approx(res, "EX9B_ZRANK", 37, tol = 1e-6)
  expect_manual_num_approx(res, "EX9B_CHI2", 1041.61, tol = 1e-2)
})
