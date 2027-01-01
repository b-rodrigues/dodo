# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtdpdsys
# https://www.stata.com/manuals/xtxtdpdsys.pdf
#
# Examples 1-2 use abdata (140 UK firms, 1976-1984 unbalanced panel):
#   1: Comparison xtabond vs xtdpdsys one-step robust estimator + estat abond
#   2: System estimator with predetermined covariates pre(w k, lag(2, .))

test_that("xtdpdsys: example 1 xtabond comparison, xtdpdsys, and estat abond", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX1A_START"',
      "xtabond n L(0/2).(w k) yr1980-yr1984 year, vce(robust)",
      'display "EX1B_START"',
      "xtdpdsys n L(0/2).(w k) yr1980-yr1984 year, vce(robust)",
      'display "EX1B_CMD=" e(cmd)',
      'display "EX1B_SYSTEM=" e(system)',
      'display "EX1B_DEPVAR=" e(depvar)',
      'display "EX1B_IVAR=" e(ivar)',
      'display "EX1B_TVAR=" e(tvar)',
      'display "EX1B_VCE=" e(vce)',
      'display "EX1B_N=" e(N)',
      'display "EX1B_NG=" e(N_g)',
      'display "EX1B_DFM=" e(df_m)',
      'display "EX1B_ZRANK=" e(zrank)',
      'display "EX1B_CHI2=" e(chi2)',
      'display "EX1B_ARM1=" e(arm1)',
      'display "EX1B_ARM2=" e(arm2)',
      'display "EX1C_START"',
      "estat abond",
      'display "EX1_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)

  # 1A: comparison xtabond.
  s1a <- manual_section(res, "EX1A_START", "EX1B_START")
  expect_manual_output_match(s1a, "Arellano-\\s*Bond dynamic panel-data estimation")
  expect_manual_output_match(s1a, "Number of obs\\s*=\\s*611")
  expect_manual_output_match(s1a, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s1a, "min\\s*=\\s*4")
  expect_manual_output_match(s1a, "avg\\s*=\\s*4\\.364286")
  expect_manual_output_match(s1a, "max\\s*=\\s*6")
  expect_manual_output_match(s1a, "Number of instruments\\s*=\\s*40")
  expect_manual_output_match(s1a, "Wald chi2\\(13\\)\\s*=\\s*1318\\.68")
  expect_manual_output_match(s1a, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(s1a, "One-step results")
  expect_manual_output_match(s1a, "Robust")

  expect_manual_row_approx(s1a, "^\\s*L1\\.\\s*[|│]?", c(.6286618, .1161942, 5.41, 0.000, .4009254, .8563983),
                           tol = tol6, occurrence = 1, label = "ex1a L.n")
  expect_manual_row_approx(s1a, "^\\s*--\\.\\s*[|│]?", c(-.5104249, .1904292, -2.68, 0.007, -.8836592, -.1371906),
                           tol = tol6, occurrence = 1, label = "ex1a w")
  expect_manual_row_approx(s1a, "^\\s*L1\\.\\s*[|│]?", c(.2891446, .140946, 2.05, 0.040, .0128954, .5653937),
                           tol = tol6, occurrence = 2, label = "ex1a L.w")
  expect_manual_row_approx(s1a, "^\\s*L2\\.\\s*[|│]?", c(-.0443653, .0768135, -0.58, 0.564, -.194917, .1061865),
                           tol = tol6, occurrence = 1, label = "ex1a L2.w")
  expect_manual_row_approx(s1a, "^\\s*--\\.\\s*[|│]?", c(.3556923, .0603274, 5.90, 0.000, .2374528, .4739318),
                           tol = tol6, occurrence = 2, label = "ex1a k")
  expect_manual_row_approx(s1a, "^\\s*L1\\.\\s*[|│]?", c(-.0457102, .0699732, -0.65, 0.514, -.1828552, .0914348),
                           tol = tol6, occurrence = 3, label = "ex1a L.k")
  expect_manual_row_approx(s1a, "^\\s*L2\\.\\s*[|│]?", c(-.0619721, .0328589, -1.89, 0.059, -.1263743, .0024301),
                           tol = tol6, occurrence = 2, label = "ex1a L2.k")
  expect_manual_row_approx(s1a, "^\\s*yr1980\\s*[|│]?", c(-.0282422, .0166363, -1.70, 0.090, -.0608488, .0043643),
                           tol = tol6, label = "ex1a yr1980")
  expect_manual_row_approx(s1a, "^\\s*yr1981\\s*[|│]?", c(-.0694052, .028961, -2.40, 0.017, -.1261677, -.0126426),
                           tol = tol6, label = "ex1a yr1981")
  expect_manual_row_approx(s1a, "^\\s*yr1982\\s*[|│]?", c(-.0523678, .0423433, -1.24, 0.216, -.1353591, .0306235),
                           tol = tol6, label = "ex1a yr1982")
  expect_manual_row_approx(s1a, "^\\s*yr1983\\s*[|│]?", c(-.0256599, .0533747, -0.48, 0.631, -.1302723, .0789525),
                           tol = tol6, label = "ex1a yr1983")
  expect_manual_row_approx(s1a, "^\\s*yr1984\\s*[|│]?", c(-.0093229, .0696241, -0.13, 0.893, -.1457837, .1271379),
                           tol = tol6, label = "ex1a yr1984")
  expect_manual_row_approx(s1a, "^\\s*year\\s*[|│]?", c(.0019575, .0119481, 0.16, 0.870, -.0214604, .0253754),
                           tol = tol6, label = "ex1a year")
  expect_manual_row_approx(s1a, "^\\s*_cons\\s*[|│]?", c(-2.543221, 23.97919, -0.11, 0.916, -49.54158, 44.45514),
                           tol = tol6, label = "ex1a _cons")
  expect_manual_output_match(s1a, "GMM-type:\\s*L\\(2/\\.\\)\\.n")
  expect_manual_output_match(s1a, "Standard:\\s*D\\.w LD\\.w L2D\\.w D\\.k LD\\.k L2D\\.k D\\.yr1980 D\\.yr1981 D\\.yr1982")
  expect_manual_output_match(s1a, "Instruments for level equation")
  expect_manual_output_match(s1a, "Standard:\\s*_cons")

  # 1B: xtdpdsys system estimator.
  s1b <- manual_section(res, "EX1B_START", "EX1C_START")
  expect_manual_output_match(s1b, "System dynamic panel-data estimation")
  expect_manual_output_match(s1b, "Number of obs\\s*=\\s*751")
  expect_manual_output_match(s1b, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s1b, "min\\s*=\\s*5")
  expect_manual_output_match(s1b, "avg\\s*=\\s*5\\.364286")
  expect_manual_output_match(s1b, "max\\s*=\\s*7")
  expect_manual_output_match(s1b, "Number of instruments\\s*=\\s*47")
  expect_manual_output_match(s1b, "Wald chi2\\(13\\)\\s*=\\s*2579\\.96")
  expect_manual_output_match(s1b, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(s1b, "One-step results")
  expect_manual_output_match(s1b, "Robust")

  expect_manual_row_approx(s1b, "^\\s*L1\\.\\s*[|│]?", c(.8221535, .093387, 8.80, 0.000, .6391184, 1.005189),
                           tol = tol6, occurrence = 1, label = "ex1b L.n")
  expect_manual_row_approx(s1b, "^\\s*--\\.\\s*[|│]?", c(-.5427935, .1881721, -2.88, 0.004, -.911604, -.1739831),
                           tol = tol6, occurrence = 1, label = "ex1b w")
  expect_manual_row_approx(s1b, "^\\s*L1\\.\\s*[|│]?", c(.3703602, .1656364, 2.24, 0.025, .0457189, .6950015),
                           tol = tol6, occurrence = 2, label = "ex1b L.w")
  expect_manual_row_approx(s1b, "^\\s*L2\\.\\s*[|│]?", c(-.0726314, .0907148, -0.80, 0.423, -.2504292, .1051664),
                           tol = tol6, occurrence = 1, label = "ex1b L2.w")
  expect_manual_row_approx(s1b, "^\\s*--\\.\\s*[|│]?", c(.3638069, .0657524, 5.53, 0.000, .2349346, .4926792),
                           tol = tol6, occurrence = 2, label = "ex1b k")
  expect_manual_row_approx(s1b, "^\\s*L1\\.\\s*[|│]?", c(-.1222996, .0701521, -1.74, 0.081, -.2597951, .015196),
                           tol = tol6, occurrence = 3, label = "ex1b L.k")
  expect_manual_row_approx(s1b, "^\\s*L2\\.\\s*[|│]?", c(-.0901355, .0344142, -2.62, 0.009, -.1575862, -.0226849),
                           tol = tol6, occurrence = 2, label = "ex1b L2.k")
  expect_manual_row_approx(s1b, "^\\s*yr1980\\s*[|│]?", c(-.0308622, .016946, -1.82, 0.069, -.0640757, .0023512),
                           tol = tol6, label = "ex1b yr1980")
  expect_manual_row_approx(s1b, "^\\s*yr1981\\s*[|│]?", c(-.0718417, .0293223, -2.45, 0.014, -.1293123, -.014371),
                           tol = tol6, label = "ex1b yr1981")
  expect_manual_row_approx(s1b, "^\\s*yr1982\\s*[|│]?", c(-.0384806, .0373631, -1.03, 0.303, -.1117111, .0347498),
                           tol = tol6, label = "ex1b yr1982")
  expect_manual_row_approx(s1b, "^\\s*yr1983\\s*[|│]?", c(-.0121768, .0498519, -0.24, 0.807, -.1098847, .0855311),
                           tol = tol6, label = "ex1b yr1983")
  expect_manual_row_approx(s1b, "^\\s*yr1984\\s*[|│]?", c(-.0050903, .0655011, -0.08, 0.938, -.1334701, .1232895),
                           tol = tol6, label = "ex1b yr1984")
  expect_manual_row_approx(s1b, "^\\s*year\\s*[|│]?", c(.0058631, .0119867, 0.49, 0.625, -.0176304, .0293566),
                           tol = tol6, label = "ex1b year")
  expect_manual_row_approx(s1b, "^\\s*_cons\\s*[|│]?", c(-10.59198, 23.92087, -0.44, 0.658, -57.47602, 36.29207),
                           tol = tol6, label = "ex1b _cons")
  expect_manual_output_match(s1b, "Instruments for level equation")
  expect_manual_output_match(s1b, "GMM-type:\\s*LD\\.n")
  expect_manual_output_match(s1b, "Standard:\\s*_cons")

  expect_identical(manual_tag(res, "EX1B_CMD"), "xtdpdsys")
  expect_identical(manual_tag(res, "EX1B_SYSTEM"), "system")
  expect_identical(manual_tag(res, "EX1B_DEPVAR"), "n")
  expect_identical(manual_tag(res, "EX1B_IVAR"), "id")
  expect_identical(manual_tag(res, "EX1B_TVAR"), "year")
  expect_identical(manual_tag(res, "EX1B_VCE"), "robust")
  expect_manual_num_approx(res, "EX1B_N", 751, tol = 1e-6)
  expect_manual_num_approx(res, "EX1B_NG", 140, tol = 1e-6)
  expect_manual_num_approx(res, "EX1B_DFM", 13, tol = 1e-6)
  expect_manual_num_approx(res, "EX1B_ZRANK", 47, tol = 1e-6)
  expect_manual_num_approx(res, "EX1B_CHI2", 2579.96, tol = 1e-2)
  expect_manual_num_approx(res, "EX1B_ARM1", -4.6414, tol = 1e-3)
  expect_manual_num_approx(res, "EX1B_ARM2", -1.0572, tol = 1e-3)

  # 1C: estat abond.
  s1c <- manual_section(res, "EX1C_START", "EX1_END")
  expect_manual_output_match(s1c, "Arellano-\\s*Bond test for zero autocorrelation in first-differenced errors")
  expect_manual_row_approx(s1c, "^\\s*1\\s*[|│]?", c(-4.6414, 0.0000), tol = c(1e-3, 1e-4), label = "ex1c abond 1")
  expect_manual_row_approx(s1c, "^\\s*2\\s*[|│]?", c(-1.0572, 0.2904), tol = c(1e-3, 1e-4), label = "ex1c abond 2")
})

test_that("xtdpdsys: example 2 predetermined covariates", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX2_START"',
      "xtdpdsys n yr1980-yr1984 year, pre(w k, lag(2, .)) vce(robust)",
      'display "EX2_N=" e(N)',
      'display "EX2_ZRANK=" e(zrank)',
      'display "EX2_CHI2=" e(chi2)',
      'display "EX2_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  s2 <- manual_section(res, "EX2_START", "EX2_END")
  expect_manual_output_match(s2, "System dynamic panel-data estimation")
  expect_manual_output_match(s2, "Number of obs\\s*=\\s*751")
  expect_manual_output_match(s2, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s2, "min\\s*=\\s*5")
  expect_manual_output_match(s2, "avg\\s*=\\s*5\\.364286")
  expect_manual_output_match(s2, "max\\s*=\\s*7")
  expect_manual_output_match(s2, "Number of instruments\\s*=\\s*95")
  expect_manual_output_match(s2, "Wald chi2\\(13\\)\\s*=\\s*7562\\.80")
  expect_manual_output_match(s2, "Prob > chi2\\s*=\\s*0\\.0000")

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(s2, "^\\s*L1\\.\\s*[|│]?", c(.913278, .0460602, 19.83, 0.000, .8230017, 1.003554),
                           tol = tol6, occurrence = 1, label = "ex2 L.n")
  expect_manual_row_approx(s2, "^\\s*--\\.\\s*[|│]?", c(-.728159, .1019044, -7.15, 0.000, -.927888, -.5284301),
                           tol = tol6, occurrence = 1, label = "ex2 w")
  expect_manual_row_approx(s2, "^\\s*L1\\.\\s*[|│]?", c(.5602737, .1939617, 2.89, 0.004, .1801156, .9404317),
                           tol = tol6, occurrence = 2, label = "ex2 L.w")
  expect_manual_row_approx(s2, "^\\s*L2\\.\\s*[|│]?", c(-.0523028, .1487653, -0.35, 0.725, -.3438774, .2392718),
                           tol = tol6, occurrence = 1, label = "ex2 L2.w")
  expect_manual_row_approx(s2, "^\\s*--\\.\\s*[|│]?", c(.4820097, .0760787, 6.34, 0.000, .3328983, .6311212),
                           tol = tol6, occurrence = 2, label = "ex2 k")
  expect_manual_row_approx(s2, "^\\s*L1\\.\\s*[|│]?", c(-.2846944, .0831902, -3.42, 0.001, -.4477442, -.1216446),
                           tol = tol6, occurrence = 3, label = "ex2 L.k")
  expect_manual_row_approx(s2, "^\\s*L2\\.\\s*[|│]?", c(-.1394181, .0405709, -3.44, 0.001, -.2189356, -.0599006),
                           tol = tol6, occurrence = 2, label = "ex2 L2.k")
  expect_manual_row_approx(s2, "^\\s*yr1980\\s*[|│]?", c(-.0325146, .0216371, -1.50, 0.133, -.0749226, .0098935),
                           tol = tol6, label = "ex2 yr1980")
  expect_manual_row_approx(s2, "^\\s*yr1981\\s*[|│]?", c(-.0726116, .0346482, -2.10, 0.036, -.1405207, -.0047024),
                           tol = tol6, label = "ex2 yr1981")
  expect_manual_row_approx(s2, "^\\s*yr1982\\s*[|│]?", c(-.0477038, .0451914, -1.06, 0.291, -.1362772, .0408696),
                           tol = tol6, label = "ex2 yr1982")
  expect_manual_row_approx(s2, "^\\s*yr1983\\s*[|│]?", c(-.0396264, .0558734, -0.71, 0.478, -.1491362, .0698835),
                           tol = tol6, label = "ex2 yr1983")
  expect_manual_row_approx(s2, "^\\s*yr1984\\s*[|│]?", c(-.0810383, .0736648, -1.10, 0.271, -.2254186, .063342),
                           tol = tol6, label = "ex2 yr1984")
  expect_manual_row_approx(s2, "^\\s*year\\s*[|│]?", c(.0192741, .0145326, 1.33, 0.185, -.0092092, .0477574),
                           tol = tol6, label = "ex2 year")
  expect_manual_row_approx(s2, "^\\s*_cons\\s*[|│]?", c(-37.34972, 28.77747, -1.30, 0.194, -93.75252, 19.05308),
                           tol = tol6, label = "ex2 _cons")

  expect_manual_output_match(s2, "GMM-type:\\s*L\\(2/\\.\\)\\.n L\\(1/\\.\\)\\.L2\\.w L\\(1/\\.\\)\\.L2\\.k")
  expect_manual_output_match(s2, "Standard:\\s*D\\.yr1980 D\\.yr1981 D\\.yr1982 D\\.yr1983 D\\.yr1984 D\\.year")
  expect_manual_output_match(s2, "Instruments for level equation")
  expect_manual_output_match(s2, "GMM-type:\\s*LD\\.n L2D\\.w L2D\\.k")
  expect_manual_output_match(s2, "Standard:\\s*_cons")

  expect_manual_num_approx(res, "EX2_N", 751, tol = 1e-6)
  expect_manual_num_approx(res, "EX2_ZRANK", 95, tol = 1e-6)
  expect_manual_num_approx(res, "EX2_CHI2", 7562.80, tol = 1e-2)
})
