# Stata 19 Longitudinal-Data/Panel-Data Reference Manual — xtdpd
# https://www.stata.com/manuals/xtxtdpd.pdf
#
# Examples 1-5 all use abdata (140 UK firms, 1976-1984 unbalanced panel):
#   1: Arellano-Bond estimator reproducing [XT] xtabond ex. 1 + id==140 list
#   2: Predetermined variables (strict definition) reproducing xtabond ex. 6
#   3: Weaker definition of predetermined variables (101 instruments)
#   4: System estimator reproducing [XT] xtdpdsys ex. 2 (95 instruments)
#   5: Allowing for MA(1) errors (diff and system, before & after estat sargan)

test_that("xtdpd: example 1 Arellano-Bond estimator and id==140 data listing", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX1_START"',
      "xtdpd L(0/2).n L(0/1).w L(0/2).(k ys) yr1980-yr1984 year, noconstant div(L(0/1).w L(0/2).(k ys) yr1980-yr1984 year) dgmmiv(n)",
      'display "EX1_CMD=" e(cmd)',
      'display "EX1_DEPVAR=" e(depvar)',
      'display "EX1_IVAR=" e(ivar)',
      'display "EX1_TVAR=" e(tvar)',
      'display "EX1_VCE=" e(vce)',
      'display "EX1_N=" e(N)',
      'display "EX1_NG=" e(N_g)',
      'display "EX1_DFM=" e(df_m)',
      'display "EX1_ZRANK=" e(zrank)',
      'display "EX1_CHI2=" e(chi2)',
      'display "EX1_LIST_START"',
      "list id year n L2.n dl2.n if id==140",
      'display "EX1_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  s1 <- manual_section(res, "EX1_START", "EX1_LIST_START")
  expect_manual_output_match(s1, "Dynamic panel-data estimation")
  expect_manual_output_match(s1, "Number of obs\\s*=\\s*611")
  expect_manual_output_match(s1, "Group variable:\\s*id")
  expect_manual_output_match(s1, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s1, "Time variable:\\s*year")
  expect_manual_output_match(s1, "min\\s*=\\s*4")
  expect_manual_output_match(s1, "avg\\s*=\\s*4\\.364286")
  expect_manual_output_match(s1, "max\\s*=\\s*6")
  expect_manual_output_match(s1, "Number of instruments\\s*=\\s*41")
  expect_manual_output_match(s1, "Wald chi2\\(16\\)\\s*=\\s*1757\\.07")
  expect_manual_output_match(s1, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(s1, "One-step results")

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(s1, "^\\s*L1\\.\\s*[|│]?", c(.6862261, .1486163, 4.62, 0.000, .3949435, .9775088),
                           tol = tol6, occurrence = 1, label = "ex1 L.n")
  expect_manual_row_approx(s1, "^\\s*L2\\.\\s*[|│]?", c(-.0853582, .0444365, -1.92, 0.055, -.1724523, .0017358),
                           tol = tol6, occurrence = 1, label = "ex1 L2.n")
  expect_manual_row_approx(s1, "^\\s*--\\.\\s*[|│]?", c(-.6078208, .0657694, -9.24, 0.000, -.7367265, -.4789151),
                           tol = tol6, occurrence = 1, label = "ex1 w")
  expect_manual_row_approx(s1, "^\\s*L1\\.\\s*[|│]?", c(.3926237, .1092374, 3.59, 0.000, .1785222, .6067251),
                           tol = tol6, occurrence = 2, label = "ex1 L.w")
  expect_manual_row_approx(s1, "^\\s*--\\.\\s*[|│]?", c(.3568456, .0370314, 9.64, 0.000, .2842653, .4294259),
                           tol = tol6, occurrence = 2, label = "ex1 k")
  expect_manual_row_approx(s1, "^\\s*L1\\.\\s*[|│]?", c(-.0580012, .0583051, -0.99, 0.320, -.172277, .0562747),
                           tol = tol6, occurrence = 3, label = "ex1 L.k")
  expect_manual_row_approx(s1, "^\\s*L2\\.\\s*[|│]?", c(-.0199475, .0416274, -0.48, 0.632, -.1015357, .0616408),
                           tol = tol6, occurrence = 2, label = "ex1 L2.k")
  expect_manual_row_approx(s1, "^\\s*--\\.\\s*[|│]?", c(.6085073, .1345412, 4.52, 0.000, .3448115, .8722031),
                           tol = tol6, occurrence = 3, label = "ex1 ys")
  expect_manual_row_approx(s1, "^\\s*L1\\.\\s*[|│]?", c(-.7111651, .1844599, -3.86, 0.000, -1.0727, -.3496304),
                           tol = tol6, occurrence = 4, label = "ex1 L.ys")
  expect_manual_row_approx(s1, "^\\s*L2\\.\\s*[|│]?", c(.1057969, .1428568, 0.74, 0.459, -.1741974, .3857912),
                           tol = tol6, occurrence = 3, label = "ex1 L2.ys")
  expect_manual_row_approx(s1, "^\\s*yr1980\\s*[|│]?", c(.0029062, .0212705, 0.14, 0.891, -.0387832, .0445957),
                           tol = tol6, label = "ex1 yr1980")
  expect_manual_row_approx(s1, "^\\s*yr1981\\s*[|│]?", c(-.0404378, .0354707, -1.14, 0.254, -.1099591, .0290836),
                           tol = tol6, label = "ex1 yr1981")
  expect_manual_row_approx(s1, "^\\s*yr1982\\s*[|│]?", c(-.0652767, .048209, -1.35, 0.176, -.1597646, .0292111),
                           tol = tol6, label = "ex1 yr1982")
  expect_manual_row_approx(s1, "^\\s*yr1983\\s*[|│]?", c(-.0690928, .0627354, -1.10, 0.271, -.1920521, .0538664),
                           tol = tol6, label = "ex1 yr1983")
  expect_manual_row_approx(s1, "^\\s*yr1984\\s*[|│]?", c(-.0650302, .0781322, -0.83, 0.405, -.2181665, .0881061),
                           tol = tol6, label = "ex1 yr1984")
  expect_manual_row_approx(s1, "^\\s*year\\s*[|│]?", c(.0095545, .0142073, 0.67, 0.501, -.0182912, .0374002),
                           tol = tol6, label = "ex1 year")

  expect_manual_output_match(s1, "Instruments for differenced equation")
  expect_manual_output_match(s1, "GMM-type:\\s*L\\(2/\\.\\)\\.n")
  expect_manual_output_match(s1, "Standard:\\s*D\\.w LD\\.w D\\.k LD\\.k L2D\\.k D\\.ys LD\\.ys L2D\\.ys D\\.yr1980")
  expect_manual_output_match(s1, "D\\.yr1981 D\\.yr1982 D\\.yr1983 D\\.yr1984 D\\.year")

  expect_identical(manual_tag(res, "EX1_CMD"), "xtdpd")
  expect_identical(manual_tag(res, "EX1_DEPVAR"), "n")
  expect_identical(manual_tag(res, "EX1_IVAR"), "id")
  expect_identical(manual_tag(res, "EX1_TVAR"), "year")
  expect_identical(manual_tag(res, "EX1_VCE"), "gmm")
  expect_manual_num_approx(res, "EX1_N", 611, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_NG", 140, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_DFM", 16, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_ZRANK", 41, tol = 1e-6)
  expect_manual_num_approx(res, "EX1_CHI2", 1757.07, tol = 1e-2)

  # Technical note listing for panel id == 140.
  sl <- manual_section(res, "EX1_LIST_START", "EX1_END")
  expect_manual_row_approx(sl, "^\\s*1023\\.\\s*[|│]?", c(140, 1976, .4324315), tol = 1e-5, label = "id140 1976")
  expect_manual_row_approx(sl, "^\\s*1024\\.\\s*[|│]?", c(140, 1977, .3694925), tol = 1e-5, label = "id140 1977")
  expect_manual_row_approx(sl, "^\\s*1025\\.\\s*[|│]?", c(140, 1978, .3541718, .4324315), tol = 1e-5, label = "id140 1978")
  expect_manual_row_approx(sl, "^\\s*1026\\.\\s*[|│]?", c(140, 1979, .3632532, .3694925, -.0629391), tol = 1e-5, label = "id140 1979")
  expect_manual_row_approx(sl, "^\\s*1027\\.\\s*[|│]?", c(140, 1980, .3371863, .3541718, -.0153207), tol = 1e-5, label = "id140 1980")
  expect_manual_row_approx(sl, "^\\s*1028\\.\\s*[|│]?", c(140, 1981, .285179, .3632532, .0090815), tol = 1e-5, label = "id140 1981")
  expect_manual_row_approx(sl, "^\\s*1029\\.\\s*[|│]?", c(140, 1982, .1756326, .3371863, -.026067), tol = 1e-5, label = "id140 1982")
  expect_manual_row_approx(sl, "^\\s*1030\\.\\s*[|│]?", c(140, 1983, .1275133, .285179, -.0520073), tol = 1e-5, label = "id140 1983")
  expect_manual_row_approx(sl, "^\\s*1031\\.\\s*[|│]?", c(140, 1984, .0889263, .1756326, -.1095464), tol = 1e-5, label = "id140 1984")
})

test_that("xtdpd: example 2 strict predetermined variables", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX2_START"',
      "xtdpd L(0/2).n L(0/1).(w ys) L(0/2).k yr1980-yr1984 year, div(L(0/1).(ys) yr1980-yr1984 year) dgmmiv(n) dgmmiv(L.w L2.k, lag(1 .)) twostep noconstant vce(robust)",
      'display "EX2_ZRANK=" e(zrank)',
      'display "EX2_CHI2=" e(chi2)',
      'display "EX2_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  s2 <- manual_section(res, "EX2_START", "EX2_END")
  expect_manual_output_match(s2, "Number of obs\\s*=\\s*611")
  expect_manual_output_match(s2, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s2, "Number of instruments\\s*=\\s*83")
  expect_manual_output_match(s2, "Wald chi2\\(15\\)\\s*=\\s*958\\.30")
  expect_manual_output_match(s2, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(s2, "Two-step results")
  expect_manual_output_match(s2, "WC-robust")

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  # Order in table: n(L1,L2), w(--,L1), ys(--,L1), k(--,L1,L2), yr1980..yr1984, year
  expect_manual_row_approx(s2, "^\\s*L1\\.\\s*[|│]?", c(.8580958, .1265515, 6.78, 0.000, .6100594, 1.106132),
                           tol = tol6, occurrence = 1, label = "ex2 L.n")
  expect_manual_row_approx(s2, "^\\s*L2\\.\\s*[|│]?", c(-.081207, .0760703, -1.07, 0.286, -.2303022, .0678881),
                           tol = tol6, occurrence = 1, label = "ex2 L2.n")
  expect_manual_row_approx(s2, "^\\s*--\\.\\s*[|│]?", c(-.6910855, .1387684, -4.98, 0.000, -.9630666, -.4191044),
                           tol = tol6, occurrence = 1, label = "ex2 w")
  expect_manual_row_approx(s2, "^\\s*L1\\.\\s*[|│]?", c(.5961712, .1497338, 3.98, 0.000, .3026982, .8896441),
                           tol = tol6, occurrence = 2, label = "ex2 L.w")
  expect_manual_row_approx(s2, "^\\s*--\\.\\s*[|│]?", c(.6936392, .1728623, 4.01, 0.000, .3548354, 1.032443),
                           tol = tol6, occurrence = 2, label = "ex2 ys")
  expect_manual_row_approx(s2, "^\\s*L1\\.\\s*[|│]?", c(-.8773678, .2183085, -4.02, 0.000, -1.305245, -.449491),
                           tol = tol6, occurrence = 3, label = "ex2 L.ys")
  expect_manual_row_approx(s2, "^\\s*--\\.\\s*[|│]?", c(.4140654, .1382788, 2.99, 0.003, .1430439, .6850868),
                           tol = tol6, occurrence = 3, label = "ex2 k")
  expect_manual_row_approx(s2, "^\\s*L1\\.\\s*[|│]?", c(-.1537048, .1220244, -1.26, 0.208, -.3928681, .0854586),
                           tol = tol6, occurrence = 4, label = "ex2 L.k")
  expect_manual_row_approx(s2, "^\\s*L2\\.\\s*[|│]?", c(-.1025833, .0710886, -1.44, 0.149, -.2419143, .0367477),
                           tol = tol6, occurrence = 2, label = "ex2 L2.k")
  expect_manual_row_approx(s2, "^\\s*yr1980\\s*[|│]?", c(-.0072451, .017163, -0.42, 0.673, -.0408839, .0263938),
                           tol = tol6, label = "ex2 yr1980")
  expect_manual_row_approx(s2, "^\\s*yr1981\\s*[|│]?", c(-.0609608, .030207, -2.02, 0.044, -.1201655, -.0017561),
                           tol = tol6, label = "ex2 yr1981")
  expect_manual_row_approx(s2, "^\\s*yr1982\\s*[|│]?", c(-.1130369, .0454826, -2.49, 0.013, -.2021812, -.0238926),
                           tol = tol6, label = "ex2 yr1982")
  expect_manual_row_approx(s2, "^\\s*yr1983\\s*[|│]?", c(-.1335249, .0600213, -2.22, 0.026, -.2511645, -.0158853),
                           tol = tol6, label = "ex2 yr1983")
  expect_manual_row_approx(s2, "^\\s*yr1984\\s*[|│]?", c(-.1623177, .0725434, -2.24, 0.025, -.3045001, -.0201352),
                           tol = tol6, label = "ex2 yr1984")
  expect_manual_row_approx(s2, "^\\s*year\\s*[|│]?", c(.0264501, .0119329, 2.22, 0.027, .003062, .0498381),
                           tol = tol6, label = "ex2 year")

  expect_manual_output_match(s2, "GMM-type:\\s*L\\(2/\\.\\)\\.n L\\(1/\\.\\)\\.L\\.w L\\(1/\\.\\)\\.L2\\.k")
  expect_manual_num_approx(res, "EX2_ZRANK", 83, tol = 1e-6)
  expect_manual_num_approx(res, "EX2_CHI2", 958.30, tol = 1e-2)
})

test_that("xtdpd: example 3 weaker definition of predetermined variables", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX3_START"',
      "xtdpd L(0/2).n L(0/1).(w ys) L(0/2).k yr1980-yr1984 year, div(L(0/1).(ys) yr1980-yr1984 year) dgmmiv(n) dgmmiv(w k, lag(1 .)) twostep noconstant vce(robust)",
      'display "EX3_ZRANK=" e(zrank)',
      'display "EX3_CHI2=" e(chi2)',
      'display "EX3_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  s3 <- manual_section(res, "EX3_START", "EX3_END")
  expect_manual_output_match(s3, "Number of obs\\s*=\\s*611")
  expect_manual_output_match(s3, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s3, "Number of instruments\\s*=\\s*101")
  expect_manual_output_match(s3, "Wald chi2\\(15\\)\\s*=\\s*879\\.53")
  expect_manual_output_match(s3, "Prob > chi2\\s*=\\s*0\\.0000")

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(s3, "^\\s*L1\\.\\s*[|│]?", c(.6343155, .1221058, 5.19, 0.000, .3949925, .8736384),
                           tol = tol6, occurrence = 1, label = "ex3 L.n")
  expect_manual_row_approx(s3, "^\\s*L2\\.\\s*[|│]?", c(-.0871247, .0704816, -1.24, 0.216, -.2252661, .0510168),
                           tol = tol6, occurrence = 1, label = "ex3 L2.n")
  expect_manual_row_approx(s3, "^\\s*--\\.\\s*[|│]?", c(-.720063, .1133359, -6.35, 0.000, -.9421973, -.4979287),
                           tol = tol6, occurrence = 1, label = "ex3 w")
  expect_manual_row_approx(s3, "^\\s*L1\\.\\s*[|│]?", c(.238069, .1223186, 1.95, 0.052, -.0016712, .4778091),
                           tol = tol6, occurrence = 2, label = "ex3 L.w")
  expect_manual_row_approx(s3, "^\\s*--\\.\\s*[|│]?", c(.5999718, .1653036, 3.63, 0.000, .2759827, .923961),
                           tol = tol6, occurrence = 2, label = "ex3 ys")
  expect_manual_row_approx(s3, "^\\s*L1\\.\\s*[|│]?", c(-.5674808, .1656411, -3.43, 0.001, -.8921314, -.2428303),
                           tol = tol6, occurrence = 3, label = "ex3 L.ys")
  expect_manual_row_approx(s3, "^\\s*--\\.\\s*[|│]?", c(.3931997, .0986673, 3.99, 0.000, .1998153, .5865842),
                           tol = tol6, occurrence = 3, label = "ex3 k")
  expect_manual_row_approx(s3, "^\\s*L1\\.\\s*[|│]?", c(-.0019641, .0772814, -0.03, 0.980, -.1534329, .1495047),
                           tol = tol6, occurrence = 4, label = "ex3 L.k")
  expect_manual_row_approx(s3, "^\\s*L2\\.\\s*[|│]?", c(-.0231165, .0487317, -0.47, 0.635, -.1186288, .0723958),
                           tol = tol6, occurrence = 2, label = "ex3 L2.k")
  expect_manual_row_approx(s3, "^\\s*yr1980\\s*[|│]?", c(-.006209, .0162138, -0.38, 0.702, -.0379875, .0255694),
                           tol = tol6, label = "ex3 yr1980")
  expect_manual_row_approx(s3, "^\\s*yr1981\\s*[|│]?", c(-.0398491, .0313794, -1.27, 0.204, -.1013516, .0216535),
                           tol = tol6, label = "ex3 yr1981")
  expect_manual_row_approx(s3, "^\\s*yr1982\\s*[|│]?", c(-.0525715, .0397346, -1.32, 0.186, -.1304498, .0253068),
                           tol = tol6, label = "ex3 yr1982")
  expect_manual_row_approx(s3, "^\\s*yr1983\\s*[|│]?", c(-.0451175, .051418, -0.88, 0.380, -.145895, .05566),
                           tol = tol6, label = "ex3 yr1983")
  expect_manual_row_approx(s3, "^\\s*yr1984\\s*[|│]?", c(-.0437772, .0614391, -0.71, 0.476, -.1641955, .0766412),
                           tol = tol6, label = "ex3 yr1984")
  expect_manual_row_approx(s3, "^\\s*year\\s*[|│]?", c(.0173374, .0108665, 1.60, 0.111, -.0039605, .0386352),
                           tol = tol6, label = "ex3 year")

  expect_manual_output_match(s3, "GMM-type:\\s*L\\(2/\\.\\)\\.n L\\(1/\\.\\)\\.w L\\(1/\\.\\)\\.k")
  expect_manual_num_approx(res, "EX3_ZRANK", 101, tol = 1e-6)
  expect_manual_num_approx(res, "EX3_CHI2", 879.53, tol = 1e-2)
})

test_that("xtdpd: example 4 system estimator with predetermined variables", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX4_START"',
      "xtdpd L(0/1).n L(0/2).(w k) yr1980-yr1984 year, div(yr1980-yr1984 year) dgmmiv(n) dgmmiv(L2.(w k), lag(1 .)) lgmmiv(n L1.(w k)) vce(robust) hascons",
      'display "EX4_SYSTEM=" e(system)',
      'display "EX4_N=" e(N)',
      'display "EX4_ZRANK=" e(zrank)',
      'display "EX4_CHI2=" e(chi2)',
      'display "EX4_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  s4 <- manual_section(res, "EX4_START", "EX4_END")
  expect_manual_output_match(s4, "Number of obs\\s*=\\s*751")
  expect_manual_output_match(s4, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s4, "min\\s*=\\s*5")
  expect_manual_output_match(s4, "avg\\s*=\\s*5\\.364286")
  expect_manual_output_match(s4, "max\\s*=\\s*7")
  expect_manual_output_match(s4, "Number of instruments\\s*=\\s*95")
  expect_manual_output_match(s4, "Wald chi2\\(13\\)\\s*=\\s*7562\\.80")
  expect_manual_output_match(s4, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(s4, "One-step results")
  expect_manual_output_match(s4, "Robust")

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)
  expect_manual_row_approx(s4, "^\\s*L1\\.\\s*[|│]?", c(.913278, .0460602, 19.83, 0.000, .8230017, 1.003554),
                           tol = tol6, occurrence = 1, label = "ex4 L.n")
  expect_manual_row_approx(s4, "^\\s*--\\.\\s*[|│]?", c(-.728159, .1019044, -7.15, 0.000, -.927888, -.5284301),
                           tol = tol6, occurrence = 1, label = "ex4 w")
  expect_manual_row_approx(s4, "^\\s*L1\\.\\s*[|│]?", c(.5602737, .1939617, 2.89, 0.004, .1801156, .9404317),
                           tol = tol6, occurrence = 2, label = "ex4 L.w")
  expect_manual_row_approx(s4, "^\\s*L2\\.\\s*[|│]?", c(-.0523028, .1487653, -0.35, 0.725, -.3438774, .2392718),
                           tol = tol6, occurrence = 1, label = "ex4 L2.w")
  expect_manual_row_approx(s4, "^\\s*--\\.\\s*[|│]?", c(.4820097, .0760787, 6.34, 0.000, .3328983, .6311212),
                           tol = tol6, occurrence = 2, label = "ex4 k")
  expect_manual_row_approx(s4, "^\\s*L1\\.\\s*[|│]?", c(-.2846944, .0831902, -3.42, 0.001, -.4477442, -.1216446),
                           tol = tol6, occurrence = 3, label = "ex4 L.k")
  expect_manual_row_approx(s4, "^\\s*L2\\.\\s*[|│]?", c(-.1394181, .0405709, -3.44, 0.001, -.2189356, -.0599006),
                           tol = tol6, occurrence = 2, label = "ex4 L2.k")
  expect_manual_row_approx(s4, "^\\s*yr1980\\s*[|│]?", c(-.0325146, .0216371, -1.50, 0.133, -.0749226, .0098935),
                           tol = tol6, label = "ex4 yr1980")
  expect_manual_row_approx(s4, "^\\s*yr1981\\s*[|│]?", c(-.0726116, .0346482, -2.10, 0.036, -.1405207, -.0047024),
                           tol = tol6, label = "ex4 yr1981")
  expect_manual_row_approx(s4, "^\\s*yr1982\\s*[|│]?", c(-.0477038, .0451914, -1.06, 0.291, -.1362772, .0408696),
                           tol = tol6, label = "ex4 yr1982")
  expect_manual_row_approx(s4, "^\\s*yr1983\\s*[|│]?", c(-.0396264, .0558734, -0.71, 0.478, -.1491362, .0698835),
                           tol = tol6, label = "ex4 yr1983")
  expect_manual_row_approx(s4, "^\\s*yr1984\\s*[|│]?", c(-.0810383, .0736648, -1.10, 0.271, -.2254186, .063342),
                           tol = tol6, label = "ex4 yr1984")
  expect_manual_row_approx(s4, "^\\s*year\\s*[|│]?", c(.0192741, .0145326, 1.33, 0.185, -.0092092, .0477574),
                           tol = tol6, label = "ex4 year")
  expect_manual_row_approx(s4, "^\\s*_cons\\s*[|│]?", c(-37.34972, 28.77747, -1.30, 0.194, -93.75252, 19.05308),
                           tol = tol6, label = "ex4 _cons")

  expect_manual_output_match(s4, "GMM-type:\\s*L\\(2/\\.\\)\\.n L\\(1/\\.\\)\\.L2\\.w L\\(1/\\.\\)\\.L2\\.k")
  expect_manual_output_match(s4, "Standard:\\s*D\\.yr1980 D\\.yr1981 D\\.yr1982 D\\.yr1983 D\\.yr1984 D\\.year")
  expect_manual_output_match(s4, "Instruments for level equation")
  expect_manual_output_match(s4, "GMM-type:\\s*LD\\.n L2D\\.w L2D\\.k")
  expect_manual_output_match(s4, "Standard:\\s*_cons")

  expect_identical(manual_tag(res, "EX4_SYSTEM"), "system")
  expect_manual_num_approx(res, "EX4_N", 751, tol = 1e-6)
  expect_manual_num_approx(res, "EX4_ZRANK", 95, tol = 1e-6)
  expect_manual_num_approx(res, "EX4_CHI2", 7562.80, tol = 1e-2)
})

test_that("xtdpd: example 5 allowing for MA(1) errors (difference and system)", {
  res <- run_manual_example(
    c(
      'use "abdata.dta", clear',
      'display "EX5A_START"',
      "xtdpd L(0/1).n L(0/2).(w k) yr1980-yr1984 year, div(L(0/1).(w k) yr1980-yr1984 year) dgmmiv(n) hascons",
      "estat sargan",
      'display "EX5B_START"',
      "xtdpd L(0/1).n L(0/2).(w k) yr1980-yr1984 year, div(L(0/1).(w k) yr1980-yr1984 year) dgmmiv(n, lag(3 .)) hascons",
      'display "EX5B_SARGAN_START"',
      "estat sargan",
      'display "EX5C_START"',
      "xtdpd L(0/1).n L(0/2).(w k) yr1980-yr1984 year, div(L(0/1).(w k) yr1980-yr1984 year) dgmmiv(n) lgmmiv(n) hascons",
      "estat sargan",
      'display "EX5D_START"',
      "xtdpd L(0/1).n L(0/2).(w k) yr1980-yr1984 year, div(L(0/1).(w k) yr1980-yr1984 year) dgmmiv(n, lag(3 .)) lgmmiv(n, lag(2)) hascons",
      'display "EX5D_SARGAN_START"',
      "estat sargan",
      'display "EX5_END"'
    ),
    data = "abdata"
  )

  expect_identical(res$status, 0L, info = res$output)

  tol6 <- c(1e-4, 1e-4, 1e-2, 1e-3, 1e-4, 1e-4)

  # 5a: i.i.d. difference model Sargan rejects.
  s5a <- manual_section(res, "EX5A_START", "EX5B_START")
  expect_manual_output_match(s5a, "chi2\\(24\\)\\s*=\\s*49\\.70094")
  expect_manual_output_match(s5a, "Prob > chi2\\s*=\\s*0\\.0015")

  # 5b: MA(1) difference model.
  s5b <- manual_section(res, "EX5B_START", "EX5B_SARGAN_START")
  expect_manual_output_match(s5b, "Number of obs\\s*=\\s*751")
  expect_manual_output_match(s5b, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s5b, "Number of instruments\\s*=\\s*32")
  expect_manual_output_match(s5b, "Wald chi2\\(13\\)\\s*=\\s*1195\\.04")
  expect_manual_output_match(s5b, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(s5b, "^\\s*L1\\.\\s*[|│]?", c(.8696303, .2014473, 4.32, 0.000, .4748008, 1.26446),
                           tol = tol6, occurrence = 1, label = "ex5b L.n")
  expect_manual_row_approx(s5b, "^\\s*--\\.\\s*[|│]?", c(-.5802971, .0762659, -7.61, 0.000, -.7297756, -.4308187),
                           tol = tol6, occurrence = 1, label = "ex5b w")
  expect_manual_row_approx(s5b, "^\\s*L1\\.\\s*[|│]?", c(.2918658, .1543883, 1.89, 0.059, -.0107296, .5944613),
                           tol = tol6, occurrence = 2, label = "ex5b L.w")
  expect_manual_row_approx(s5b, "^\\s*L2\\.\\s*[|│]?", c(-.5903459, .2995123, -1.97, 0.049, -1.177379, -.0033126),
                           tol = tol6, occurrence = 1, label = "ex5b L2.w")
  expect_manual_row_approx(s5b, "^\\s*--\\.\\s*[|│]?", c(.3428139, .0447916, 7.65, 0.000, .2550239, .4306039),
                           tol = tol6, occurrence = 2, label = "ex5b k")
  expect_manual_row_approx(s5b, "^\\s*L1\\.\\s*[|│]?", c(-.1383918, .0825823, -1.68, 0.094, -.3002502, .0234665),
                           tol = tol6, occurrence = 3, label = "ex5b L.k")
  expect_manual_row_approx(s5b, "^\\s*L2\\.\\s*[|│]?", c(-.0260956, .1535855, -0.17, 0.865, -.3271177, .2749265),
                           tol = tol6, occurrence = 2, label = "ex5b L2.k")
  expect_manual_row_approx(s5b, "^\\s*yr1980\\s*[|│]?", c(-.0036873, .0301587, -0.12, 0.903, -.0627973, .0554226),
                           tol = tol6, label = "ex5b yr1980")
  expect_manual_row_approx(s5b, "^\\s*yr1981\\s*[|│]?", c(.00218, .0592014, 0.04, 0.971, -.1138526, .1182125),
                           tol = tol6, label = "ex5b yr1981")
  expect_manual_row_approx(s5b, "^\\s*yr1982\\s*[|│]?", c(.0782939, .0897622, 0.87, 0.383, -.0976367, .2542246),
                           tol = tol6, label = "ex5b yr1982")
  expect_manual_row_approx(s5b, "^\\s*yr1983\\s*[|│]?", c(.1734231, .1308914, 1.32, 0.185, -.0831193, .4299655),
                           tol = tol6, label = "ex5b yr1983")
  expect_manual_row_approx(s5b, "^\\s*yr1984\\s*[|│]?", c(.2400685, .1734456, 1.38, 0.166, -.0998787, .5800157),
                           tol = tol6, label = "ex5b yr1984")
  expect_manual_row_approx(s5b, "^\\s*year\\s*[|│]?", c(-.0354681, .0309963, -1.14, 0.253, -.0962198, .0252836),
                           tol = tol6, label = "ex5b year")
  expect_manual_row_approx(s5b, "^\\s*_cons\\s*[|│]?", c(73.13706, 62.61443, 1.17, 0.243, -49.58496, 195.8591),
                           tol = tol6, label = "ex5b _cons")
  expect_manual_output_match(s5b, "GMM-type:\\s*L\\(3/\\.\\)\\.n")
  expect_manual_output_match(s5b, "Standard:\\s*D\\.w LD\\.w D\\.k LD\\.k D\\.yr1980 D\\.yr1981 D\\.yr1982 D\\.yr1983")

  s5bs <- manual_section(res, "EX5B_SARGAN_START", "EX5C_START")
  expect_manual_output_match(s5bs, "chi2\\(18\\)\\s*=\\s*20\\.80081")
  expect_manual_output_match(s5bs, "Prob > chi2\\s*=\\s*0\\.2896")

  # 5c: i.i.d. system model Sargan rejects.
  s5c <- manual_section(res, "EX5C_START", "EX5D_START")
  expect_manual_output_match(s5c, "chi2\\(31\\)\\s*=\\s*59\\.22907")
  expect_manual_output_match(s5c, "Prob > chi2\\s*=\\s*0\\.0017")

  # 5d: MA(1) system model.
  s5d <- manual_section(res, "EX5D_START", "EX5D_SARGAN_START")
  expect_manual_output_match(s5d, "Number of obs\\s*=\\s*751")
  expect_manual_output_match(s5d, "Number of groups\\s*=\\s*140")
  expect_manual_output_match(s5d, "Number of instruments\\s*=\\s*38")
  expect_manual_output_match(s5d, "Wald chi2\\(13\\)\\s*=\\s*3680\\.01")
  expect_manual_output_match(s5d, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_row_approx(s5d, "^\\s*L1\\.\\s*[|│]?", c(.9603675, .095608, 10.04, 0.000, .7729794, 1.147756),
                           tol = tol6, occurrence = 1, label = "ex5d L.n")
  expect_manual_row_approx(s5d, "^\\s*--\\.\\s*[|│]?", c(-.5433987, .068835, -7.89, 0.000, -.6783128, -.4084845),
                           tol = tol6, occurrence = 1, label = "ex5d w")
  expect_manual_row_approx(s5d, "^\\s*L1\\.\\s*[|│]?", c(.4356183, .0881727, 4.94, 0.000, .262803, .6084336),
                           tol = tol6, occurrence = 2, label = "ex5d L.w")
  expect_manual_row_approx(s5d, "^\\s*L2\\.\\s*[|│]?", c(-.2785721, .1115061, -2.50, 0.012, -.4971201, -.0600241),
                           tol = tol6, occurrence = 1, label = "ex5d L2.w")
  expect_manual_row_approx(s5d, "^\\s*--\\.\\s*[|│]?", c(.3139331, .0419054, 7.49, 0.000, .2317999, .3960662),
                           tol = tol6, occurrence = 2, label = "ex5d k")
  expect_manual_row_approx(s5d, "^\\s*L1\\.\\s*[|│]?", c(-.160103, .0546915, -2.93, 0.003, -.2672963, -.0529096),
                           tol = tol6, occurrence = 3, label = "ex5d L.k")
  expect_manual_row_approx(s5d, "^\\s*L2\\.\\s*[|│]?", c(-.1295766, .0507752, -2.55, 0.011, -.2290943, -.030059),
                           tol = tol6, occurrence = 2, label = "ex5d L2.k")
  expect_manual_row_approx(s5d, "^\\s*yr1980\\s*[|│]?", c(-.0200704, .0248954, -0.81, 0.420, -.0688644, .0287236),
                           tol = tol6, label = "ex5d yr1980")
  expect_manual_row_approx(s5d, "^\\s*yr1981\\s*[|│]?", c(-.0425838, .0422155, -1.01, 0.313, -.1253246, .040157),
                           tol = tol6, label = "ex5d yr1981")
  expect_manual_row_approx(s5d, "^\\s*yr1982\\s*[|│]?", c(.0048723, .0600938, 0.08, 0.935, -.1129093, .122654),
                           tol = tol6, label = "ex5d yr1982")
  expect_manual_row_approx(s5d, "^\\s*yr1983\\s*[|│]?", c(.0458978, .0785687, 0.58, 0.559, -.1080941, .1998897),
                           tol = tol6, label = "ex5d yr1983")
  expect_manual_row_approx(s5d, "^\\s*yr1984\\s*[|│]?", c(.0633219, .1026188, 0.62, 0.537, -.1378074, .2644511),
                           tol = tol6, label = "ex5d yr1984")
  expect_manual_row_approx(s5d, "^\\s*year\\s*[|│]?", c(-.0075599, .019059, -0.40, 0.692, -.0449148, .029795),
                           tol = tol6, label = "ex5d year")
  expect_manual_row_approx(s5d, "^\\s*_cons\\s*[|│]?", c(16.20856, 38.00619, 0.43, 0.670, -58.28221, 90.69932),
                           tol = tol6, label = "ex5d _cons")
  expect_manual_output_match(s5d, "GMM-type:\\s*L\\(3/\\.\\)\\.n")
  expect_manual_output_match(s5d, "GMM-type:\\s*L2D\\.n")

  s5ds <- manual_section(res, "EX5D_SARGAN_START", "EX5_END")
  expect_manual_output_match(s5ds, "chi2\\(24\\)\\s*=\\s*27\\.22585")
  expect_manual_output_match(s5ds, "Prob > chi2\\s*=\\s*0\\.2940")
})
