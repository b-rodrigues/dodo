# Stata 19 Base Reference Manual — lrtest
# https://www.stata.com/manuals/rlrtest.pdf
#
# All offline examples from the manual (lbw.dta):
#   Example 1: Nested logistic models (full vs reduced) + Wald test
#   Example 2: Constrained logistic model (2.race = 3.race) + lrtest ..., stats
#   Example 3: Composite-model LR Chow test (white, black, other) + full interaction
#              model + testparm Wald Chow test

rlrtest_slice <- function(res, start_marker, end_marker = NULL) {
  i0 <- which(res$lines == start_marker)
  if (length(i0) == 0L) {
    return(list(lines = character(), output = res$output, workdir = res$workdir, status = res$status))
  }
  i0 <- i0[[1L]] + 1L
  i1 <- if (is.null(end_marker)) {
    length(res$lines)
  } else {
    j <- which(res$lines == end_marker)
    if (length(j) == 0L) length(res$lines) else j[[1L]] - 1L
  }
  lines <- if (i0 <= i1) res$lines[i0:i1] else character()
  list(lines = lines, output = paste(lines, collapse = "\n"), workdir = res$workdir, status = res$status)
}

test_that("lrtest: Example 1 nested logistic models, Wald test, and stored r()", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      'display "=== FULL ==="',
      "logistic low age lwt i.race smoke ptl ht ui",
      'display "=== TEST ==="',
      "test age lwt ptl ht",
      'display "T_CHI2=" %10.2f r(chi2)',
      'display "T_DF=" r(df)',
      'display "T_P=" %10.4f r(p)',
      "estimates store full",
      'display "=== REDUCED ==="',
      "logistic low i.race smoke ui",
      'display "=== LRTEST ==="',
      "lrtest full .",
      'display "LR_CHI2=" %10.2f r(chi2)',
      'display "LR_DF=" r(df)',
      'display "LR_P=" %10.4f r(p)',
      'display "=== END ==="'
    ),
    data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  full_blk <- rlrtest_slice(res, "=== FULL ===", "=== TEST ===")
  expect_manual_output_match(full_blk, "Logistic regression\\s+Number of obs\\s*=\\s+189")
  expect_manual_output_match(full_blk, "LR chi2\\(8\\)\\s*=\\s+33\\.22")
  expect_manual_output_match(full_blk, "Prob > chi2\\s*=\\s+0\\.0001")
  expect_manual_output_match(full_blk, "Log likelihood\\s*=\\s+-100\\.724\\s+Pseudo R2\\s*=\\s+0\\.1416")
  expect_manual_row_approx(full_blk, "^\\s*age\\s+",   c(0.9732636, 0.0354759, -0.74, 0.457, 0.9061578, 1.045339), tol = 1e-5, label = "full age")
  expect_manual_row_approx(full_blk, "^\\s*lwt\\s+",   c(0.9849634, 0.0068217, -2.19, 0.029, 0.9716834, 0.9984249), tol = 1e-5, label = "full lwt")
  expect_manual_row_approx(full_blk, "^\\s*Black\\s+", c(3.534767,  1.860737,   2.40, 0.016, 1.259736,  9.918406), tol = 1e-4, label = "full Black")
  expect_manual_row_approx(full_blk, "^\\s*Other\\s+", c(2.368079,  1.039949,   1.96, 0.050, 1.001356,  5.600207), tol = 1e-4, label = "full Other")
  expect_manual_row_approx(full_blk, "^\\s*smoke\\s+", c(2.517698,  1.00916,    2.30, 0.021, 1.147676,  5.523162), tol = 1e-4, label = "full smoke")
  expect_manual_row_approx(full_blk, "^\\s*ptl\\s+",   c(1.719161,  0.5952579,  1.56, 0.118, 0.8721455, 3.388787), tol = 1e-4, label = "full ptl")
  expect_manual_row_approx(full_blk, "^\\s*ht\\s+",    c(6.249602,  4.322408,   2.65, 0.008, 1.611152,  24.24199), tol = 1e-4, label = "full ht")
  expect_manual_row_approx(full_blk, "^\\s*ui\\s+",    c(2.1351,    0.9808153,  1.65, 0.099, 0.8677528, 5.2534),   tol = 1e-4, label = "full ui")
  expect_manual_row_approx(full_blk, "^\\s*_cons\\s+", c(1.586014,  1.910496,   0.38, 0.702, 0.1496092, 16.8134),  tol = 1e-4, label = "full _cons")
  expect_manual_output_match(full_blk, "Note: _cons estimates baseline odds\\.")

  test_blk <- rlrtest_slice(res, "=== TEST ===", "=== REDUCED ===")
  expect_manual_output_match(test_blk, "\\(\\s*1\\)\\s+\\[low\\]age\\s*=\\s*0")
  expect_manual_output_match(test_blk, "\\(\\s*2\\)\\s+\\[low\\]lwt\\s*=\\s*0")
  expect_manual_output_match(test_blk, "\\(\\s*3\\)\\s+\\[low\\]ptl\\s*=\\s*0")
  expect_manual_output_match(test_blk, "\\(\\s*4\\)\\s+\\[low\\]ht\\s*=\\s*0")
  expect_manual_output_match(test_blk, "chi2\\(\\s*4\\)\\s*=\\s+12\\.38")
  expect_manual_output_match(test_blk, "Prob > chi2\\s*=\\s+0\\.0147")
  expect_equal(manual_num(res, "T_CHI2"), 12.38, tolerance = 0.01)
  expect_identical(manual_num(res, "T_DF"), 4)
  expect_equal(manual_num(res, "T_P"), 0.0147, tolerance = 0.0001)

  red_blk <- rlrtest_slice(res, "=== REDUCED ===", "=== LRTEST ===")
  expect_manual_output_match(red_blk, "Logistic regression\\s+Number of obs\\s*=\\s+189")
  expect_manual_output_match(red_blk, "LR chi2\\(4\\)\\s*=\\s+18\\.80")
  expect_manual_output_match(red_blk, "Prob > chi2\\s*=\\s+0\\.0009")
  expect_manual_output_match(red_blk, "Log likelihood\\s*=\\s+-107\\.93404\\s+Pseudo R2\\s*=\\s+0\\.0801")
  expect_manual_row_approx(red_blk, "^\\s*Black\\s+", c(3.052746, 1.498087,   2.27, 0.023, 1.166747,  7.987382),  tol = 1e-4, label = "red Black")
  expect_manual_row_approx(red_blk, "^\\s*Other\\s+", c(2.922593, 1.189229,   2.64, 0.008, 1.316457,  6.488285),  tol = 1e-4, label = "red Other")
  expect_manual_row_approx(red_blk, "^\\s*smoke\\s+", c(2.945742, 1.101838,   2.89, 0.004, 1.415167,  6.131715),  tol = 1e-4, label = "red smoke")
  expect_manual_row_approx(red_blk, "^\\s*ui\\s+",    c(2.419131, 1.047359,   2.04, 0.041, 1.035459,  5.651788),  tol = 1e-4, label = "red ui")
  expect_manual_row_approx(red_blk, "^\\s*_cons\\s+", c(0.1402209, 0.0512295, -5.38, 0.000, 0.0685216, 0.2869447), tol = 1e-5, label = "red _cons")
  expect_manual_output_match(red_blk, "Note: _cons estimates baseline odds\\.")

  lr_blk <- rlrtest_slice(res, "=== LRTEST ===", "=== END ===")
  expect_manual_output_match(lr_blk, "Likelihood-ratio test")
  expect_manual_output_match(lr_blk, "Assumption:\\s+\\.\\s+nested within\\s+full")
  expect_manual_output_match(lr_blk, "LR chi2\\(4\\)\\s*=\\s+14\\.42")
  expect_manual_output_match(lr_blk, "Prob > chi2\\s*=\\s+0\\.0061")
  expect_equal(manual_num(res, "LR_CHI2"), 14.42, tolerance = 0.005)
  expect_identical(manual_num(res, "LR_DF"), 4)
  expect_equal(manual_num(res, "LR_P"), 0.0061, tolerance = 0.0001)
})

test_that("lrtest: Example 2 constrained model and lrtest ..., stats", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "logistic low age lwt i.race smoke ptl ht ui",
      'display "=== WALD_EQ ==="',
      "test 2.race=3.race",
      'display "WEQ_P=" %10.4f r(p)',
      "estimates store full",
      "constraint 1 2.race = 3.race",
      'display "=== CONSTRAINED ==="',
      "logistic low age lwt i.race smoke ptl ht ui, constraints(1)",
      'display "=== LR1 ==="',
      "lrtest full .",
      'display "LR1_CHI2=" %10.2f r(chi2)',
      'display "LR1_DF=" r(df)',
      'display "LR1_P=" %10.4f r(p)',
      "estimates store equal",
      'display "=== LR_STATS ==="',
      "lrtest equal full, stats",
      'display "LR2_CHI2=" %10.2f r(chi2)',
      'display "LR2_DF=" r(df)',
      'display "LR2_P=" %10.4f r(p)',
      'display "=== END ==="'
    ),
    data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Prose comparison on p.6: test 2.race=3.race gives p = 0.4572
  expect_equal(manual_num(res, "WEQ_P"), 0.4572, tolerance = 0.0002)

  con_blk <- rlrtest_slice(res, "=== CONSTRAINED ===", "=== LR1 ===")
  expect_manual_output_match(con_blk, "Logistic regression\\s+Number of obs\\s*=\\s+189")
  expect_manual_output_match(con_blk, "Wald chi2\\(7\\)\\s*=\\s+25\\.17")
  expect_manual_output_match(con_blk, "Log likelihood\\s*=\\s+-100\\.9997\\s+Prob > chi2\\s*=\\s+0\\.0007")
  expect_manual_output_match(con_blk, "\\(\\s*1\\)\\s+\\[low\\]2\\.race - \\[low\\]3\\.race = 0")
  expect_manual_row_approx(con_blk, "^\\s*age\\s+",   c(0.9716799, 0.0352638, -0.79, 0.429, 0.9049649, 1.043313), tol = 1e-5, label = "con age")
  expect_manual_row_approx(con_blk, "^\\s*lwt\\s+",   c(0.9864971, 0.0064627, -2.08, 0.038, 0.9739114, 0.9992453), tol = 1e-5, label = "con lwt")
  expect_manual_row_approx(con_blk, "^\\s*Black\\s+", c(2.728186,  1.080207,   2.53, 0.011, 1.255586,  5.927907), tol = 1e-4, label = "con Black")
  expect_manual_row_approx(con_blk, "^\\s*Other\\s+", c(2.728186,  1.080207,   2.53, 0.011, 1.255586,  5.927907), tol = 1e-4, label = "con Other")
  expect_manual_row_approx(con_blk, "^\\s*smoke\\s+", c(2.664498,  1.052379,   2.48, 0.013, 1.228633,  5.778414), tol = 1e-4, label = "con smoke")
  expect_manual_row_approx(con_blk, "^\\s*ptl\\s+",   c(1.709129,  0.5924776,  1.55, 0.122, 0.8663666, 3.371691), tol = 1e-4, label = "con ptl")
  expect_manual_row_approx(con_blk, "^\\s*ht\\s+",    c(6.116391,  4.215585,   2.63, 0.009, 1.58425,   23.61385), tol = 1e-4, label = "con ht")
  expect_manual_row_approx(con_blk, "^\\s*ui\\s+",    c(2.09936,   0.9699702,  1.61, 0.108, 0.8487997, 5.192407), tol = 1e-4, label = "con ui")
  expect_manual_row_approx(con_blk, "^\\s*_cons\\s+", c(1.309371,  1.527398,   0.23, 0.817, 0.1330839, 12.8825),  tol = 1e-4, label = "con _cons")
  expect_manual_output_match(con_blk, "Note: _cons estimates baseline odds\\.")

  lr1_blk <- rlrtest_slice(res, "=== LR1 ===", "=== LR_STATS ===")
  expect_manual_output_match(lr1_blk, "Likelihood-ratio test")
  expect_manual_output_match(lr1_blk, "Assumption:\\s+\\.\\s+nested within\\s+full")
  expect_manual_output_match(lr1_blk, "LR chi2\\(1\\)\\s*=\\s+0\\.55")
  expect_manual_output_match(lr1_blk, "Prob > chi2\\s*=\\s+0\\.4577")
  expect_equal(manual_num(res, "LR1_CHI2"), 0.55, tolerance = 0.005)
  expect_identical(manual_num(res, "LR1_DF"), 1)
  expect_equal(manual_num(res, "LR1_P"), 0.4577, tolerance = 0.0001)

  lr2_blk <- rlrtest_slice(res, "=== LR_STATS ===", "=== END ===")
  expect_manual_output_match(lr2_blk, "Likelihood-ratio test")
  expect_manual_output_match(lr2_blk, "Assumption:\\s+equal\\s+nested within\\s+full")
  expect_manual_output_match(lr2_blk, "LR chi2\\(1\\)\\s*=\\s+0\\.55")
  expect_manual_output_match(lr2_blk, "Prob > chi2\\s*=\\s+0\\.4577")
  expect_manual_output_match(lr2_blk, "Akaike.s information criterion and Bayesian information criterion")
  expect_manual_output_match(lr2_blk, "Model\\s+N\\s+ll\\(null\\)\\s+ll\\(model\\)\\s+df\\s+AIC\\s+BIC")
  expect_manual_output_match(lr2_blk, "^\\s*equal\\s+189\\s+\\.\\s+-100\\.9997\\s+8\\s+217\\.9994\\s+243\\.9334")
  expect_manual_row_approx(lr2_blk, "^\\s*full\\s+", c(189, -117.336, -100.724, 9, 219.448, 248.6237), tol = 1e-3, label = "stats full")
  expect_manual_output_match(lr2_blk, "Note: BIC uses N = number of observations")
  expect_equal(manual_num(res, "LR2_CHI2"), 0.55, tolerance = 0.005)
  expect_identical(manual_num(res, "LR2_DF"), 1)
  expect_equal(manual_num(res, "LR2_P"), 0.4577, tolerance = 0.0001)
})

test_that("lrtest: Example 3 composite-model Chow test (white, black, other)", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "quietly logistic low age lwt i.race smoke ptl ht ui",
      "estimates store full",
      'display "=== WHITE ==="',
      "logistic low age lwt smoke ptl ht ui if 1.race, nolog",
      "estimates store white",
      'display "=== BLACK ==="',
      "logistic low age lwt smoke ptl ht ui if 2.race, nolog",
      "estimates store black",
      'display "=== OTHER ==="',
      "logistic low age lwt smoke ptl ht ui if 3.race, nolog",
      "estimates store other",
      'display "=== CHOW_LR ==="',
      "lrtest (full) (white black other), stats",
      'display "CHOW_CHI2=" %10.2f r(chi2)',
      'display "CHOW_DF=" r(df)',
      'display "CHOW_P=" %10.4f r(p)',
      'display "=== END ==="'
    ),
    data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  w_blk <- rlrtest_slice(res, "=== WHITE ===", "=== BLACK ===")
  expect_manual_output_match(w_blk, "Logistic regression\\s+Number of obs\\s*=\\s+96")
  expect_manual_output_match(w_blk, "LR chi2\\(6\\)\\s*=\\s+13\\.86")
  expect_manual_output_match(w_blk, "Prob > chi2\\s*=\\s+0\\.0312")
  expect_manual_output_match(w_blk, "Log likelihood\\s*=\\s+-45\\.927061\\s+Pseudo R2\\s*=\\s+0\\.1311")
  expect_manual_row_approx(w_blk, "^\\s*age\\s+",   c(0.9869674, 0.0527757, -0.25, 0.806, 0.8887649, 1.096021), tol = 1e-5, label = "white age")
  expect_manual_row_approx(w_blk, "^\\s*lwt\\s+",   c(0.9900874, 0.0106101, -0.93, 0.353, 0.9695089, 1.011103), tol = 1e-5, label = "white lwt")
  expect_manual_row_approx(w_blk, "^\\s*smoke\\s+", c(4.208697,  2.680133,   2.26, 0.024, 1.20808,   14.66222), tol = 1e-4, label = "white smoke")
  expect_manual_row_approx(w_blk, "^\\s*ptl\\s+",   c(1.592145,  0.7474264,  0.99, 0.322, 0.6344379, 3.995544), tol = 1e-4, label = "white ptl")
  expect_manual_row_approx(w_blk, "^\\s*ht\\s+",    c(2.900166,  3.193537,   0.97, 0.334, 0.3350554, 25.1032),  tol = 1e-4, label = "white ht")
  expect_manual_row_approx(w_blk, "^\\s*ui\\s+",    c(1.229523,  0.9474768,  0.27, 0.789, 0.2715165, 5.567715), tol = 1e-4, label = "white ui")
  expect_manual_row_approx(w_blk, "^\\s*_cons\\s+", c(0.4891008, 0.993785,  -0.35, 0.725, 0.0091175, 26.23746), tol = 1e-4, label = "white _cons")

  b_blk <- rlrtest_slice(res, "=== BLACK ===", "=== OTHER ===")
  expect_manual_output_match(b_blk, "Logistic regression\\s+Number of obs\\s*=\\s+26")
  expect_manual_output_match(b_blk, "LR chi2\\(6\\)\\s*=\\s+10\\.12")
  expect_manual_output_match(b_blk, "Prob > chi2\\s*=\\s+0\\.1198")
  expect_manual_output_match(b_blk, "Log likelihood\\s*=\\s+-12\\.654157\\s+Pseudo R2\\s*=\\s+0\\.2856")
  expect_manual_row_approx(b_blk, "^\\s*age\\s+",   c(0.8735313, 0.1377846, -0.86, 0.391, 0.6412332, 1.189983),  tol = 1e-4, label = "black age")
  expect_manual_row_approx(b_blk, "^\\s*lwt\\s+",   c(0.9747736, 0.016689,  -1.49, 0.136, 0.9426065, 1.008038),  tol = 1e-4, label = "black lwt")
  expect_manual_row_approx(b_blk, "^\\s*smoke\\s+", c(16.50373,  24.37044,   1.90, 0.058, 0.9133647, 298.2083),  tol = 1e-3, label = "black smoke")
  expect_manual_row_approx(b_blk, "^\\s*ptl\\s+",   c(4.866916,  9.33151,    0.83, 0.409, 0.1135573, 208.5895),  tol = 1e-3, label = "black ptl")
  expect_manual_row_approx(b_blk, "^\\s*ht\\s+",    c(85.05605,  214.6382,   1.76, 0.078, 0.6049308, 11959.27),  tol = 1e-2, label = "black ht")
  expect_manual_row_approx(b_blk, "^\\s*ui\\s+",    c(67.61338,  133.3313,   2.14, 0.033, 1.417399,  3225.322),  tol = 1e-2, label = "black ui")
  expect_manual_row_approx(b_blk, "^\\s*_cons\\s+", c(48.7249,   169.9216,   1.11, 0.265, 0.0523961, 45310.94),  tol = 1e-2, label = "black _cons")

  o_blk <- rlrtest_slice(res, "=== OTHER ===", "=== CHOW_LR ===")
  expect_manual_output_match(o_blk, "Logistic regression\\s+Number of obs\\s*=\\s+67")
  expect_manual_output_match(o_blk, "LR chi2\\(6\\)\\s*=\\s+14\\.06")
  expect_manual_output_match(o_blk, "Prob > chi2\\s*=\\s+0\\.0289")
  expect_manual_output_match(o_blk, "Log likelihood\\s*=\\s+-37\\.228444\\s+Pseudo R2\\s*=\\s+0\\.1589")
  expect_manual_row_approx(o_blk, "^\\s*age\\s+",   c(0.9263905, 0.0665386, -1.06, 0.287, 0.8047407, 1.06643),  tol = 1e-5, label = "other age")
  expect_manual_row_approx(o_blk, "^\\s*lwt\\s+",   c(0.9724499, 0.015762,  -1.72, 0.085, 0.9420424, 1.003839), tol = 1e-5, label = "other lwt")
  expect_manual_row_approx(o_blk, "^\\s*smoke\\s+", c(0.7979034, 0.6340585, -0.28, 0.776, 0.1680885, 3.787586), tol = 1e-4, label = "other smoke")
  expect_manual_row_approx(o_blk, "^\\s*ptl\\s+",   c(2.845675,  1.777944,   1.67, 0.094, 0.8363053, 9.682908), tol = 1e-4, label = "other ptl")
  expect_manual_row_approx(o_blk, "^\\s*ht\\s+",    c(7.767503,  10.00537,   1.59, 0.112, 0.6220764, 96.98826), tol = 1e-4, label = "other ht")
  expect_manual_row_approx(o_blk, "^\\s*ui\\s+",    c(2.925006,  2.046473,   1.53, 0.125, 0.7423107, 11.52571), tol = 1e-4, label = "other ui")
  expect_manual_row_approx(o_blk, "^\\s*_cons\\s+", c(49.09444,  113.9165,   1.68, 0.093, 0.5199275, 4635.769), tol = 1e-2, label = "other _cons")

  chow_blk <- rlrtest_slice(res, "=== CHOW_LR ===", "=== END ===")
  expect_manual_output_match(chow_blk, "Likelihood-ratio test")
  expect_manual_output_match(chow_blk, "Assumption:\\s+full\\s+nested within\\s+\\(white, black, other\\)")
  expect_manual_output_match(chow_blk, "LR chi2\\(12\\)\\s*=\\s+9\\.83")
  expect_manual_output_match(chow_blk, "Prob > chi2\\s*=\\s+0\\.6310")
  expect_manual_output_match(chow_blk, "Model\\s+N\\s+ll\\(null\\)\\s+ll\\(model\\)\\s+df\\s+AIC\\s+BIC")
  expect_manual_row_approx(chow_blk, "^\\s*full\\s+",  c(189, -117.336,  -100.724,  9, 219.448,  248.6237), tol = 1e-3, label = "chow full")
  expect_manual_row_approx(chow_blk, "^\\s*white\\s+", c(96,  -52.85752, -45.92706, 7, 105.8541, 123.8046), tol = 1e-3, label = "chow white")
  expect_manual_row_approx(chow_blk, "^\\s*black\\s+", c(26,  -17.71291, -12.65416, 7, 39.30831, 48.11499), tol = 1e-3, label = "chow black")
  expect_manual_row_approx(chow_blk, "^\\s*other\\s+", c(67,  -44.26039, -37.22844, 7, 88.45689, 103.8897), tol = 1e-3, label = "chow other")
  expect_manual_output_match(chow_blk, "Note: BIC uses N = number of observations")
  expect_equal(manual_num(res, "CHOW_CHI2"), 9.83, tolerance = 0.005)
  expect_identical(manual_num(res, "CHOW_DF"), 12)
  expect_equal(manual_num(res, "CHOW_P"), 0.6310, tolerance = 0.0001)
})

test_that("lrtest: Example 3 composite-model Chow test with numeric if (isolates lrtest gap)", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "quietly logistic low age lwt i.race smoke ptl ht ui",
      "estimates store full",
      'display "=== WHITE ==="',
      "logistic low age lwt smoke ptl ht ui if race == 1, nolog",
      "estimates store white",
      'display "=== BLACK ==="',
      "logistic low age lwt smoke ptl ht ui if race == 2, nolog",
      "estimates store black",
      'display "=== OTHER ==="',
      "logistic low age lwt smoke ptl ht ui if race == 3, nolog",
      "estimates store other",
      'display "=== CHOW_LR ==="',
      "lrtest (full) (white black other), stats",
      'display "CHOW_CHI2=" %10.2f r(chi2)',
      'display "CHOW_DF=" r(df)',
      'display "CHOW_P=" %10.4f r(p)',
      'display "=== END ==="'
    ),
    data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  w_blk <- rlrtest_slice(res, "=== WHITE ===", "=== BLACK ===")
  expect_manual_output_match(w_blk, "Logistic regression\\s+Number of obs\\s*=\\s+96")
  expect_manual_output_match(w_blk, "LR chi2\\(6\\)\\s*=\\s+13\\.86")
  expect_manual_output_match(w_blk, "Prob > chi2\\s*=\\s+0\\.0312")
  expect_manual_output_match(w_blk, "Log likelihood\\s*=\\s+-45\\.927061\\s+Pseudo R2\\s*=\\s+0\\.1311")

  b_blk <- rlrtest_slice(res, "=== BLACK ===", "=== OTHER ===")
  expect_manual_output_match(b_blk, "Logistic regression\\s+Number of obs\\s*=\\s+26")
  expect_manual_output_match(b_blk, "LR chi2\\(6\\)\\s*=\\s+10\\.12")
  expect_manual_output_match(b_blk, "Prob > chi2\\s*=\\s+0\\.1198")
  expect_manual_output_match(b_blk, "Log likelihood\\s*=\\s+-12\\.654157\\s+Pseudo R2\\s*=\\s+0\\.2856")

  o_blk <- rlrtest_slice(res, "=== OTHER ===", "=== CHOW_LR ===")
  expect_manual_output_match(o_blk, "Logistic regression\\s+Number of obs\\s*=\\s+67")
  expect_manual_output_match(o_blk, "LR chi2\\(6\\)\\s*=\\s+14\\.06")
  expect_manual_output_match(o_blk, "Prob > chi2\\s*=\\s+0\\.0289")
  expect_manual_output_match(o_blk, "Log likelihood\\s*=\\s+-37\\.228444\\s+Pseudo R2\\s*=\\s+0\\.1589")

  chow_blk <- rlrtest_slice(res, "=== CHOW_LR ===", "=== END ===")
  expect_manual_output_match(chow_blk, "Assumption:\\s+full\\s+nested within\\s+\\(white, black, other\\)")
  expect_manual_output_match(chow_blk, "LR chi2\\(12\\)\\s*=\\s+9\\.83")
  expect_manual_output_match(chow_blk, "Prob > chi2\\s*=\\s+0\\.6310")
  expect_equal(manual_num(res, "CHOW_CHI2"), 9.83, tolerance = 0.005)
  expect_identical(manual_num(res, "CHOW_DF"), 12)
  expect_equal(manual_num(res, "CHOW_P"), 0.6310, tolerance = 0.0001)
})

test_that("lrtest: Example 3 interaction model, lrtest full ., and testparm", {
  res <- run_manual_example(
    c(
      'use "lbw.dta", clear',
      "quietly logistic low age lwt i.race smoke ptl ht ui",
      "estimates store full",
      'display "=== INTERACT ==="',
      "logistic low race##c.(age lwt smoke ptl ht ui)",
      'display "=== LR_INT ==="',
      "lrtest full .",
      'display "LRI_CHI2=" %10.2f r(chi2)',
      'display "LRI_DF=" r(df)',
      'display "LRI_P=" %10.4f r(p)',
      'display "=== TESTPARM ==="',
      "testparm race#c.(age lwt smoke ptl ht ui)",
      'display "TP_CHI2=" %10.2f r(chi2)',
      'display "TP_DF=" r(df)',
      'display "TP_P=" %10.4f r(p)',
      'display "=== END ==="'
    ),
    data = c("lbw")
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  int_blk <- rlrtest_slice(res, "=== INTERACT ===", "=== LR_INT ===")
  expect_manual_output_match(int_blk, "Logistic regression\\s+Number of obs\\s*=\\s+189")
  expect_manual_output_match(int_blk, "LR chi2\\(20\\)\\s*=\\s+43\\.05")
  expect_manual_output_match(int_blk, "Prob > chi2\\s*=\\s+0\\.0020")
  expect_manual_output_match(int_blk, "Log likelihood\\s*=\\s+-95\\.809661\\s+Pseudo R2\\s*=\\s+0\\.1835")
  expect_manual_row_approx(int_blk, "^\\s*age\\s+",   c(0.9869674, 0.0527757, -0.25, 0.806, 0.8887649, 1.096021), tol = 1e-5, label = "int age")
  expect_manual_row_approx(int_blk, "^\\s*lwt\\s+",   c(0.9900874, 0.0106101, -0.93, 0.353, 0.9695089, 1.011103), tol = 1e-5, label = "int lwt")
  expect_manual_row_approx(int_blk, "^\\s*smoke\\s+", c(4.208697,  2.680133,   2.26, 0.024, 1.20808,   14.66222), tol = 1e-4, label = "int smoke")
  expect_manual_row_approx(int_blk, "^\\s*ptl\\s+",   c(1.592145,  0.7474264,  0.99, 0.322, 0.6344379, 3.995544), tol = 1e-4, label = "int ptl")
  expect_manual_row_approx(int_blk, "^\\s*ht\\s+",    c(2.900166,  3.193537,   0.97, 0.334, 0.3350554, 25.1032),  tol = 1e-4, label = "int ht")
  expect_manual_row_approx(int_blk, "^\\s*ui\\s+",    c(1.229523,  0.9474768,  0.27, 0.789, 0.2715165, 5.567715), tol = 1e-4, label = "int ui")
  expect_manual_row_approx(int_blk, "^\\s*_cons\\s+", c(0.4891008, 0.993785,  -0.35, 0.725, 0.0091175, 26.23746), tol = 1e-4, label = "int _cons")
  # Verify interaction section headers and values
  expect_manual_output_match(int_blk, "race#c\\.age")
  expect_manual_output_match(int_blk, "race#c\\.lwt")
  expect_manual_output_match(int_blk, "race#c\\.smoke")
  expect_manual_output_match(int_blk, "race#c\\.ptl")
  expect_manual_output_match(int_blk, "race#c\\.ht")
  expect_manual_output_match(int_blk, "race#c\\.ui")
  expect_manual_output_match(int_blk, "Black\\s+99\\.62137\\s+402\\.0829\\s+1\\.14\\s+0\\.254")
  expect_manual_output_match(int_blk, "Other\\s+100\\.3769\\s+309\\.586\\s+1\\.49\\s+0\\.135")
  expect_manual_output_match(int_blk, "Black\\s+\\.885066\\s+\\.1474079\\s+-0\\.73\\s+0\\.464")
  expect_manual_output_match(int_blk, "Other\\s+\\.9386232\\s+\\.0840486\\s+-0\\.71\\s+0\\.479")
  expect_manual_output_match(int_blk, "Black\\s+54\\.99155\\s+116\\.4274\\s+1\\.89\\s+0\\.058")
  expect_manual_output_match(int_blk, "Other\\s+2\\.378976\\s+2\\.476124\\s+0\\.83\\s+0\\.405")

  lri_blk <- rlrtest_slice(res, "=== LR_INT ===", "=== TESTPARM ===")
  expect_manual_output_match(lri_blk, "Likelihood-ratio test")
  expect_manual_output_match(lri_blk, "Assumption:\\s+full\\s+nested within\\s+\\.")
  expect_manual_output_match(lri_blk, "LR chi2\\(12\\)\\s*=\\s+9\\.83")
  expect_manual_output_match(lri_blk, "Prob > chi2\\s*=\\s+0\\.6310")
  expect_equal(manual_num(res, "LRI_CHI2"), 9.83, tolerance = 0.005)
  expect_identical(manual_num(res, "LRI_DF"), 12)
  expect_equal(manual_num(res, "LRI_P"), 0.6310, tolerance = 0.0001)

  tp_blk <- rlrtest_slice(res, "=== TESTPARM ===", "=== END ===")
  expect_manual_output_match(tp_blk, "\\(\\s*1\\)\\s+\\[low\\]2\\.race#c\\.age\\s*=\\s*0")
  expect_manual_output_match(tp_blk, "\\(\\s*2\\)\\s+\\[low\\]3\\.race#c\\.age\\s*=\\s*0")
  expect_manual_output_match(tp_blk, "\\(\\s*3\\)\\s+\\[low\\]2\\.race#c\\.lwt\\s*=\\s*0")
  expect_manual_output_match(tp_blk, "\\(\\s*4\\)\\s+\\[low\\]3\\.race#c\\.lwt\\s*=\\s*0")
  expect_manual_output_match(tp_blk, "\\(\\s*5\\)\\s+\\[low\\]2\\.race#c\\.smoke\\s*=\\s*0")
  expect_manual_output_match(tp_blk, "\\(\\s*6\\)\\s+\\[low\\]3\\.race#c\\.smoke\\s*=\\s*0")
  expect_manual_output_match(tp_blk, "\\(\\s*7\\)\\s+\\[low\\]2\\.race#c\\.ptl\\s*=\\s*0")
  expect_manual_output_match(tp_blk, "\\(\\s*8\\)\\s+\\[low\\]3\\.race#c\\.ptl\\s*=\\s*0")
  expect_manual_output_match(tp_blk, "\\(\\s*9\\)\\s+\\[low\\]2\\.race#c\\.ht\\s*=\\s*0")
  expect_manual_output_match(tp_blk, "\\(10\\)\\s+\\[low\\]3\\.race#c\\.ht\\s*=\\s*0")
  expect_manual_output_match(tp_blk, "\\(11\\)\\s+\\[low\\]2\\.race#c\\.ui\\s*=\\s*0")
  expect_manual_output_match(tp_blk, "\\(12\\)\\s+\\[low\\]3\\.race#c\\.ui\\s*=\\s*0")
  expect_manual_output_match(tp_blk, "chi2\\(\\s*12\\)\\s*=\\s+8\\.24")
  expect_manual_output_match(tp_blk, "Prob > chi2\\s*=\\s+0\\.7663")
  expect_equal(manual_num(res, "TP_CHI2"), 8.24, tolerance = 0.01)
  expect_identical(manual_num(res, "TP_DF"), 12)
  expect_equal(manual_num(res, "TP_P"), 0.7663, tolerance = 0.0002)
})
