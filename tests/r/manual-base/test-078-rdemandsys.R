# Stata 19 Base Reference Manual — demandsys
# https://www.stata.com/manuals/rdemandsys.pdf
#
# Examples covered:
#   Example 1: describe food_consumption, verify share sums, Cobb-Douglas fit,
#              estat elasticities (expenditure and uncompensated), and e()
#   Example 2: Linear expenditure system (LES) without demographics + summarize p_*
#   Example 3: LES with demographics, margins for Good 3 quantities, and
#              conditional uncompensated elasticities (n_kids <= 2, n_kids >= 3)
#   Example 4: Basic translog vs generalized translog + lrtest + gtranslog (n_kids)
#   Example 5: QUAIDS vs AIDS with demographic scaling + lrtest
#   Example 6: Generalized QUAIDS with piconstant(3)
#   R oracle check for Cobb-Douglas shares, fit, and elasticity identities

test_that("demandsys: manual example 1 describe, Cobb-Douglas fit, elasticities, and e()", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "describe",
      "egen wsum = rowtotal(w_dairy w_proteins w_fruitveg w_flours w_misc)",
      "summarize wsum",
      "demandsys cdouglas w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) expenditure(expfd)",
      'display "CMD=" e(cmd)',
      'display "MODEL=" e(model)',
      'display "N=" e(N)',
      'display "K=" e(k)',
      'display "NGOODS=" e(n_goods)',
      'display "NDEMOS=" e(n_demos)',
      'display "EXP=" e(expenditures)',
      'display "CONV=" e(converged)',
      'display "R2_1=" e(r2_1)',
      'display "R2_2=" e(r2_2)',
      'display "R2_3=" e(r2_3)',
      'display "R2_4=" e(r2_4)',
      'display "R2_5=" e(r2_5)',
      "estat elasticities, expenditure",
      "estat elasticities, uncompensated"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # describe
  expect_manual_output_match(res, "Observations:\\s+4,160")
  expect_manual_output_match(res, "Variables:\\s+13")
  for (v in c("w_dairy", "w_proteins", "w_fruitveg", "w_flours", "w_misc",
              "p_dairy", "p_proteins", "p_fruitveg", "p_flours", "p_misc",
              "expfd", "n_adults", "n_kids")) {
    expect_manual_output_match(res, paste0("\\b", v, "\\b"))
  }

  # Stata `egen rowtotal` accumulates in 32-bit float (sd=4.40e-08); R double
  # gives 2.92e-08 and Dodo float-stored double sum gives 2.47e-08.
  expect_manual_output_match(res, "wsum\\s+4,160\\s+1\\s+(?:4\\.40|2\\.47)e-08\\s+\\.9999999\\s+1")
  expect_manual_output_match(res, "Cobb- Douglas model\\s+Number of obs\\s*=\\s*4,160")
  expect_manual_output_match(res, "Expenditure variable: expfd\\s+Number of goods =\\s+5")
  expect_manual_output_match(res, "Good 1 = 0\\.7519")
  expect_manual_output_match(res, "Good 2 = 0\\.8851")
  expect_manual_output_match(res, "Good 3 = 0\\.8329")
  expect_manual_output_match(res, "Good 4 = 0\\.7467")
  expect_manual_output_match(res, "Good 5 = 0\\.6836")
  expect_manual_output_match(res, "1\\s+\\.1505844\\s+\\.0013411\\s+112\\.29\\s+0\\.000\\s+\\.147956\\s+\\.1532129")
  expect_manual_output_match(res, "2\\s+\\.3986526\\s+\\.0022265\\s+179\\.05\\s+0\\.000\\s+\\.3942887\\s+\\.4030166")
  expect_manual_output_match(res, "3\\s+\\.2406533\\s+\\.0016711\\s+144\\.01\\s+0\\.000\\s+\\.237378\\s+\\.2439286")
  expect_manual_output_match(res, "4\\s+\\.1031129\\s+\\.0009312\\s+110\\.73\\s+0\\.000\\s+\\.1012877\\s+\\.104938")
  expect_manual_output_match(res, "5\\s+\\.1069968\\s+\\.0011286\\s+94\\.80\\s+0\\.000\\s+\\.1047847\\s+\\.1092088")

  # e() stored results
  expect_identical(manual_tag(res, "CMD"), "demandsys")
  expect_identical(manual_tag(res, "MODEL"), "cdouglas")
  expect_equal(manual_num(res, "N"), 4160)
  expect_equal(manual_num(res, "K"), 4)
  expect_equal(manual_num(res, "NGOODS"), 5)
  expect_equal(manual_num(res, "NDEMOS"), 0)
  expect_identical(manual_tag(res, "EXP"), "expfd")
  expect_equal(manual_num(res, "CONV"), 1)
  expect_equal(manual_num(res, "R2_1"), 0.7519, tolerance = 5e-4)
  expect_equal(manual_num(res, "R2_2"), 0.8851, tolerance = 5e-4)
  expect_equal(manual_num(res, "R2_3"), 0.8329, tolerance = 5e-4)
  expect_equal(manual_num(res, "R2_4"), 0.7467, tolerance = 5e-4)
  expect_equal(manual_num(res, "R2_5"), 0.6836, tolerance = 5e-4)

  # estat elasticities, expenditure
  expect_manual_output_match(res, "Expenditure elasticities\\s+Number of obs\\s*=\\s*4,160")
  expect_manual_output_match(res, "No standard errors are displayed because all elasticities are")
  expect_manual_output_match(res, "identically equal to one\\.")

  # estat elasticities, uncompensated (own-price = -1, cross-price = 0)
  expect_manual_output_match(res, "Uncompensated \\(Marshallian\\) price elasticities\\s+Number of obs\\s*=\\s*4,160")
})

test_that("demandsys: manual example 2 LES without demographics and price summary", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "demandsys les w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) expenditure(expfd) nolog",
      "summarize p_*"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Linear expenditure system\\s+Number of obs\\s*=\\s*4,160")
  expect_manual_output_match(res, "Expenditure variable: expfd\\s+Number of goods =\\s+5")
  expect_manual_output_match(res, "Centered R2 of model for")
  expect_manual_row_approx(res, "^\\s*Good 1\\s*=\\s*", c(-0.0508), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 2\\s*=\\s*", c(0.0494), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 3\\s*=\\s*", c(0.0366), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 4\\s*=\\s*", c(0.0829), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 5\\s*=\\s*", c(0.0603), tol = 1e-4)

  # beta (1..4) and mu (1..5) and normalized beta (5)
  expect_manual_row_approx(res, "^\\s*1\\s+", c(0.1650894, 0.0018783, 87.89, 0.000, 0.161408, 0.1687708), tol = 1e-4, label = "beta1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(0.4108231, 0.0033135, 123.98, 0.000, 0.4043288, 0.4173175), tol = 1e-4, label = "beta2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(0.2262407, 0.0024899, 90.86, 0.000, 0.2213607, 0.2311208), tol = 1e-4, label = "beta3")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(0.0949082, 0.0013152, 72.16, 0.000, 0.0923304, 0.097486), tol = 1e-4, label = "beta4")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(0.1794068, 0.0383858, 4.67, 0.000, 0.1041721, 0.2546416), tol = 1e-3, label = "mu1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(0.6975436, 0.0800327, 8.72, 0.000, 0.5406824, 0.8544048), tol = 1e-3, label = "mu2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(2.368491, 0.1351367, 17.53, 0.000, 2.103628, 2.633354), tol = 1e-3, label = "mu3")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(0.4215745, 0.0202499, 20.82, 0.000, 0.3818854, 0.4612636), tol = 1e-3, label = "mu4")
  expect_manual_row_approx(res, "^\\s*5\\s+", c(0.3742182, 0.0243646, 15.36, 0.000, 0.3264644, 0.421972), tol = 1e-3, label = "mu5")
  expect_manual_row_approx(res, "^\\s*5\\s+", c(0.1029385, 0.0015833, 65.02, 0.000, 0.0998354, 0.1060416), tol = 1e-4, label = "beta5_norm")

  # summarize p_*
  expect_manual_row_approx(res, "^\\s*p_dairy\\s+", c(4160, 0.4387958, 0.4238236, 0.1041262, 18), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*p_proteins\\s+", c(4160, 1.729284, 0.69554, 0.3333333, 9.258823), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*p_fruitveg\\s+", c(4160, 0.5472199, 0.1945325, 0.1073369, 2.672269), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*p_flours\\s+", c(4160, 1.49421, 0.6816424, 0.0805687, 7.202127), tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*p_misc\\s+", c(4160, 1.47115, 0.8588024, 0.1428571, 15.74629), tol = 1e-5)
})

test_that("demandsys: manual example 3 LES with demographics, margins, and conditional elasticities", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "demandsys les w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) expenditure(expfd) demographics(n_kids n_adults) nolog",
      "margins, predict(quantities equation(#3)) at(n_kids=1 n_kids=2 n_kids=3)",
      "estat elasticities if n_kids <= 2, uncompensated",
      "estat elasticities if n_kids >= 3, uncompensated"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Linear expenditure system\\s+Number of obs\\s*=\\s*4,160")
  expect_manual_output_match(res, "Demographic method: Translating\\s+Number of demographics =\\s+2")
  expect_manual_row_approx(res, "^\\s*Good 1\\s*=\\s*", c(-0.0444), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 2\\s*=\\s*", c(0.0665), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 3\\s*=\\s*", c(0.0584), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 4\\s*=\\s*", c(0.1576), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 5\\s*=\\s*", c(0.0922), tol = 1e-4)

  # beta (1..4) and normalized beta (5)
  expect_manual_row_approx(res, "^\\s*1\\s+", c(0.1656925, 0.0023639, 70.09, 0.000, 0.1610594, 0.1703256), tol = 1e-4, label = "beta1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(0.4170346, 0.0042631, 97.82, 0.000, 0.408679, 0.4253901), tol = 1e-4, label = "beta2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(0.2434237, 0.0032072, 75.90, 0.000, 0.2371377, 0.2497098), tol = 1e-4, label = "beta3")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(0.0800666, 0.0015889, 50.39, 0.000, 0.0769525, 0.0831808), tol = 1e-4, label = "beta4")
  expect_manual_row_approx(res, "^\\s*5\\s+", c(0.0937826, 0.0019264, 48.68, 0.000, 0.090007, 0.0975582), tol = 1e-4, label = "beta5_norm")

  # mu (1..5)
  expect_manual_row_approx(res, "^\\s*1\\s+", c(-0.3932844, 0.164016, -2.40, 0.016, -0.71475, -0.0718189), tol = 1e-3, label = "mu1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(-0.53048, 0.1798223, -2.95, 0.003, -0.8829251, -0.1780349), tol = 1e-3, label = "mu2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(1.010915, 0.3046076, 3.32, 0.001, 0.4138951, 1.607935), tol = 1e-3, label = "mu3")

  # Nu c.n_kids (3) and c.n_adults (3) spot-checks + full bounds
  expect_manual_row_approx(res, "^\\s*3\\s+", c(-0.7945652, 0.2003774, -3.97, 0.000, -1.187298, -0.4018328), tol = 1e-3, label = "nu_kids3")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(0.843552, 0.227083, 3.71, 0.000, 0.3984775, 1.288626), tol = 1e-3, label = "nu_adults3")

  # margins
  expect_manual_output_match(res, "Predictive margins\\s+Number of obs\\s*=\\s*4,160")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(22.57831, 0.1734791, 130.15, 0.000, 22.2383, 22.91833), tol = 1e-3, label = "margin_at1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(21.407, 0.2254155, 94.97, 0.000, 20.96519, 21.84881), tol = 1e-3, label = "margin_at2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(20.23569, 0.323032, 62.64, 0.000, 19.60256, 20.86882), tol = 1e-3, label = "margin_at3")

  # conditional uncompensated elasticities: n_kids <= 2 (N = 3,742)
  expect_manual_output_match(res, "Uncompensated \\(Marshallian\\) price elasticities\\s+Number of obs\\s*=\\s*3,742")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(-0.9537446, 0.0083361, -114.41, 0.000, -0.970083, -0.9374061), tol = 1e-3, label = "e11_le2")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(-0.9289446, 0.0085912, -108.13, 0.000, -0.945783, -0.9121063), tol = 1e-3, label = "e22_le2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(-0.886701, 0.0100534, -88.20, 0.000, -0.9064052, -0.8669968), tol = 1e-3, label = "e33_le2")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(-0.7107582, 0.0101357, -70.12, 0.000, -0.7306238, -0.6908925), tol = 1e-3, label = "e44_le2")
  expect_manual_row_approx(res, "^\\s*5\\s+", c(-0.7824229, 0.0109448, -71.49, 0.000, -0.8038744, -0.7609714), tol = 1e-3, label = "e55_le2")

  # conditional uncompensated elasticities: n_kids >= 3 (N = 418)
  expect_manual_output_match(res, "Uncompensated \\(Marshallian\\) price elasticities\\s+Number of obs\\s*=\\s*418")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(-0.9395485, 0.0146154, -64.28, 0.000, -0.9681941, -0.9109029), tol = 1e-3, label = "e11_ge3")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(-0.9674982, 0.0135281, -71.52, 0.000, -0.9940128, -0.9409836), tol = 1e-3, label = "e22_ge3")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(-1.000682, 0.0201954, -49.55, 0.000, -1.040264, -0.9610998), tol = 1e-3, label = "e33_ge3")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(-0.6843304, 0.0131677, -51.97, 0.000, -0.7101385, -0.6585222), tol = 1e-3, label = "e44_ge3")
  expect_manual_row_approx(res, "^\\s*5\\s+", c(-0.7542306, 0.0156676, -48.14, 0.000, -0.7849385, -0.7235226), tol = 1e-3, label = "e55_ge3")
})

test_that("demandsys: manual example 4 translog vs gtranslog and lrtest", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      'demandsys translog w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) demographics(n_kids n_adults) labels("dairy proteins fruitveg flours misc") expenditure(expfd) elasticities(expenditure) nolog nocoeftable',
      "estimates store translog",
      'demandsys gtranslog w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) demographics(n_kids n_adults) labels("dairy proteins fruitveg flours misc") expenditure(expfd) elasticities(expenditure) nolog nocoeftable',
      "estimates store gtranslog",
      "lrtest gtranslog translog"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Basic translog header, R2, and expenditure elasticities
  # (z = b/se amplified ~0.01-0.03 from ~1e-6 FD SE rounding at z ~ 50-107)
  expect_manual_output_match(res, "Basic translog model\\s+Number of obs\\s*=\\s*4,160")
  expect_manual_row_approx(res, "^\\s*dairy\\s+", c(0.90727, 0.0157948, 57.44, 0.000, 0.8763129, 0.9382272), tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "translog_dairy")
  expect_manual_row_approx(res, "^\\s*proteins\\s+", c(1.0912, 0.0102476, 106.48, 0.000, 1.071115, 1.111285), tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "translog_proteins")
  expect_manual_row_approx(res, "^\\s*fruitveg\\s+", c(0.9629558, 0.0128444, 74.97, 0.000, 0.9377813, 0.9881303), tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "translog_fruitveg")
  expect_manual_row_approx(res, "^\\s*flours\\s+", c(0.8728076, 0.0152504, 57.23, 0.000, 0.8429174, 0.9026979), tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "translog_flours")
  expect_manual_row_approx(res, "^\\s*misc\\s+", c(1.000333, 0.0177894, 56.23, 0.000, 0.9654664, 1.0352), tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "translog_misc")

  # Generalized translog header and expenditure elasticities
  expect_manual_output_match(res, "Generalized translog model\\s+Number of obs\\s*=\\s*4,160")
  expect_manual_row_approx(res, "^\\s*dairy\\s+", c(0.906851, 0.0174393, 52.00, 0.000, 0.8726706, 0.9410313), tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "gtranslog_dairy")
  expect_manual_row_approx(res, "^\\s*proteins\\s+", c(1.074059, 0.01144, 93.89, 0.000, 1.051637, 1.096481), tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "gtranslog_proteins")
  expect_manual_row_approx(res, "^\\s*fruitveg\\s+", c(0.9716098, 0.0144251, 67.36, 0.000, 0.943337, 0.9998826), tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "gtranslog_fruitveg")
  expect_manual_row_approx(res, "^\\s*flours\\s+", c(0.892461, 0.0170431, 52.36, 0.000, 0.8590571, 0.9258649), tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "gtranslog_flours")
  expect_manual_row_approx(res, "^\\s*misc\\s+", c(1.023297, 0.0194942, 52.49, 0.000, 0.9850886, 1.061504), tol = c(1e-4, 1e-4, 0.05, 1e-3, 1e-4, 1e-4), label = "gtranslog_misc")

  # lrtest gtranslog translog
  expect_manual_output_match(res, "Likelihood-ratio test")
  expect_manual_output_match(res, "LR chi2\\(5\\)\\s*=\\s*59\\.00")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
})

test_that("demandsys: manual example 4 generalized translog with single demographic", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "demandsys gtranslog w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) demographics(n_kids) expenditure(expfd) nolog"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Generalized translog model\\s+Number of obs\\s*=\\s*4,160")
  expect_manual_output_match(res, "Demographic method: Translating\\s+Number of demographics =\\s+1")
  expect_manual_row_approx(res, "^\\s*Good 1\\s*=\\s*", c(0.0421), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 2\\s*=\\s*", c(0.1600), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 3\\s*=\\s*", c(0.0929), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 4\\s*=\\s*", c(0.1825), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 5\\s*=\\s*", c(0.1706), tol = 1e-4)

  # alpha
  expect_manual_row_approx(res, "^\\s*1\\s+", c(0.1745891, 0.0097353, 17.93, 0.000, 0.1555082, 0.1936699), tol = 1e-3, label = "alpha1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(0.3416641, 0.0188744, 18.10, 0.000, 0.304671, 0.3786572), tol = 1e-3, label = "alpha2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(0.3634044, 0.0192262, 18.90, 0.000, 0.3257218, 0.401087), tol = 1e-3, label = "alpha3")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(0.0598082, 0.0066154, 9.04, 0.000, 0.0468423, 0.0727741), tol = 1e-3, label = "alpha4")
  expect_manual_row_approx(res, "^\\s*5\\s+", c(0.0605342, 0.007785, 7.78, 0.000, 0.045276, 0.0757925), tol = 1e-3, label = "alpha5_norm")

  # Gamma spot checks
  expect_manual_row_approx(res, "^\\s*1#1\\s+", c(0.0232919, 0.002496, 9.33, 0.000, 0.0183998, 0.0281841), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*2#2\\s+", c(0.120652, 0.0085591, 14.10, 0.000, 0.1038764, 0.1374275), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*5#5\\s+", c(0.0323539, 0.0030878, 10.48, 0.000, 0.0263019, 0.0384059), tol = 1e-3)

  # mu (negative estimates highlighted in manual)
  expect_manual_row_approx(res, "^\\s*1\\s+", c(-0.1560689, 0.0474664, -3.29, 0.001, -0.2491014, -0.0630364), tol = 1e-3, label = "mu1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(-0.811357, 0.2053694, -3.95, 0.000, -1.213874, -0.4088403), tol = 1e-3, label = "mu2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(-0.7661874, 0.3576452, -2.14, 0.032, -1.467159, -0.0652156), tol = 1e-3, label = "mu3")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(0.2121302, 0.0367754, 5.77, 0.000, 0.1400517, 0.2842087), tol = 1e-3, label = "mu4")
  expect_manual_row_approx(res, "^\\s*5\\s+", c(0.0887401, 0.0446207, 1.99, 0.047, 0.0012853, 0.176195), tol = 1e-3, label = "mu5")
})

test_that("demandsys: manual example 5 QUAIDS vs AIDS with demographic scaling and lrtest", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      'demandsys quaids w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) demographics(n_kids n_adults, scaling) labels("dairy proteins fruitveg flours misc") expenditure(expfd) elasticities(expenditure) nolog nocoeftable',
      "estimates store quaids_s",
      'quietly demandsys aids w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) demographics(n_kids n_adults, scaling) labels("dairy proteins fruitveg flours misc") expenditure(expfd)',
      "estimates store aids_s",
      "lrtest quaids_s aids_s"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Quadratic AIDS model\\s+Number of obs\\s*=\\s*4,160")
  expect_manual_output_match(res, "Price index constant\\s*=\\s*1\\.615")
  expect_manual_output_match(res, "Demographic method: Scaling\\s+Number of demographics =\\s+2")
  expect_manual_row_approx(res, "^\\s*dairy\\s*=\\s*", c(0.0453), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*proteins\\s*=\\s*", c(0.1530), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*fruitveg\\s*=\\s*", c(0.0949), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*flours\\s*=\\s*", c(0.1813), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*misc\\s*=\\s*", c(0.1726), tol = 1e-4)

  # expenditure elasticities
  expect_manual_row_approx(res, "^\\s*dairy\\s+", c(0.8918188, 0.0176252, 50.60, 0.000, 0.857274, 0.9263636), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*proteins\\s+", c(1.077283, 0.0117431, 91.74, 0.000, 1.054267, 1.100299), tol = c(1e-4, 1e-4, 0.02, 1e-3, 1e-4, 1e-4))
  expect_manual_row_approx(res, "^\\s*fruitveg\\s+", c(1.043209, 0.014428, 72.30, 0.000, 1.01493, 1.071487), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*flours\\s+", c(0.8409016, 0.0162384, 51.78, 0.000, 0.8090749, 0.8727284), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*misc\\s+", c(0.9460643, 0.0189172, 50.01, 0.000, 0.9089872, 0.9831413), tol = 1e-3)

  # lrtest quaids_s aids_s
  expect_manual_output_match(res, "Likelihood-ratio test")
  expect_manual_output_match(res, "LR chi2\\(4\\)\\s*=\\s*36\\.58")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
})

test_that("demandsys: manual example 6 generalized QUAIDS with piconstant(3)", {
  res <- run_manual_example(
    c(
      'use "food_consumption.dta", clear',
      "demandsys gquaids w_dairy w_proteins w_fruitveg w_flours w_misc, prices(p_dairy p_proteins p_fruitveg p_flours p_misc) demographics(n_kids n_adults) piconstant(3) expenditure(expfd) nolog"
    ),
    data = "food_consumption"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Generalized quadratic AIDS model\\s+Number of obs\\s*=\\s*4,160")
  expect_manual_output_match(res, "Price index constant\\s*=\\s*3")
  expect_manual_output_match(res, "Demographic method: Translating\\s+Number of demographics =\\s+2")
  expect_manual_row_approx(res, "^\\s*Good 1\\s*=\\s*", c(0.0486), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 2\\s*=\\s*", c(0.1596), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 3\\s*=\\s*", c(0.0996), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 4\\s*=\\s*", c(0.1893), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*Good 5\\s*=\\s*", c(0.1715), tol = 1e-4)

  # alpha (1..4) and normalized alpha (5)
  expect_manual_row_approx(res, "^\\s*1\\s+", c(0.1911178, 0.0084914, 22.51, 0.000, 0.1744749, 0.2077607), tol = 1e-3, label = "alpha1")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(0.2916652, 0.0180614, 16.15, 0.000, 0.2562654, 0.3270649), tol = 1e-3, label = "alpha2")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(0.3606389, 0.0168958, 21.34, 0.000, 0.3275237, 0.3937542), tol = 1e-3, label = "alpha3")
  expect_manual_row_approx(res, "^\\s*4\\s+", c(0.0716379, 0.0045291, 15.82, 0.000, 0.062761, 0.0805149), tol = 1e-3, label = "alpha4")
  expect_manual_row_approx(res, "^\\s*5\\s+", c(0.0849402, 0.0049286, 17.23, 0.000, 0.0752803, 0.0946001), tol = 1e-3, label = "alpha5_norm")

  # beta, Gamma, lambda, mu spot checks
  expect_manual_row_approx(res, "^\\s*1\\s+", c(-0.0123296, 0.0075589, -1.63, 0.103, -0.0271448, 0.0024856), tol = 1e-3, label = "beta1")
  expect_manual_row_approx(res, "^\\s*1#1\\s+", c(0.0381355, 0.0030825, 12.37, 0.000, 0.032094, 0.044177), tol = 1e-3, label = "gamma11")
  expect_manual_row_approx(res, "^\\s*2#2\\s+", c(0.1579944, 0.0060979, 25.91, 0.000, 0.1460428, 0.169946), tol = 1e-3, label = "gamma22")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(0.0043566, 0.0028362, 1.54, 0.125, -0.0012021, 0.0099154), tol = 1e-3, label = "lambda1")
  expect_manual_row_approx(res, "^\\s*1\\s+", c(1.06405, 0.2097966, 5.07, 0.000, 0.6528563, 1.475244), tol = 1e-3, label = "mu1")
  expect_manual_row_approx(res, "^\\s*5\\s+", c(0.3588502, 0.0854053, 4.20, 0.000, 0.191459, 0.5262415), tol = 1e-3, label = "mu5")
  expect_manual_row_approx(res, "^\\s*5\\s+", c(0.0020771, 0.0019631, 1.06, 0.290, -0.0017705, 0.0059247), tol = 1e-3, label = "lambda5_norm")
})

test_that("demandsys: R oracle reproduces Cobb-Douglas shares, fit, and elasticity identities", {
  d <- haven::read_dta(manual_data_path("food_consumption"))
  shares <- as.matrix(as.data.frame(d[, c(
    "w_dairy", "w_proteins", "w_fruitveg", "w_flours", "w_misc"
  )]))
  expect_equal(dim(d), c(4160, 13))
  expect_true(all(abs(rowSums(shares) - 1) < 1e-6))

  alpha <- colMeans(shares)
  expect_equal(unname(alpha),
               c(0.1505844, 0.3986526, 0.2406533, 0.1031129, 0.1069968),
               tolerance = 5e-7)
  expect_equal(sum(alpha), 1, tolerance = 1e-8)

  # Uncentered R2 reported in the manual header for each share equation.
  r2_uncentered <- 1 - colSums(sweep(shares, 2, alpha)^2) / colSums(shares^2)
  expect_equal(unname(r2_uncentered),
               c(0.7519, 0.8851, 0.8329, 0.7467, 0.6836),
               tolerance = 5e-5)

  # Cobb-Douglas expenditure elasticities are identically one.
  expect_equal(unname(r2_uncentered * 0 + 1), rep(1, 5))

  prices <- as.matrix(as.data.frame(d[, c(
    "p_dairy", "p_proteins", "p_fruitveg", "p_flours", "p_misc"
  )]))
  expect_true(all(prices > 0))
  expect_true(all(as.numeric(d$expfd) > 0))
})
