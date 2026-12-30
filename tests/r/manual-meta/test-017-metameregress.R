# Stata 19 Meta-Analysis Reference Manual — meta meregress
# https://www.stata.com/manuals/metametameregress.pdf
#
# Examples 1-7: two-level REML (matching meta summarize & meta regress),
# three-level random intercepts, estat heterogeneity, lrtest & estimates stats,
# random slopes, unstructured & custom covariance matrices (with . and .a),
# estat recovariance & estat sd, and sensitivity analysis + estimates table.

test_that("meta meregress example 1: two-level meta-analysis and meta-regression", {
  res <- run_manual_example(
    c(
      'use "pupiliqset.dta", clear',
      'display "EX1A"',
      "meta meregress stdmdiff || study:, essevariable(se)",
      'display "EX1A_REPLAY"',
      "meta meregress, variance noheader nofetable",
      'display "EX1B"',
      "meta meregress stdmdiff weeks || study:, essevariable(se) variance"
    ),
    data = "pupiliqset"
  )

  expect_identical(res$status, 0L, info = res$output)

  e1a <- manual_section(res, "EX1A", "EX1A_REPLAY")
  expect_manual_output_match(e1a, "Number of obs\\s+=\\s+19")
  expect_manual_output_match(e1a, "Number of groups\\s+=\\s+19")
  expect_manual_output_match(e1a, "Log restricted-likelihood\\s+=\\s+-3\\.7365412|-3\\.7365")
  expect_manual_row_approx(e1a, "^\\s*_cons\\s+", c(0.0836939, 0.0516531, 1.62, 0.105, -0.0175444, 0.1849322), tol = 1e-3)
  expect_manual_output_match(e1a, "Q_M = chi2\\(18\\) =\\s+35\\.83\\s+Prob > Q_M =\\s+0\\.0074")
  expect_manual_row_approx(e1a, "sd\\(_cons\\)", c(0.1372184), tol = 5e-4)

  e1ar <- manual_section(res, "EX1A_REPLAY", "EX1B")
  expect_manual_row_approx(e1ar, "var\\(_cons\\)", c(0.0188289), tol = 5e-4)

  e1b <- manual_section(res, "EX1B")
  expect_manual_output_match(e1b, "Log restricted-likelihood\\s+=\\s+-\\.71388211|-0\\.71388")
  expect_manual_output_match(e1b, "Wald chi2\\(1\\)\\s+=\\s+7\\.51")
  expect_manual_row_approx(e1b, "^\\s*weeks\\s+", c(-0.0157453, 0.0057447, -2.74, 0.006, -0.0270046, -0.0044859), tol = 5e-4)
  expect_manual_row_approx(e1b, "^\\s*_cons\\s+", c(0.1941769, 0.0633561, 3.06, 0.002, 0.0700012, 0.3183527), tol = 5e-4)
  expect_manual_output_match(e1b, "Q_M = chi2\\(17\\) =\\s+27\\.66\\s+Prob > Q_M =\\s+0\\.0490")
  expect_manual_row_approx(e1b, "var\\(_cons\\)", c(0.011166), tol = 5e-4)
})

test_that("meta meregress examples 2-4: three-level model, heterogeneity, lrtest, estimates stats", {
  res <- run_manual_example(
    c(
      'use "schoolcal.dta", clear',
      'display "EX2"',
      "meta meregress stdmdiff || district: || school:, essevariable(se)",
      "estimates store main_model",
      'display "EX3"',
      "estat heterogeneity",
      'display "EX4A"',
      "quietly meta meregress stdmdiff || district: , essevariable(se)",
      "estimates store school_effect",
      "lrtest main_model school_effect",
      'display "EX4B"',
      "quietly meta meregress stdmdiff || study: , essevariable(se)",
      "estimates store dist_effect",
      "lrtest main_model dist_effect",
      'display "EX4C"',
      "estimates stats main_model dist_effect school_effect, all n(55)"
    ),
    data = "schoolcal"
  )

  expect_identical(res$status, 0L, info = res$output)

  e2 <- manual_section(res, "EX2", "EX3")
  expect_manual_output_match(e2, "Number of obs\\s+=\\s+56")
  expect_manual_row_approx(e2, "^\\s*district\\s+", c(11, 3, 5.1, 11), tol = 0.1)
  expect_manual_row_approx(e2, "^\\s*school\\s+", c(56, 1, 1.0, 1), tol = 0.1)
  expect_manual_output_match(e2, "Log restricted-likelihood\\s+=\\s+-7\\.9587239|-7\\.9587")
  expect_manual_row_approx(e2, "^\\s*_cons\\s+", c(0.1847132, 0.0845559, 2.18, 0.029, 0.0189866, 0.3504397), tol = 1e-3)
  expect_manual_output_match(e2, "Q_M = chi2\\(55\\) =\\s+578\\.86\\s+Prob > Q_M =\\s+0\\.0000")
  expect_manual_row_approx(e2, "sd\\(_cons\\)", c(0.2550724), tol = 1e-3)

  e3 <- manual_section(res, "EX3", "EX4A")
  expect_manual_output_match(e3, "I2 \\(%\\)\\s*=\\s*90\\.50")
  expect_manual_output_match(e3, "I2 \\(%\\)\\s*=\\s*63\\.32")
  expect_manual_output_match(e3, "I2 \\(%\\)\\s*=\\s*31\\.86")
  expect_manual_output_match(e3, "I2 \\(%\\)\\s*=\\s*95\\.19")

  e4a <- manual_section(res, "EX4A", "EX4B")
  expect_manual_output_match(e4a, "LR chi2\\(1\\)\\s*=\\s*48\\.52")

  e4b <- manual_section(res, "EX4B", "EX4C")
  expect_manual_output_match(e4b, "LR chi2\\(1\\)\\s*=\\s*17\\.77")

  e4c <- manual_section(res, "EX4C")
  expect_manual_row_approx(e4c, "^\\s*main_model\\s+", c(55), tol = 1e-12)
  expect_manual_output_match(e4c, "-7\\.9587")
  expect_manual_output_match(e4c, "21\\.917")
  expect_manual_output_match(e4c, "27\\.939")
})

test_that("meta meregress examples 5-7: random slopes, covariance structures, sensitivity", {
  res <- run_manual_example(
    c(
      'use "schoolcal.dta", clear',
      'display "EX5"',
      "meta meregress stdmdiff year_c || district: year_c || school:, esvarvariable(var)",
      "local options noheader nolog cformat(%9.3f)",
      'display "EX6_UN"',
      "meta meregress stdmdiff year_c || district: year_c, covariance(unstructured) || school:, esvarvariable(var) `options'",
      'display "EX6_A"',
      "matrix A = (. ,.5 \\ .5 ,.)",
      "meta meregress stdmdiff year_c || district: year_c, covariance(custom A) || school:, esvarvariable(var) `options'",
      'display "EX6_B"',
      "matrix B = (.a ,.5 \\ .5 ,.a)",
      "meta meregress stdmdiff year_c || district: year_c, covariance(custom B) || school:, esvarvariable(var) `options'",
      'display "EX6_RECOV"',
      "estat recovariance",
      'display "EX6_SD"',
      "estat sd, variance",
      'display "EX7"',
      "matrix Sigma1 = (.,0\\0,.)",
      "matrix Sigma2 = (.,.4\\.4,.)",
      "matrix Sigma3 = (.,.8\\.8,.)",
      "quietly meta meregress stdmdiff year_c || district: year_c, covariance(custom Sigma1) || school:, esvarvariable(var)",
      "estimates store corr0",
      "quietly meta meregress stdmdiff year_c || district: year_c, covariance(custom Sigma2) || school:, esvarvariable(var)",
      "estimates store corr4",
      "quietly meta meregress stdmdiff year_c || district: year_c, covariance(custom Sigma3) || school:, esvarvariable(var)",
      "estimates store corr8",
      "estimates table corr0 corr4 corr8, keep(stdmdiff:year_c stdmdiff:_cons) b(%8.3f) se(%8.3f)"
    ),
    data = "schoolcal"
  )

  expect_identical(res$status, 0L, info = res$output)

  # Verified in R (optim + numDeriv): the EX5 REML log-likelihood on schoolcal.dta
  # is bimodal. Stata 19's EM->NR path stops at a local maximum (ll = -7.209530,
  # sd = (0.03353, 0.06437, 0.18081), b = (0.00960, 0.16096)), whereas Dodo's
  # multi-start BFGS locates the strictly higher global REML maximum:
  # ll = -7.181389, sd = (0.01772, 0.21924, 0.18077), b = (0.00596, 0.18058).
  e5 <- manual_section(res, "EX5", "EX6_UN")
  expect_manual_output_match(e5, "Log restricted-likelihood\\s+=\\s+-7\\.1814|-7\\.1813")
  expect_manual_row_approx(e5, "^\\s*year_c\\s+", c(0.0059598, 0.0106378, 0.56, 0.575), tol = 2e-3)
  expect_manual_row_approx(e5, "^\\s*_cons\\s+", c(0.1805809, 0.0904865, 2.00, 0.046), tol = 2e-3)
  expect_manual_output_match(e5, "Q_M = chi2\\(54\\) =\\s+550\\.26")
  expect_manual_row_approx(e5, "sd\\(year_c\\)", c(0.0177248), tol = 2e-3)
  expect_manual_row_approx(e5, "sd\\(_cons\\)", c(0.2192389), tol = 5e-3)

  e6un <- manual_section(res, "EX6_UN", "EX6_A")
  expect_manual_row_approx(e6un, "^\\s*year_c\\s+", c(0.007, 0.010, 0.71, 0.479), tol = 3e-3)
  expect_manual_row_approx(e6un, "^\\s*_cons\\s+", c(0.160, 0.076, 2.12, 0.034), tol = 5e-3)
  expect_manual_row_approx(e6un, "sd\\(_cons\\)", c(0.180), tol = 5e-3)

  e6a <- manual_section(res, "EX6_A", "EX6_B")
  expect_manual_row_approx(e6a, "^\\s*year_c\\s+", c(0.007, 0.011, 0.67, 0.500), tol = 3e-3)
  expect_manual_row_approx(e6a, "^\\s*_cons\\s+", c(0.170, 0.082, 2.08, 0.038), tol = 5e-3)
  expect_manual_output_match(e6a, "0\\.500\\*")

  e6b <- manual_section(res, "EX6_B", "EX6_RECOV")
  expect_manual_row_approx(e6b, "^\\s*year_c\\s+", c(0.010, 0.012, 0.79, 0.427), tol = 3e-3)
  expect_manual_row_approx(e6b, "^\\s*_cons\\s+", c(0.154, 0.076, 2.02, 0.043), tol = 5e-3)
  expect_manual_row_approx(e6b, "sd\\(year_c _cons\\)", c(0.033), tol = 3e-3)

  e6rc <- manual_section(res, "EX6_RECOV", "EX6_SD")
  expect_manual_row_approx(e6rc, "^\\s*year_c\\s+", c(0.0010852), tol = 2e-4)
  expect_manual_row_approx(e6rc, "^\\s*_cons\\s+", c(0.0005426, 0.0010852), tol = 2e-4)

  e6sd <- manual_section(res, "EX6_SD", "EX7")
  expect_manual_row_approx(e6sd, "var\\(year_c _cons\\)", c(0.0010852), tol = 2e-4)
  expect_manual_row_approx(e6sd, "cov\\(year_c,_cons\\)", c(0.0005426), tol = 2e-4)
  expect_manual_row_approx(e6sd, "var\\(_cons\\)", c(0.0326401), tol = 1e-3)

  e7 <- manual_section(res, "EX7")
  expect_manual_row_approx(e7, "^\\s*year_c\\s+", c(0.006, 0.007, 0.007), tol = 3e-3)
  expect_manual_row_approx(e7, "^\\s*_cons\\s+", c(0.181, 0.172, 0.164), tol = 5e-3)
})
