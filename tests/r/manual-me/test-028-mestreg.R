# Stata 19 Multilevel Mixed-Effects Reference Manual — mestreg
# https://www.stata.com/manuals/memestreg.pdf
#
# Worked examples:
# - Example 1: Two-level random-intercept PH model (catheter.dta)
# - Example 2: Two-level random-intercept AFT model (nohr, time, gamma) (catheter.dta)
# - Example 3: Two-level random-slope model (independent & unstructured) (angina.dta)
# - Example 4: Three-level random-intercept model + lrtest (jobhistory.dta)

test_that("ME manual 028 mestreg: Examples 1 and 2 catheter.dta match manual", {
  res <- run_manual_example(
    c(
      'use "catheter.dta", clear',
      'stset time, failure(infect)',
      'display "EX1_BEGIN"',
      'mestreg age female || patient:, distribution(weibull)',
      'display "NOHR_BEGIN"',
      'mestreg, nohr',
      'display "AFT_BEGIN"',
      'mestreg age female || patient:, distribution(weibull) time',
      'display "GAMMA_BEGIN"',
      'mestreg age female || patient:, distribution(gamma)'
    ),
    data = "catheter"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1 <- manual_section(res, "EX1_BEGIN", "NOHR_BEGIN")
  expect_manual_output_match(ex1, "Mixed-effects Weibull PH regression\\s+Number of obs\\s*=\\s*76")
  expect_manual_row_approx(ex1, "Number of groups\\s*=", 38, tol = 0, label = "ex1 groups")
  expect_manual_row_approx(ex1, "Wald chi2\\(2\\)\\s*=", 10.12, tol = 0.1, label = "ex1 Wald")
  expect_manual_row_approx(ex1, "Log likelihood\\s*=", -329.87832, tol = 1e-2, label = "ex1 ll")
  expect_manual_row_approx(ex1, "^\\s*age\\s+", c(1.007348, 0.013788, 0.53, 0.593), tol = 2e-3, label = "ex1 age HR")
  expect_manual_row_approx(ex1, "^\\s*female\\s+", c(0.1904727, 0.099992, -3.16, 0.002), tol = 2e-3, label = "ex1 female HR")
  expect_manual_row_approx(ex1, "^\\s*_cons\\s+", c(0.0072901, 0.0072274, -4.96, 0.000), tol = 2e-3, label = "ex1 _cons HR")
  expect_manual_row_approx(ex1, "/ln_p\\s+", c(0.2243233, 0.1402795), tol = 2e-3, label = "ex1 ln_p")
  expect_manual_row_approx(ex1, "var\\(_cons\\)", c(0.8308495, 0.4978425), tol = 5e-3, label = "ex1 var")
  expect_manual_row_approx(ex1, "chibar2\\(01\\)\\s*=", 9.40, tol = 0.05, label = "ex1 chibar2")

  nohr <- manual_section(res, "NOHR_BEGIN", "AFT_BEGIN")
  expect_manual_row_approx(nohr, "^\\s*age\\s+", c(0.0073207, 0.0136874, 0.53, 0.593), tol = 2e-3, label = "nohr age")
  expect_manual_row_approx(nohr, "^\\s*female\\s+", c(-1.658247, 0.5249676, -3.16, 0.002), tol = 3e-3, label = "nohr female")
  expect_manual_row_approx(nohr, "^\\s*_cons\\s+", c(-4.921236, 0.9914009, -4.96, 0.000), tol = 5e-3, label = "nohr _cons")

  aft <- manual_section(res, "AFT_BEGIN", "GAMMA_BEGIN")
  expect_manual_output_match(aft, "Mixed-effects Weibull AFT regression")
  expect_manual_row_approx(aft, "Wald chi2\\(2\\)\\s*=", 13.00, tol = 0.1, label = "aft Wald")
  expect_manual_row_approx(aft, "Log likelihood\\s*=", -329.87832, tol = 1e-2, label = "aft ll")
  expect_manual_row_approx(aft, "^\\s*age\\s+", c(-0.0058496, 0.010872, -0.54, 0.591), tol = 2e-3, label = "aft age")
  expect_manual_row_approx(aft, "^\\s*female\\s+", c(1.325034, 0.3719102, 3.56, 0.000), tol = 3e-3, label = "aft female")
  expect_manual_row_approx(aft, "^\\s*_cons\\s+", c(3.932346, 0.5663757, 6.94, 0.000), tol = 5e-3, label = "aft _cons")
  expect_manual_row_approx(aft, "/ln_p\\s+", c(0.2243237, 0.1402794), tol = 2e-3, label = "aft ln_p")
  expect_manual_row_approx(aft, "var\\(_cons\\)", c(0.5304902, 0.2343675), tol = 5e-3, label = "aft var")

  gm <- manual_section(res, "GAMMA_BEGIN")
  expect_manual_output_match(gm, "Mixed-effects gamma AFT regression")
  expect_manual_row_approx(gm, "Wald chi2\\(2\\)\\s*=", 13.23, tol = 0.1, label = "gm Wald")
  expect_manual_row_approx(gm, "Log likelihood\\s*=", -329.52634, tol = 1e-2, label = "gm ll")
  expect_manual_row_approx(gm, "^\\s*age\\s+", c(-0.0060276, 0.0108267, -0.56, 0.578), tol = 2e-3, label = "gm age")
  expect_manual_row_approx(gm, "^\\s*female\\s+", c(1.324745, 0.3685132, 3.59, 0.000), tol = 3e-3, label = "gm female")
  expect_manual_row_approx(gm, "^\\s*_cons\\s+", c(3.873854, 0.5628993, 6.88, 0.000), tol = 5e-3, label = "gm _cons")
  expect_manual_row_approx(gm, "/logs\\s+", c(-0.1835075, 0.1008892), tol = 2e-3, label = "gm logs")
  expect_manual_row_approx(gm, "var\\(_cons\\)", c(0.5071823, 0.2241959), tol = 5e-3, label = "gm var")
  expect_manual_row_approx(gm, "chibar2\\(01\\)\\s*=", 11.13, tol = 0.1, label = "gm chibar2")
})

test_that("ME manual 028 mestreg: Example 3 angina.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "angina.dta", clear',
      'stset seconds, failure(angina) id(tid)',
      'display "RI_BEGIN"',
      'mestreg occasion##treat || pid:, distribution(weibull) nofvlabel',
      'display "RS_BEGIN"',
      'mestreg occasion##treat || pid: i.treat, distribution(weibull) covariance(unstructured) nofvlabel'
    ),
    data = "angina"
  )

  expect_identical(res$status, 0L, info = res$output)

  ri <- manual_section(res, "RI_BEGIN", "RS_BEGIN")
  expect_manual_output_match(ri, "Mixed-effects Weibull PH regression\\s+Number of obs\\s*=\\s*168")
  expect_manual_row_approx(ri, "Wald chi2\\(6\\)\\s*=", 78.14, tol = 0.5, label = "ri Wald")
  expect_manual_row_approx(ri, "Log likelihood\\s*=", -885.67135, tol = 0.05, label = "ri ll")
  expect_manual_row_approx(ri, "^\\s*1\\.treat\\s+", c(0.3825531, 0.128784, -2.85, 0.004), tol = 5e-3, label = "ri treat")
  expect_manual_row_approx(ri, "/ln_p\\s+", c(1.640297, 0.0689544), tol = 3e-3, label = "ri ln_p")
  expect_manual_row_approx(ri, "var\\(_cons\\)", c(4.529641, 1.544175), tol = 2e-2, label = "ri var")
  expect_manual_row_approx(ri, "chibar2\\(01\\)\\s*=", 177.40, tol = 0.5, label = "ri chibar2")

  rs <- manual_section(res, "RS_BEGIN")
  expect_manual_row_approx(rs, "Wald chi2\\(6\\)\\s*=", 50.18, tol = 0.5, label = "rs Wald")
  expect_manual_row_approx(rs, "Log likelihood\\s*=", -859.50038, tol = 0.05, label = "rs ll")
  expect_manual_row_approx(rs, "^\\s*1\\.treat\\s+", c(0.2147751, 0.1280091, -2.58, 0.010), tol = 5e-3, label = "rs treat")
  expect_manual_row_approx(rs, "/ln_p\\s+", c(1.91931, 0.0736166), tol = 3e-3, label = "rs ln_p")
  expect_manual_row_approx(rs, "var\\(1\\.treat\\)", c(4.682507, 1.956897), tol = 3e-2, label = "rs var treat")
  expect_manual_row_approx(rs, "var\\(_cons\\)", c(6.939041, 2.372975), tol = 3e-2, label = "rs var cons")
  expect_manual_row_approx(rs, "cov\\(1\\.treat", c(1.73782, 1.313054), tol = 3e-2, label = "rs cov")
  expect_manual_row_approx(rs, "chi2\\(3\\)\\s*=", 229.74, tol = 0.5, label = "rs LR chi2")
})

test_that("ME manual 028 mestreg: Example 4 jobhistory.dta 2- and 3-level + lrtest match manual", {
  res <- run_manual_example(
    c(
      'use "jobhistory.dta", clear',
      'stset tend, origin(tstart) failure(failure)',
      'display "L2_BEGIN"',
      'mestreg education njobs prestige i.female || id:, distribution(weibull)',
      'estimates store randint',
      'display "L3_BEGIN"',
      'mestreg education njobs prestige i.female || birthyear: || id:, distribution(weibull)',
      'display "LR_BEGIN"',
      'lrtest randint .'
    ),
    data = "jobhistory"
  )

  expect_identical(res$status, 0L, info = res$output)

  l2 <- manual_section(res, "L2_BEGIN", "L3_BEGIN")
  expect_manual_output_match(l2, "Number of obs\\s*=\\s*600")
  expect_manual_row_approx(l2, "Number of groups\\s*=", 201, tol = 0, label = "l2 groups")
  expect_manual_row_approx(l2, "Wald chi2\\(4\\)\\s*=", 87.38, tol = 0.5, label = "l2 Wald")
  expect_manual_row_approx(l2, "Log likelihood\\s*=", -2442.8746, tol = 0.05, label = "l2 ll")
  expect_manual_row_approx(l2, "^\\s*education\\s+", c(1.11897, 0.0463468, 2.71, 0.007), tol = 3e-3, label = "l2 educ")
  expect_manual_row_approx(l2, "^\\s*njobs\\s+", c(0.7071195, 0.0357624, -6.85, 0.000), tol = 3e-3, label = "l2 njobs")
  expect_manual_row_approx(l2, "^\\s*prestige\\s+", c(0.9677567, 0.0069576, -4.56, 0.000), tol = 2e-3, label = "l2 prestige")
  expect_manual_row_approx(l2, "^\\s*1\\.female\\s+", c(1.75651, 0.3185526, 3.11, 0.002), tol = 5e-3, label = "l2 female")
  expect_manual_row_approx(l2, "/ln_p\\s+", c(0.1695545, 0.0453649), tol = 2e-3, label = "l2 ln_p")
  expect_manual_row_approx(l2, "var\\(_cons\\)", c(1.016459, 0.2149037), tol = 1e-2, label = "l2 var")
  expect_manual_row_approx(l2, "chibar2\\(01\\)\\s*=", 68.92, tol = 0.2, label = "l2 chibar2")

  l3 <- manual_section(res, "L3_BEGIN", "LR_BEGIN")
  expect_manual_row_approx(l3, "^\\s*birthyear\\s+", c(12, 3, 50.0, 99), tol = 0.1, label = "l3 birthyear")
  expect_manual_row_approx(l3, "^\\s*id\\s+", c(201, 1, 3.0, 9), tol = 0.1, label = "l3 id")
  expect_manual_row_approx(l3, "Wald chi2\\(4\\)\\s*=", 83.20, tol = 0.5, label = "l3 Wald")
  expect_manual_row_approx(l3, "Log likelihood\\s*=", -2439.9066, tol = 0.05, label = "l3 ll")
  expect_manual_row_approx(l3, "var\\(_cons\\)", c(0.0950371, 0.0741445), tol = 5e-3, occurrence = 1L, label = "l3 birthyear var")
  expect_manual_row_approx(l3, "var\\(_cons\\)", c(0.8728384, 0.2020938), tol = 1e-2, occurrence = 2L, label = "l3 id var")
  expect_manual_row_approx(l3, "chi2\\(2\\)\\s*=", 74.85, tol = 0.2, label = "l3 LR chi2")

  lr <- manual_section(res, "LR_BEGIN")
  expect_manual_row_approx(lr, "LR chi2\\(1\\)\\s*=", 5.94, tol = 0.05, label = "lrtest chi2")
  expect_manual_row_approx(lr, "Prob > chi2\\s*=", 0.0148, tol = 1e-3, label = "lrtest p")
})
