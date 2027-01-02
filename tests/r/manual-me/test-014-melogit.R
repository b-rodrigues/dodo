# Stata 19 Multilevel Mixed-Effects Reference Manual — melogit
# https://www.stata.com/manuals/memelogit.pdf
#
# Worked examples:
# - Example 1: Two-level random-intercept model (bangladesh.dta)
# - Example 2: Two-level random-slope model (independent & unstructured) + lrtest (bangladesh.dta)
# - Example 3: Alternative parameterization of random slopes (bangladesh.dta)
# - Example 4: Three-level random-intercept model, or (towerlondon.dta)
# - Example 5: Crossed-effects model (fifeschool.dta)

test_that("ME manual 014 melogit: Examples 1, 2, and 3 bangladesh.dta match manual", {
  res <- run_manual_example(
    c(
      'use "bangladesh.dta", clear',
      'display "EX1_BEGIN"',
      'melogit c_use i.urban age i.children, nofvlabel || district:',
      'estimates store r_int',
      'display "EX2_IND_BEGIN"',
      'melogit c_use i.urban age i.children, nofvlabel || district: i.urban',
      'estimates store r_urban',
      'display "LR1_BEGIN"',
      'lrtest r_int r_urban',
      'display "EX2_UN_BEGIN"',
      'melogit c_use i.urban age i.children, nofvlabel || district: i.urban, covariance(unstructured)',
      'estimates store r_urban_corr',
      'display "LR2_BEGIN"',
      'lrtest r_urban r_urban_corr',
      'display "EX3_BEGIN"',
      'melogit c_use ibn.urban age i.children, noconstant nofvlabel || district: ibn.urban, noconstant cov(unstructured)'
    ),
    data = "bangladesh"
  )

  expect_identical(res$status, 0L, info = res$output)

  ex1 <- manual_section(res, "EX1_BEGIN", "EX2_IND_BEGIN")
  expect_manual_output_match(ex1, "Mixed-effects logistic regression\\s+Number of obs\\s*=\\s*1,934")
  expect_manual_row_approx(ex1, "Number of groups\\s*=", 60, tol = 0, label = "ex1 groups")
  expect_manual_row_approx(ex1, "Wald chi2\\(5\\)\\s*=", 109.60, tol = 0.5, label = "ex1 Wald")
  expect_manual_row_approx(ex1, "Log likelihood\\s*=", -1206.8322, tol = 0.05, label = "ex1 ll")
  expect_manual_row_approx(ex1, "^\\s*1\\.urban\\s+", c(0.7322765, 0.1194857, 6.13, 0.000), tol = 2e-3, label = "ex1 urban")
  expect_manual_row_approx(ex1, "^\\s*age\\s+", c(-0.0264981, 0.0078916, -3.36, 0.001), tol = 1e-3, label = "ex1 age")
  expect_manual_row_approx(ex1, "^\\s*_cons\\s+", c(-1.68929, 0.1477591, -11.43, 0.000), tol = 3e-3, label = "ex1 _cons")
  expect_manual_row_approx(ex1, "var\\(_cons\\)", c(0.215618, 0.0733222), tol = 5e-3, label = "ex1 var")
  expect_manual_row_approx(ex1, "chibar2\\(01\\)\\s*=", 43.39, tol = 0.2, label = "ex1 chibar2")

  lr1 <- manual_section(res, "LR1_BEGIN", "EX2_UN_BEGIN")
  expect_manual_row_approx(lr1, "LR chi2\\(1\\)\\s*=", 3.66, tol = 0.05, label = "lr1 chi2")
  expect_manual_row_approx(lr1, "Prob > chi2\\s*=", 0.0558, tol = 3e-3, label = "lr1 p")

  ex2u <- manual_section(res, "EX2_UN_BEGIN", "LR2_BEGIN")
  expect_manual_row_approx(ex2u, "Wald chi2\\(5\\)\\s*=", 97.50, tol = 0.5, label = "ex2u Wald")
  expect_manual_row_approx(ex2u, "Log likelihood\\s*=", -1199.315, tol = 0.05, label = "ex2u ll")
  expect_manual_row_approx(ex2u, "^\\s*1\\.urban\\s+", c(0.8157875, 0.1715519, 4.76, 0.000), tol = 3e-3, label = "ex2u urban")
  expect_manual_row_approx(ex2u, "var\\(1\\.urban\\)", c(0.6663237, 0.3224689), tol = 5e-3, label = "ex2u var urban")
  expect_manual_row_approx(ex2u, "var\\(_cons\\)", c(0.3897448, 0.1292463), tol = 5e-3, label = "ex2u var cons")
  expect_manual_row_approx(ex2u, "cov\\(1\\.urban", c(-0.4058861, 0.1755414), tol = 5e-3, label = "ex2u cov")
  expect_manual_row_approx(ex2u, "chi2\\(3\\)\\s*=", 58.42, tol = 0.2, label = "ex2u LR chi2")

  lr2 <- manual_section(res, "LR2_BEGIN", "EX3_BEGIN")
  expect_manual_row_approx(lr2, "LR chi2\\(1\\)\\s*=", 11.38, tol = 0.1, label = "lr2 chi2")
  expect_manual_row_approx(lr2, "Prob > chi2\\s*=", 0.0007, tol = 5e-4, label = "lr2 p")

  ex3 <- manual_section(res, "EX3_BEGIN")
  expect_manual_row_approx(ex3, "Wald chi2\\(6\\)\\s*=", 120.24, tol = 0.5, label = "ex3 Wald")
  expect_manual_row_approx(ex3, "Log likelihood\\s*=", -1199.315, tol = 0.05, label = "ex3 ll")
  expect_manual_row_approx(ex3, "^\\s*0\\s+", c(-1.711652, 0.1605617, -10.66, 0.000), tol = 3e-3, label = "ex3 0.urban")
  expect_manual_row_approx(ex3, "^\\s*1\\s+", c(-0.8958623, 0.1704954, -5.25, 0.000), tol = 3e-3, occurrence = 1L, label = "ex3 1.urban")
  expect_manual_row_approx(ex3, "var\\(0\\.urban\\)", c(0.3897485, 0.1292403), tol = 5e-3, label = "ex3 var 0.urban")
  expect_manual_row_approx(ex3, "var\\(1\\.urban\\)", c(0.2442899, 0.1450625), tol = 5e-3, label = "ex3 var 1.urban")
  expect_manual_row_approx(ex3, "cov\\(0\\.urban", c(-0.0161411, 0.1057462), tol = 5e-3, label = "ex3 cov")
})

test_that("ME manual 014 melogit: Example 4 towerlondon.dta 3-level OR matches manual", {
  res <- run_manual_example(
    c(
      'use "towerlondon.dta", clear',
      'melogit dtlm difficulty i.group || family: || subject:, or'
    ),
    data = "towerlondon"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Mixed-effects logistic regression\\s+Number of obs\\s*=\\s*677")
  expect_manual_row_approx(res, "^\\s*family\\s+", c(118, 2, 5.7, 27), tol = 0.1, label = "family group")
  expect_manual_row_approx(res, "^\\s*subject\\s+", c(226, 2, 3.0, 3), tol = 0.1, label = "subject group")
  expect_manual_row_approx(res, "Wald chi2\\(3\\)\\s*=", 74.90, tol = 0.5, label = "Wald")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -305.12041, tol = 1e-2, label = "ll")
  expect_manual_row_approx(res, "^\\s*difficulty\\s+", c(0.1923372, 0.037161, -8.53, 0.000), tol = 3e-3, label = "difficulty OR")
  expect_manual_row_approx(res, "^\\s*2\\s+", c(0.7798263, 0.2763763, -0.70, 0.483), tol = 5e-3, label = "group 2 OR")
  expect_manual_row_approx(res, "^\\s*3\\s+", c(0.3491318, 0.13965, -2.63, 0.009), tol = 5e-3, label = "group 3 OR")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.226307, 0.0644625, -5.22, 0.000), tol = 3e-3, label = "_cons OR")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.5692105, 0.5215654), tol = 5e-3, occurrence = 1L, label = "family var")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(1.137917, 0.6854853), tol = 5e-3, occurrence = 2L, label = "subject var")
  expect_manual_row_approx(res, "chi2\\(2\\)\\s*=", 17.54, tol = 0.1, label = "LR chi2")
})

test_that("ME manual 014 melogit: Example 5 fifeschool.dta crossed-effects matches manual", {
  res <- run_manual_example(
    c(
      'use "fifeschool.dta", clear',
      'generate byte attain_gt_6 = attain > 6',
      'melogit attain_gt_6 sex || _all:R.sid || pid:, or'
    ),
    data = "fifeschool"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Integration method:\\s+laplace")
  expect_manual_output_match(res, "Number of obs\\s*=\\s*3,435")
  expect_manual_row_approx(res, "^\\s*_all\\s+", c(1, 3435, 3435.0, 3435), tol = 0.1, label = "_all group")
  expect_manual_row_approx(res, "^\\s*pid\\s+", c(148, 1, 23.2, 72), tol = 0.1, label = "pid group")
  expect_manual_row_approx(res, "Wald chi2\\(1\\)\\s*=", 14.33, tol = 0.2, label = "Wald")
  expect_manual_row_approx(res, "Log likelihood\\s*=", -2220.0035, tol = 0.2, label = "ll")
  # Crossed Laplace: OR and SE match Stata 19 to 4-6 digits; allow 0.02 on z (2-decimal rounding quantum + exact Laplace Hessian)
  expect_manual_row_approx(res, "^\\s*sex\\s+", c(1.325119, 0.0985247, 3.79, 0.000), tol = c(5e-3, 5e-3, 0.02, 1e-3), label = "sex OR")
  expect_manual_row_approx(res, "^\\s*_cons\\s+", c(0.5311554, 0.0621222, -5.41, 0.000), tol = c(5e-3, 5e-3, 0.02, 1e-3), label = "_cons OR")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.1239764, 0.0693322), tol = 5e-3, occurrence = 1L, label = "sid var")
  expect_manual_row_approx(res, "var\\(_cons\\)", c(0.452049, 0.0951708), tol = 5e-3, occurrence = 2L, label = "pid var")
  expect_manual_row_approx(res, "chi2\\(2\\)\\s*=", 195.80, tol = 1.0, label = "LR chi2")
})
