# Stata 19 Survival Analysis Reference Manual — stmh
# https://www.stata.com/manuals/ststmh.pdf
#
# Worked examples:
# - Example 1: Stratified rate ratios (hienergy by ageband, and by job) (diet.dta)
# - Example 2: Log-linear trend test for height controlling for ageband (diet.dta)

test_that("ST manual 029 stmh: Examples 1 and 2 diet.dta match manual", {
  res <- run_manual_example(
    c(
      'use "diet.dta", clear',
      'stset dox, origin(time dob) enter(time doe) id(id) scale(365.25) fail(fail==1 3 13)',
      'display "SPLIT_BEGIN"',
      'stsplit ageband, at(40(10)70) after(time=dob) trim',
      'display "EX1A_BEGIN"',
      'stmh hienergy ageband',
      'display "EX1A_R rratio=" r(rratio) " chi2=" r(chi2) " p=" r(p) " lb=" r(lb) " ub=" r(ub)',
      'display "EX1B_BEGIN"',
      'stmh hienergy ageband, by(job)',
      'display "EX1B_R rratio=" r(rratio) " chi2=" r(chi2) " p=" r(p) " lb=" r(lb) " ub=" r(ub) " chi2_u=" r(chi2_unequal) " p_u=" r(p_unequal)',
      'display "EX2_BEGIN"',
      'stmh height ageband',
      'display "EX2_R rratio=" r(rratio) " chi2=" r(chi2) " p=" r(p) " lb=" r(lb) " ub=" r(ub)'
    ),
    data = "diet"
  )

  expect_identical(res$status, 0L, info = res$output)

  sp <- manual_section(res, "SPLIT_BEGIN", "EX1A_BEGIN")
  expect_manual_output_match(sp, "26 observations trimmed because of lower bound")
  expect_manual_output_match(sp, "418 observations \\(episodes\\) created")

  ex1a <- manual_section(res, "EX1A_BEGIN", "EX1B_BEGIN")
  expect_manual_output_match(ex1a, "Mantel-\\s*Haenszel estimate of the rate ratio")
  expect_manual_output_match(ex1a, "comparing hienergy==1 vs\\. hienergy==0")
  expect_manual_output_match(ex1a, "controlling for ageband")
  expect_manual_num_approx(ex1a, "rratio", 0.534, tol = 2e-3, label = "ex1a r(rratio)")
  expect_manual_num_approx(ex1a, "chi2", 4.36, tol = 2e-2, label = "ex1a r(chi2)")
  expect_manual_num_approx(ex1a, "p", 0.0369, tol = 1e-3, label = "ex1a r(p)")
  expect_manual_num_approx(ex1a, "lb", 0.293, tol = 2e-3, label = "ex1a r(lb)")
  expect_manual_num_approx(ex1a, "ub", 0.972, tol = 3e-3, label = "ex1a r(ub)")

  ex1b <- manual_section(res, "EX1B_BEGIN", "EX2_BEGIN")
  expect_manual_row_approx(ex1b, "^\\s*0\\s+", c(0.42, 0.13, 1.33), tol = 1e-2, label = "ex1b job 0")
  expect_manual_row_approx(ex1b, "^\\s*1\\s+", c(0.64, 0.22, 1.87), tol = 1e-2, label = "ex1b job 1")
  expect_manual_row_approx(ex1b, "^\\s*2\\s+", c(0.51, 0.21, 1.26), tol = 1e-2, label = "ex1b job 2")
  expect_manual_num_approx(ex1b, "rratio", 0.521, tol = 2e-3, label = "ex1b r(rratio)")
  expect_manual_num_approx(ex1b, "chi2", 4.88, tol = 2e-2, label = "ex1b r(chi2)")
  expect_manual_num_approx(ex1b, "p", 0.0271, tol = 1e-3, label = "ex1b r(p)")
  expect_manual_num_approx(ex1b, "lb", 0.289, tol = 2e-3, label = "ex1b r(lb)")
  expect_manual_num_approx(ex1b, "ub", 0.939, tol = 3e-3, label = "ex1b r(ub)")
  expect_manual_row_approx(ex1b, "chi2\\(2\\)\\s*=", 0.28, tol = 2e-2, label = "ex1b unequal chi2")
  expect_manual_row_approx(ex1b, "Pr>chi2\\s*=", 0.8695, tol = 2e-3, label = "ex1b unequal p")
  expect_manual_num_approx(ex1b, "chi2_u", 0.28, tol = 2e-2, label = "ex1b r(chi2_unequal)")
  expect_manual_num_approx(ex1b, "p_u", 0.8695, tol = 2e-3, label = "ex1b r(p_unequal)")

  ex2 <- manual_section(res, "EX2_BEGIN")
  expect_manual_output_match(ex2, "Score test for trend of rates with height")
  expect_manual_num_approx(ex2, "rratio", 0.906, tol = 2e-3, label = "ex2 r(rratio)")
  expect_manual_num_approx(ex2, "chi2", 18.60, tol = 5e-2, label = "ex2 r(chi2)")
  expect_manual_num_approx(ex2, "p", 0.0000, tol = 1e-3, label = "ex2 r(p)")
  expect_manual_num_approx(ex2, "lb", 0.866, tol = 2e-3, label = "ex2 r(lb)")
  expect_manual_num_approx(ex2, "ub", 0.948, tol = 2e-3, label = "ex2 r(ub)")
})
