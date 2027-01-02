# Stata 19 Survival Analysis Reference Manual — stmc
# https://www.stata.com/manuals/ststmc.pdf
#
# Worked examples:
# - Example 1: Mantel-Cox rate ratio for hienergy controlling for age (diet.dta)

test_that("ST manual 026 stmc: Example 1 diet.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "diet.dta", clear',
      'display "STSET_BEGIN"',
      'stset dox, origin(time dob) enter(time doe) id(id) scale(365.25) fail(fail==1 3 13)',
      'display "EX1_BEGIN"',
      'stmc hienergy',
      'display "EX1_R rratio=" r(rratio) " chi2=" r(chi2) " p=" r(p) " level=" r(level) " lb=" r(lb) " ub=" r(ub)'
    ),
    data = "diet"
  )

  expect_identical(res$status, 0L, info = res$output)

  st <- manual_section(res, "STSET_BEGIN", "EX1_BEGIN")
  expect_manual_output_match(st, "337\\s+total observations")
  expect_manual_output_match(st, "337\\s+subjects")
  expect_manual_output_match(st, "46\\s+failures in single-failure-per-subject data")
  expect_manual_output_match(st, "4,603\\.669\\s+total analysis time at risk")
  expect_manual_row_approx(st, "Earliest observed entry t\\s*=", 30.07529, tol = 1e-4, label = "stset entry")
  expect_manual_row_approx(st, "Last observed exit t\\s*=", 69.99863, tol = 1e-4, label = "stset exit")

  ex1 <- manual_section(res, "EX1_BEGIN")
  expect_manual_output_match(ex1, "Mantel-\\s*Cox estimate of the rate ratio")
  expect_manual_output_match(ex1, "comparing hienergy==1 vs\\. hienergy==0")
  expect_manual_output_match(ex1, "controlling for time \\(clicks\\)")
  expect_manual_row_approx(ex1, "^\\s*0\\.537\\s+", c(4.20, 0.0403, 0.293, 0.982), tol = 1e-2, label = "ex1 row")
  expect_manual_num_approx(ex1, "rratio", 0.537, tol = 2e-3, label = "r(rratio)")
  expect_manual_num_approx(ex1, "chi2", 4.20, tol = 2e-2, label = "r(chi2)")
  expect_manual_num_approx(ex1, "p", 0.0403, tol = 1e-3, label = "r(p)")
  expect_manual_num_approx(ex1, "level", 95, tol = 0, label = "r(level)")
  expect_manual_num_approx(ex1, "lb", 0.293, tol = 2e-3, label = "r(lb)")
  expect_manual_num_approx(ex1, "ub", 0.982, tol = 3e-3, label = "r(ub)")
})
