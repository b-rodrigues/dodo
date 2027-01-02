# Manual reference: Stata 19 [XT] xtstreg postestimation
# Official PDF: https://www.stata.com/manuals/xtxtstregpostestimation.pdf
#
# Postestimation tools after xtstreg: predict (xb [default], mean, mean0,
# median0, hazard, hazard0, surv, surv0, stdp; option nooffset), margins
# (default predict(mean); hazard0, surv0, and stdp disallowed), and stcurve
# (default option marginal).

test_that("[XT] xtstreg postestimation Example 1: predict mean/mean0/median0 and stcurve", {
  code <- '
use "catheter.dta", clear
quietly xtset patient
quietly xtstreg age female, distribution(weibull)
predict mean, mean
predict mean0, mean0
predict median0, median0
display "===LIST==="
list patient mean mean0 median0 in 1/10, sepby(patient)
display "===STCURVE==="
stcurve, survival at1(age=50 female=0) at2(age=50 female=1)
graph export "xtstreg_stcurve.svg", replace
display "===END==="
'
  res <- run_manual_example(code, data = c("catheter"))

  lst <- manual_section(res, "===LIST===", "===STCURVE===")
  expect_manual_output_match(lst, "patient\\s+mean\\s+mean0\\s+median0")
  expect_manual_row_approx(
    lst, "^\\s*1\\.\\s*(?:[|│]\\s*)?(?=\\d)",
    c(1, 60.97527, 40.39634, 32.34459), tol = 1e-3, label = "obs 1"
  )
  expect_manual_row_approx(
    lst, "^\\s*2\\.\\s*(?:[|│]\\s*)?(?=\\d)",
    c(1, 60.97527, 40.39634, 32.34459), tol = 1e-3, label = "obs 2"
  )
  expect_manual_row_approx(
    lst, "^\\s*3\\.\\s*(?:[|│]\\s*)?(?=\\d)",
    c(2, 204.0082, 135.1562, 108.217), tol = 1e-3, label = "obs 3"
  )
  expect_manual_row_approx(
    lst, "^\\s*4\\.\\s*(?:[|│]\\s*)?(?=\\d)",
    c(2, 204.0082, 135.1562, 108.217), tol = 1e-3, label = "obs 4"
  )
  expect_manual_row_approx(
    lst, "^\\s*5\\.\\s*(?:[|│]\\s*)?(?=\\d)",
    c(3, 59.56653, 39.46305, 31.59731), tol = 1e-3, label = "obs 5"
  )
  expect_manual_row_approx(
    lst, "^\\s*6\\.\\s*(?:[|│]\\s*)?(?=\\d)",
    c(3, 59.56653, 39.46305, 31.59731), tol = 1e-3, label = "obs 6"
  )
  expect_manual_row_approx(
    lst, "^\\s*7\\.\\s*(?:[|│]\\s*)?(?=\\d)",
    c(4, 224.6581, 148.8368, 119.1708), tol = 1e-3, label = "obs 7"
  )
  expect_manual_row_approx(
    lst, "^\\s*8\\.\\s*(?:[|│]\\s*)?(?=\\d)",
    c(4, 224.6581, 148.8368, 119.1708), tol = 1e-3, label = "obs 8"
  )
  expect_manual_row_approx(
    lst, "^\\s*9\\.\\s*(?:[|│]\\s*)?(?=\\d)",
    c(5, 67.7384, 44.87694, 35.93212), tol = 1e-3, label = "obs 9"
  )
  expect_manual_row_approx(
    lst, "^\\s*10\\.\\s*(?:[|│]\\s*)?(?=\\d)",
    c(5, 67.7384, 44.87694, 35.93212), tol = 1e-3, label = "obs 10"
  )

  sc <- manual_section(res, "===STCURVE===", "===END===")
  expect_manual_output_match(sc, "\\(option marginal assumed\\)")
  expect_manual_output_match(sc, "note: function evaluated at specified values of selected covariates and")
  expect_manual_output_match(sc, "overall means of other covariates \\(if any\\)\\.")
  expect_manual_plot_saved(res, "xtstreg_stcurve.svg")
})
