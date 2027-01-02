# Stata 19 Multilevel Mixed-Effects Reference Manual — metobit postestimation
# https://www.stata.com/manuals/memetobitpostestimation.pdf
#
# Worked example:
# - Example 1: Predicting censored and uncensored means (nlswork3.dta)

test_that("ME manual 031 metobit postestimation: Example 1 nlswork3.dta matches manual", {
  res <- run_manual_example(
    c(
      'use "nlswork3.dta", clear',
      'metobit ln_wage union age south##c.grade || idcode:, ul(1.9)',
      'predict uncens_pred, eta marginal',
      'predict cens_pred, ystar(.,1.9) marginal',
      'generate double ln_wage_cens = min(ln_wage,1.9)',
      'count if missing(uncens_pred)',
      'display "MISS_UNC=" r(N)',
      'summarize cens_pred',
      'display "MAX_CENS=" %10.6f r(max)',
      'scatter uncens_pred ln_wage_cens, name(gr1) xsize(4) ysize(4)',
      'scatter cens_pred ln_wage_cens, name(gr2) xsize(4) ysize(4)',
      'graph combine gr1 gr2, ycommon',
      'graph export "ex1_metobit.svg", replace'
    ),
    data = "nlswork3"
  )

  expect_identical(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "MISS_UNC"), 9310)
  expect_lte(manual_num(res, "MAX_CENS"), 1.9 + 1e-6)
  expect_manual_plot_saved(res, "ex1_metobit.svg")
})
