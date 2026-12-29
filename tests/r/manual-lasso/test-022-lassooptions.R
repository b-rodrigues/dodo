# Manual entry: [LASSO] lasso options — Lasso options for inferential models
# URL: https://www.stata.com/manuals/lassolassooptions.pdf

test_that("lasso options: per-variable lasso()/sqrtlasso(), *, grid(), stop(), tolerance(), dtolerance()", {
  code <- '
use breathe.dta, clear
do no2

* Per-variable overrides in dsregress
dsregress react no2_class, controls($cc i.($fc)) ///
  lasso(react, selection(cv, folds(5))) ///
  sqrtlasso(no2_class, selection(plugin, homoskedastic)) rseed(12345)
lassoinfo
matrix T1 = r(table)
display "OPT1_N=" e(N)
display "OPT1_B=" %12.7f _b[no2_class]

* Wildcard lasso(*, ...) with grid() and stop()
dsregress react no2_class, controls($cc i.($fc)) ///
  lasso(*, selection(cv, alllambdas) grid(40, ratio(1e-3)) stop(0)) rseed(12345)
display "OPT2_N=" e(N)
lassoknots, for(react)

* tolerance() and dtolerance() suboptions
dsregress react no2_class, controls($cc i.($fc)) ///
  lasso(*, selection(bic) tolerance(1e-8)) rseed(12345)
display "OPT3_N=" e(N)

dsregress react no2_class, controls($cc i.($fc)) ///
  lasso(*, selection(bic) dtolerance(1e-6)) rseed(12345)
display "OPT4_N=" e(N)

* Logit global sqrtlasso applies only to varsofinterest (not depvar)
gen byte miss1 = (omissions >= 1) if !missing(omissions)
dslogit miss1 no2_class, controls($cc i.($fc)) sqrtlasso
display "OPT5_N=" e(N)
display "OPT5_B=" %12.7f _b[no2_class]

* Invalid sqrtlasso(depvar) on logit errors cleanly
capture noisily dslogit miss1 no2_class, controls($cc i.($fc)) sqrtlasso(miss1)
display "OPT6_RC=" _rc
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "OPT1_N"), 1036)
  expect_true(is.finite(manual_num(res, "OPT1_B")))
  expect_manual_output_match(res, "react.*cv")
  expect_manual_output_match(res, "no2_class.*plugin")
  expect_equal(manual_num(res, "OPT2_N"), 1036)
  expect_equal(manual_num(res, "OPT3_N"), 1036)
  expect_equal(manual_num(res, "OPT4_N"), 1036)
  expect_equal(manual_num(res, "OPT5_N"), 1036)
  expect_gt(manual_num(res, "OPT6_RC"), 0)
})
