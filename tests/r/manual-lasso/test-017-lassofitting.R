# Manual entry: [LASSO] lasso fitting — The process (in a nutshell) of fitting lasso models
# URL: https://www.stata.com/manuals/lassolassofitting.pdf

test_that("lasso fitting: stop(), cvtolerance(), bictolerance(), alllambdas, selection(none), strict/stopok/gridminok", {
  code <- '
sysuse auto, clear
* selection(none) evaluates grid without choosing optimal via CV/BIC
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(none) stop(0)
display "NONE_N=" e(N)
display "NONE_L1=" %12.7f e(lambda_gmax)
display "NONE_L100=" %12.7f e(lambda_last)
lassoknots, display(nonzero r2 bic)

* Default CV stops early when minimum found; alllambdas + stop(0) evaluates full grid
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv) rseed(12345)
display "EARLY_LAST=" %12.7f e(lambda_last)

lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv, alllambdas) stop(0) rseed(12345)
display "FULL_LAST=" %12.7f e(lambda_last)

* Large stop() stops much earlier
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv, stopok) stop(0.1) rseed(12345)
display "STOP01_LAST=" %12.7f e(lambda_last)

* Custom cvtolerance() and bictolerance()
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv) cvtolerance(1e-2) rseed(12345)
display "CVTOL_SEL=" %12.7f e(lambda_sel)

lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(bic) bictolerance(1e-3)
display "BICTOL_SEL=" %12.7f e(lambda_sel)

* strict on a tiny grid with monotonically declining CV errors out cleanly
capture noisily lasso linear mpg weight length, grid(5, ratio(0.5)) stop(0) selection(cv, strict) rseed(12345)
display "STRICT_RC=" _rc

* gridminok succeeds on a tiny grid with monotonically declining CV
lasso linear mpg weight length, grid(5, ratio(0.5)) stop(0) selection(cv, gridminok) rseed(12345)
display "GMIN_ID=" e(ID_sel)
display "GMIN_L=" %12.7f e(lambda_sel)
display "GMIN_LAST=" %12.7f e(lambda_gmin)
'
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "NONE_N"), 69)
  expect_manual_num_approx(res, "NONE_L1", 4.69114, tol = 1e-4)
  expect_manual_num_approx(res, "NONE_L100", 0.0004691, tol = 1e-6)
  expect_gt(manual_num(res, "EARLY_LAST"), manual_num(res, "FULL_LAST"))
  expect_manual_num_approx(res, "FULL_LAST", 0.0004691, tol = 1e-6)
  expect_gt(manual_num(res, "STOP01_LAST"), manual_num(res, "EARLY_LAST"))
  expect_true(is.finite(manual_num(res, "CVTOL_SEL")))
  expect_true(is.finite(manual_num(res, "BICTOL_SEL")))
  expect_gt(manual_num(res, "STRICT_RC"), 0)
  expect_equal(manual_num(res, "GMIN_ID"), 5)
  expect_manual_num_approx(res, "GMIN_L", manual_num(res, "GMIN_LAST"), tol = 1e-6)
})
