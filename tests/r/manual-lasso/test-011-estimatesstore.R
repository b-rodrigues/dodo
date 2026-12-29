# Manual entry: [LASSO] estimates store — Saving and restoring estimates in memory and on disk
# URL: https://www.stata.com/manuals/lassoestimatesstore.pdf

test_that("estimates store/restore/save/use (.ster + .stxer) and postestimation after lasso", {
  code <- '
sysuse auto, clear
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv, alllambdas) stop(0) rseed(12345)
estimates store mylasso1
display "L1_LSEL=" %12.7f e(lambda_sel)
display "L1_ID=" e(ID_sel)

estimates save mygreatlasso, replace

lassoselect lambda = 0.245
estimates store mylasso1sel
display "L1S_ID=" e(ID_sel)
display "L1S_LSEL=" %12.7f e(lambda_sel)

* Run a different model and confirm restore brings back full lasso state for current-only commands
regress mpg weight
estimates restore mylasso1
display "REST_CMD=" e(cmd)
display "REST_ID=" e(ID_sel)
lassoknots
cvplot, saving(est_cv.svg, replace)
coefpath, saving(est_cp.svg, replace)

* Compare stored estimates with lassogof and lassocoef
lassogof mylasso1 mylasso1sel
lassocoef mylasso1 mylasso1sel

* Clear memory and reload from disk (.ster + .stxer)
estimates clear
use auto.dta, clear
'
  # Second snippet tests estimates use in a fresh Dodo session reading saved files
  code_save <- '
sysuse auto, clear
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv, alllambdas) stop(0) rseed(12345)
estimates store mylasso1
display "L1_LSEL=" %12.7f e(lambda_sel)
display "L1_ID=" e(ID_sel)
estimates save mygreatlasso, replace

lassoselect id = 20
estimates store mylasso1sel
display "L1S_ID=" e(ID_sel)

regress mpg weight
estimates restore mylasso1
display "REST_CMD=" e(cmd)
display "REST_ID=" e(ID_sel)
lassoknots
cvplot, saving(est_cv.svg, replace)
coefpath, saving(est_cp.svg, replace)
lassogof mylasso1 mylasso1sel
lassocoef mylasso1 mylasso1sel
lassoinfo mylasso1 mylasso1sel

* Reload from disk in same session after clearing estimates
estimates clear
estimates use mygreatlasso
display "USE_CMD=" e(cmd)
display "USE_ID=" e(ID_sel)
display "USE_LSEL=" %12.7f e(lambda_sel)
lassoknots
predict double yhat_use, penalized
count if !missing(yhat_use)
display "USE_PRED_N=" r(N)
'
  res <- run_manual_example(code_save)
  expect_equal(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "file mygreatlasso\\.ster saved")
  expect_manual_output_match(res, "extended file mygreatlasso\\.stxer saved")
  expect_true(file.exists(file.path(res$workdir, "mygreatlasso.ster")))
  expect_true(file.exists(file.path(res$workdir, "mygreatlasso.stxer")))

  expect_equal(manual_tag(res, "REST_CMD"), "lasso")
  expect_equal(manual_num(res, "REST_ID"), manual_num(res, "L1_ID"))
  expect_equal(manual_num(res, "L1S_ID"), 20)
  expect_equal(manual_tag(res, "USE_CMD"), "lasso")
  expect_equal(manual_num(res, "USE_ID"), manual_num(res, "L1_ID"))
  expect_manual_num_approx(res, "USE_LSEL", manual_num(res, "L1_LSEL"), tol = 1e-6)
  expect_equal(manual_num(res, "USE_PRED_N"), 69)
  expect_manual_plot_saved(res, "est_cv.svg")
  expect_manual_plot_saved(res, "est_cp.svg")
})
