# Manual entry: [LASSO] estimates store — Saving and restoring estimates in memory and on disk
# URL: https://www.stata.com/manuals/lassoestimatesstore.pdf

test_that("estimates store/restore/save/use (.ster + .stxer) and postestimation after lasso", {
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
estimates store reg1
estimates save stale_reg, replace
capture lassoknots
display "RC_KNOTS=" _rc
capture lassocoef
display "RC_COEF=" _rc
capture lassogof
display "RC_GOF=" _rc
capture lassoselect id = 5
display "RC_SEL=" _rc
capture coefpath
display "RC_CP=" _rc
capture cvplot
display "RC_CVP=" _rc
capture bicplot
display "RC_BICP=" _rc
capture lasso
display "RC_REPLAY=" _rc
lassoinfo *
display "INFO_NAMES=" r(names)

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
  expect_true(file.exists(file.path(res$workdir, "stale_reg.ster")))
  expect_false(file.exists(file.path(res$workdir, "stale_reg.stxer")))
  expect_equal(manual_num(res, "RC_KNOTS"), 321)
  expect_equal(manual_num(res, "RC_COEF"), 321)
  expect_equal(manual_num(res, "RC_GOF"), 321)
  expect_equal(manual_num(res, "RC_SEL"), 321)
  expect_equal(manual_num(res, "RC_CP"), 321)
  expect_equal(manual_num(res, "RC_CVP"), 321)
  expect_equal(manual_num(res, "RC_BICP"), 321)
  expect_equal(manual_num(res, "RC_REPLAY"), 321)
  expect_equal(manual_tag(res, "INFO_NAMES"), "mylasso1 mylasso1sel")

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

test_that("estimates use restores postestimation regression state for dsregress", {
  code <- '
use breathe.dta, clear
do no2
dsregress react no2_class i.grade, controls($cc)
display "ORIG_B=" %12.7f _b[no2_class]
estimates save myds, replace
estimates clear
estimates use myds
display "USE_CMD=" e(cmd)
display "USE_B=" %12.7f _b[no2_class]
contrast grade
test no2_class = 0
lincom no2_class * 2
nlcom _b[no2_class]^2
estat vce
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_tag(res, "USE_CMD"), "dsregress")
  expect_manual_num_approx(res, "USE_B", manual_num(res, "ORIG_B"), tol = 1e-6)
})
