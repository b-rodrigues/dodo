# Manual entry: [LASSO] lassocoef — Display coefficients after lasso estimation results
# URL: https://www.stata.com/manuals/lassolassocoef.pdf

test_that("lassocoef: Example 1 (fakesurvey_vl lassocv, lassoadaptive, lassocv2, display/sort)", {
  code <- '
use fakesurvey_vl.dta, clear
vl rebuild
lasso linear q104 $idemographics $ifactors $vlcontinuous, rseed(1234)
display "E1_LMAX=" %12.7f e(lambda_gmax)
estimates store lassocv
lassocoef

lasso linear q104 $idemographics $ifactors $vlcontinuous, selection(adaptive) rseed(1234)
display "E1_AD_N=" e(N)
estimates store lassoadaptive

lassocoef lassocv lassoadaptive, display(coef, standardized) sort(coef, standardized) nofvlabel nolegend
matrix C1 = r(coef)
display "C1_ROWS=" rowsof(C1)
display "C1_COLS=" colsof(C1)

lasso linear q104 $ifactors $vlcontinuous, selection(cv) rseed(1234)
display "E1_CV2_N=" e(N)
display "E1_CV2_P=" e(k_allvars)
estimates store lassocv2

lassocoef lassocv lassocv2, display(u)
'
  res <- run_manual_example(code, data = "fakesurvey_vl")
  expect_equal(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "E1_LMAX", 0.9090511, tol = 1e-4)
  expect_equal(manual_num(res, "E1_AD_N"), 914)
  expect_equal(manual_num(res, "E1_CV2_N"), 916)
  expect_equal(manual_num(res, "E1_CV2_P"), 269)
  expect_equal(manual_num(res, "C1_COLS"), 2)
  expect_gt(manual_num(res, "C1_ROWS"), 10)
  expect_manual_output_match(res, "Legend:")
  expect_manual_output_match(res, "u - not selected for estimation")
  expect_manual_output_match(res, "0\\.gender\\s+x\\s+u")
})

test_that("lassocoef: Example 2 (mroz2 poivregress educ vs pred(educ)) & Example 3 (breathe xporegress)", {
  code <- '
use mroz2.dta, clear
vl create vars = (kidslt6 kidsge6 age husage city exper)
vl substitute vars2 = c.vars c.vars#c.vars
vl create iv = (huseduc motheduc fatheduc)
vl substitute iv2 = c.iv c.iv#c.iv
poivregress lwage (educ = $iv2), controls($vars2) selection(cv) rseed(12345)
estimates store poivregresscv
lassoinfo poivregresscv
lassocoef (poivregresscv, for(educ)) (poivregresscv, for(pred(educ))), display(coef, standardized) sort(coef, standardized) nolegend
matrix CP = r(coef)
display "CP_COLS=" colsof(CP)
display "CP_ROWS=" rowsof(CP)

use breathe.dta, clear
vl set
vl move (siblings_old siblings_young) vlcontinuous
vl create mycontinuous = vlcontinuous - (react no2_class)
vl substitute mycontrols = i.vlcategorical mycontinuous
xporegress react no2_class, controls($mycontrols) xfolds(3) resample(2) selection(cv) rseed(12345)
estimates store xpocv
lassocoef (xpocv, for(react) resample(1) xfold(1)) ///
          (xpocv, for(react) resample(1) xfold(2)) ///
          (xpocv, for(react) resample(1) xfold(3)) ///
          (xpocv, for(react) resample(2) xfold(1)) ///
          (xpocv, for(react) resample(2) xfold(2)) ///
          (xpocv, for(react) resample(2) xfold(3)), sort(coef, standardized)
matrix CX = r(coef)
display "CX_COLS=" colsof(CX)
display "CX_ROWS=" rowsof(CX)
'
  res <- run_manual_example(code, data = c("mroz2", "breathe"))
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "CP_COLS"), 2)
  expect_gt(manual_num(res, "CP_ROWS"), 5)
  expect_manual_output_match(res, "pred\\(educ\\)")
  expect_equal(manual_num(res, "CX_COLS"), 6)
  expect_gt(manual_num(res, "CX_ROWS"), 5)
})
