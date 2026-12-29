# Manual entry: [LASSO] lasso examples — Examples of lasso for prediction
# URL: https://www.stata.com/manuals/lassolassoexamples.pdf

test_that("lasso examples: fakesurvey vl setup, linear CV/adaptive/20-fold/BIC, logit, probit, poisson", {
  code <- '
use fakesurvey.dta, clear
set maxvar 10000
vl set, dummy
vl move (q1 q100) vldummy
vl create demographics = (gender q3-q12)
vl create factors = vlcategorical + vldummy
vl modify factors = factors - demographics
vl substitute idemographics = i.demographics
vl substitute ifactors = i.factors

use fakesurvey_vl.dta, clear
vl rebuild
set seed 1234
splitsample, generate(sample) nsplit(2)
label define svalues 1 "Training" 2 "Testing"
label values sample svalues

lasso linear q104 ($idemographics) $ifactors $vlcontinuous if sample == 1, rseed(1234)
display "CV_N=" e(N)
display "CV_P=" e(k_allvars)
display "CV_L1=" %12.7f e(lambda_gmax)
estimates store linearcv

lasso linear q104 ($idemographics) $ifactors $vlcontinuous if sample == 1, selection(adaptive) rseed(4321)
display "AD_N=" e(N)
display "AD_STEPS=" e(n_steps)
estimates store linearadaptive

lasso linear q104 ($idemographics) $ifactors $vlcontinuous if sample == 1, selection(cv, folds(20)) rseed(1234)
display "CV20_KF=" e(n_folds)
estimates store linearcv20

lasso linear q104 ($idemographics) $ifactors $vlcontinuous if sample == 1, selection(bic)
display "BIC_N=" e(N)
display "BIC_SEL=" %12.7f e(lambda_sel)
estimates store linearbic

lassogof linearcv linearadaptive linearcv20 linearbic, over(sample) postselection

lasso logit q106 $idemographics $ifactors $vlcontinuous if sample == 1, rseed(1234)
display "LOG_N=" e(N)
display "LOG_L1=" %12.7f e(lambda_gmax)
estimates store logit

lasso probit q106 $idemographics $ifactors $vlcontinuous if sample == 1, rseed(1234)
display "PROB_N=" e(N)
display "PROB_L1=" %12.7f e(lambda_gmax)
estimates store probit

lassogof logit probit, over(sample)

lasso poisson q107 $idemographics $ifactors $vlcontinuous if sample == 1, rseed(1234)
display "POI_N=" e(N)
display "POI_L1=" %12.7f e(lambda_gmax)
lassogof, over(sample)
'
  res <- run_manual_example(code, data = c("fakesurvey", "fakesurvey_vl"))
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "CV_P"), 277)
  expect_equal(manual_num(res, "AD_STEPS"), 2)
  expect_equal(manual_num(res, "CV20_KF"), 20)
  expect_true(is.finite(manual_num(res, "BIC_SEL")))
  expect_gt(manual_num(res, "CV_L1"), 0.5)
  expect_gt(manual_num(res, "LOG_L1"), 0.05)
  expect_gt(manual_num(res, "PROB_L1"), 0.1)
  expect_gt(manual_num(res, "POI_L1"), 0.2)
  expect_manual_output_match(res, "Postselection coefficients")
  expect_manual_output_match(res, "Deviance ratio")
})

test_that("lasso examples: lungcancer Cox survival workflow with out-of-sample prediction", {
  code <- '
use lungcancer.dta, clear
set seed 12345
splitsample, generate(sample) nsplit(2)
stset t, failure(died)
lasso cox histfeature* if sample == 1, rseed(12345671)
display "COX_N=" e(N)
display "COX_P=" e(k_allvars)
display "COX_L1=" %12.7f e(lambda_gmax)
predict double hr, hr penalized
count if !missing(hr)
display "COX_HR_N=" r(N)
lassogof, over(sample)
'
  res <- run_manual_example(code, data = "lungcancer")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "COX_P"), 500)
  expect_gt(manual_num(res, "COX_N"), 100)
  expect_gt(manual_num(res, "COX_L1"), 0.1)
  expect_equal(manual_num(res, "COX_HR_N"), 250)
})
