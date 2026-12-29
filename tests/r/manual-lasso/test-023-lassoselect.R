# Manual entry: [LASSO] lassoselect — Select lambda after lasso
# URL: https://www.stata.com/manuals/lassolassoselect.pdf

test_that("lassoselect: Example 1 (lasso id=/lambda= & elasticnet alpha=) and Example 2 (dsregress reestimate)", {
  code <- '
use fakesurvey_vl.dta, clear
vl rebuild
lasso linear q104 $idemographics $ifactors $vlcontinuous, rseed(1234)
estimates store orig
lassoselect id = 15
display "S1_ID=" e(ID_sel)
display "S1_L=" %12.7f e(lambda_sel)
display "S1_K=" e(k_nonzero_sel)
display "S1_VARS=" r(varlist)

lassoselect lambda = 0.25
display "S2_L=" %12.7f e(lambda_sel)
display "S2_ID=" e(ID_sel)

* elasticnet alpha() + lambda() and id()
elasticnet linear q104 $idemographics $ifactors $vlcontinuous, alphas(.5 .75 1) rseed(1234)
lassoselect alpha = 0.75 lambda = 0.25
display "EN_ASEL=" %12.7f e(alpha_sel)
display "EN_LSEL=" %12.7f e(lambda_sel)
display "EN_ID=" e(ID_sel)
lassoselect id = 20
display "EN_ID2=" e(ID_sel)

* Example 2: dsregress sensitivity analysis with lassoselect + reestimate
vl modify factors = factors - (q41)
vl move (q22) vlother
vl rebuild
dsregress q104 i.q41 q22, controls(($idemographics) $ifactors $vlcontinuous) selection(cv) rseed(1234)
display "DS0_B41=" %12.7f _b[1.q41]
display "DS0_KSEL=" e(k_controls_sel)
lassoselect id = 10, for(q104)
dsregress, reestimate
display "DS1_B41=" %12.7f _b[1.q41]
display "DS1_KSEL=" e(k_controls_sel)
'
  res <- run_manual_example(code, data = "fakesurvey_vl")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "S1_ID"), 15)
  expect_gt(manual_num(res, "S1_K"), 0)
  expect_true(nchar(manual_tag(res, "S1_VARS")) > 0)
  expect_gt(manual_num(res, "S2_ID"), 0)
  expect_lt(abs(manual_num(res, "S2_L") - 0.25), 0.03)
  expect_manual_num_approx(res, "EN_ASEL", 0.75, tol = 1e-6)
  expect_lt(abs(manual_num(res, "EN_LSEL") - 0.25), 0.03)
  expect_gt(manual_num(res, "EN_ID"), 0)
  expect_equal(manual_num(res, "EN_ID2"), 20)
  expect_true(is.finite(manual_num(res, "DS0_B41")))
  expect_true(is.finite(manual_num(res, "DS1_B41")))
  expect_true(manual_num(res, "DS0_KSEL") != manual_num(res, "DS1_KSEL"))
})
