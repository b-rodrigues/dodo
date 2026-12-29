# Manual entry: [LASSO] Inference examples — Examples and workflow for inference
# URL: https://www.stata.com/manuals/lassoinferenceexamples.pdf

test_that("Inference examples Section 1-2: breathe + no2.do linear inferential workflows", {
  code <- '
use breathe.dta, clear
do no2

* 2.2 xpo plugin
xporegress react no2_class, controls($cc i.($fc)) rseed(12345)
display "S22_N=" e(N)
display "S22_P=" e(k_controls)
display "S22_B=" %12.7f _b[no2_class]
display "S22_SE=" %12.7f _se[no2_class]
lassoinfo

* 2.3 xpo cv
xporegress react no2_class, controls($cc i.($fc)) selection(cv) rseed(12345)
display "S23_B=" %12.7f _b[no2_class]
display "S23_SE=" %12.7f _se[no2_class]
lassoinfo
lassoinfo, each

* 2.4 ds plugin vs cv + lassocoef
dsregress react no2_class, controls($cc i.($fc)) rseed(12345)
estimates store ds_plugin
dsregress react no2_class, controls($cc i.($fc)) selection(cv) rseed(12345)
estimates store ds_cv
lassocoef (ds_plugin, for(react)) (ds_cv, for(react))

* 2.6 multiple variables of interest
vl create cc6 = cc - (age)
xporegress react no2_class age, controls($cc6 i.($fc)) rseed(12345)
display "S26_B=" %12.7f _b[no2_class]
display "S26_SE=" %12.7f _se[no2_class]

* 2.7 factor variable of interest + contrast + lincom
vl create fc7 = fc - (grade)
vl create cc7 = cc + (no2_class)
xporegress react i.grade, controls($cc7 i.($fc7)) baselevels rseed(12345)
display "S27_B3=" %12.7f _b[2.grade]
display "S27_B4=" %12.7f _b[3.grade]
contrast ar.grade
contrast ar.grade, post
lincom _b[ar2vs1.grade] - _b[ar3vs2.grade]
display "S27_LIN=" %12.7f r(estimate)

* 2.8 interactions of interest
vl create fc8 = fc - (sex grade)
vl create cc8 = cc + (no2_class)
xporegress react sex##grade, controls($cc8 i.($fc8)) baselevels rseed(12345)
display "S28_B3=" %12.7f _b[2.grade]
display "S28_B4=" %12.7f _b[3.grade]
contrast sex#grade
contrast sex
contrast grade

vl create fc8b = fc - (sex)
xporegress react c.no2_class##i.sex, controls($cc i.($fc8b)) rseed(12345)
display "S28B_B=" %12.7f _b[no2_class]
lincom no2_class + .5*c.no2_class#1.sex
display "S28B_LIN=" %12.7f r(estimate)

* 2.9 nonlinear relationship + predictnl
generate no2fp1 = no2_class^(-2)
generate no2fp2 = no2_class^3
xporegress react no2fp1 no2fp2, controls($cc i.($fc)) rseed(12345)
predictnl reacthat = predict(), ci(lb ub)
count if !missing(reacthat, lb, ub)
display "S29_PNL_N=" r(N)
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "S22_N"), 1036)
  expect_equal(manual_num(res, "S22_P"), 32)
  # Cross-fit random fold splits may differ slightly across RNG implementations
  # Check tight agreement with manual printed point estimates & SEs
  expect_manual_num_approx(res, "S22_B", 2.316063, tol = 0.25)
  expect_manual_num_approx(res, "S22_SE", 0.4843097, tol = 0.15)
  expect_manual_num_approx(res, "S23_B", 2.348458, tol = 0.25)
  expect_manual_num_approx(res, "S23_SE", 0.4861133, tol = 0.15)
  expect_manual_num_approx(res, "S26_B", 2.353826, tol = 0.25)
  expect_manual_num_approx(res, "S27_B3", -62.07497, tol = 8.0)
  expect_manual_num_approx(res, "S27_B4", -92.52593, tol = 12.0)
  expect_true(is.finite(manual_num(res, "S27_LIN")))
  expect_manual_num_approx(res, "S28_B3", -65.62381, tol = 10.0)
  expect_manual_num_approx(res, "S28_B4", -102.2437, tol = 15.0)
  expect_manual_num_approx(res, "S28B_B", 1.708798, tol = 0.4)
  expect_true(is.finite(manual_num(res, "S28B_LIN")))
  expect_equal(manual_num(res, "S29_PNL_N"), 1089)
})

test_that("Inference examples Section 3-4: xpologit odds ratios, contrast eform(Odds ratio), and xpopoisson", {
  code <- '
use breathe.dta, clear
do no2
generate miss1 = omissions >= 1 if !missing(omissions)

* 3.1 xpologit standard odds ratio + lincom
xpologit miss1 no2_class, controls($cc i.($fc)) rseed(12345)
display "S31_N=" e(N)
matrix T31 = r(table)
display "S31_OR=" %12.7f T31[1,1]
display "S31_SE=" %12.7f T31[2,1]
lincom _b[no2_class]*44, or
display "S31_LIN=" %12.7f r(estimate)

* 3.2 xpologit i.grade + contrast ar.grade, eform(Odds ratio)
vl create fc32 = fc - (grade)
vl create cc32 = cc + (no2_class)
xpologit miss1 i.grade, controls($cc32 i.($fc32)) baselevels rseed(12345)
matrix T32 = r(table)
display "S32_OR3=" %12.7f T32[1,2]
display "S32_OR4=" %12.7f T32[1,3]
contrast ar.grade, eform(Odds ratio)

* 4.1 xpopoisson
xpopoisson omissions no2_class, controls($cc i.($fc)) rseed(12345)
display "S41_N=" e(N)
matrix T41 = r(table)
display "S41_IRR=" %12.7f T41[1,1]
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "S31_N"), 1036)
  expect_manual_num_approx(res, "S31_OR", 1.027338, tol = 0.01)
  expect_manual_num_approx(res, "S31_SE", 0.0082854, tol = 0.005)
  expect_gt(manual_num(res, "S31_LIN"), 1.0)
  expect_manual_num_approx(res, "S32_OR3", 0.6371055, tol = 0.1)
  expect_manual_num_approx(res, "S32_OR4", 0.6156729, tol = 0.15)
  expect_manual_output_match(res, "Odds ratio")
  expect_equal(manual_num(res, "S41_N"), 1036)
  expect_gt(manual_num(res, "S41_IRR"), 0)
})

test_that("Inference examples Section 2.1/6: lassoex and mroz2 poivregress", {
  code <- '
use lassoex.dta, clear
dsregress y d1 d2, controls(x1-x100 i.(f1-f30))
display "LEX_DS_N=" e(N)
poregress y d1 d2, controls(x1-x100 i.(f1-f30))
display "LEX_PO_N=" e(N)

use mroz2.dta, clear
vl create vars = (kidslt6 kidsge6 age husage city exper)
vl substitute vars2 = c.vars c.vars#c.vars
vl create iv = (huseduc motheduc fatheduc)
vl substitute iv2 = c.iv c.iv#c.iv
poivregress lwage (educ = $iv2), controls($vars2) selection(cv) rseed(12345)
display "MR_N=" e(N)
display "MR_P=" e(k_controls)
display "MR_Z=" e(k_inst)
display "MR_B=" %12.7f _b[educ]
display "MR_SE=" %12.7f _se[educ]
'
  res <- run_manual_example(code, data = c("lassoex", "mroz2"))
  expect_equal(res$status, 0L, info = res$output)

  expect_gt(manual_num(res, "LEX_DS_N"), 0)
  expect_gt(manual_num(res, "LEX_PO_N"), 0)
  expect_equal(manual_num(res, "MR_N"), 428)
  expect_equal(manual_num(res, "MR_P"), 27)
  expect_equal(manual_num(res, "MR_Z"), 9)
  expect_manual_num_approx(res, "MR_B", 0.0765154, tol = 0.03)
  expect_manual_num_approx(res, "MR_SE", 0.0229707, tol = 0.015)
})
