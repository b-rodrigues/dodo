# Manual entry: [LASSO] lasso inference postestimation — Postestimation tools for lasso inferential models
# URL: https://www.stata.com/manuals/lassolassoinferencepostestimation.pdf

test_that("lasso inference postestimation: predict, predictnl, contrast, lincom, nlcom, test, testnl, estat vce/summarize", {
  code <- '
use breathe.dta, clear
do no2
vl create fc7 = fc - (grade)
vl create cc7 = cc + (no2_class)
xporegress react i.grade, controls($cc7 i.($fc7)) baselevels rseed(12345)

* predict defaults to xb (linear prediction of variables of interest without constant)
predict double xbh
summarize xbh, meanonly
display "XB_N=" r(N)
display "XB_MIN=" %12.7f r(min)
display "XB_MAX=" %12.7f r(max)

* Confirm predict equals _b[2.grade]*(grade==2) + _b[3.grade]*(grade==3)
gen double xb_chk = abs(xbh - (_b[2.grade]*(grade==2) + _b[3.grade]*(grade==3)))
summarize xb_chk, meanonly
display "XB_DIFF=" %12.10f r(max)

predictnl xbpnl = predict(), ci(lb ub)
count if !missing(xbpnl, lb, ub)
display "PNL_N=" r(N)

* Hypothesis tests and linear/nonlinear combinations
test 2.grade = 3.grade
display "TEST_CHI2=" %12.7f r(chi2)
display "TEST_P=" %12.7f r(p)

testnl _b[2.grade] / _b[3.grade] = 1
display "TESTNL_CHI2=" %12.7f r(chi2)

lincom 3.grade - 2.grade
display "LIN_EST=" %12.7f r(estimate)
display "LIN_SE=" %12.7f r(se)

nlcom _b[3.grade] / _b[2.grade]
matrix NL_B = r(b)
display "NL_EST=" %12.7f NL_B[1,1]

contrast ar.grade
estat vce
estat summarize
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "XB_N"), 1089)
  expect_lt(manual_num(res, "XB_DIFF"), 1e-8)
  expect_equal(manual_num(res, "PNL_N"), 1089)
  expect_gt(manual_num(res, "TEST_CHI2"), 0)
  expect_true(manual_num(res, "TEST_P") >= 0 && manual_num(res, "TEST_P") <= 1)
  expect_gt(manual_num(res, "TESTNL_CHI2"), 0)
  expect_true(is.finite(manual_num(res, "LIN_EST")))
  expect_gt(manual_num(res, "LIN_SE"), 0)
  expect_true(is.finite(manual_num(res, "NL_EST")))
  expect_manual_output_match(res, "Contrasts of marginal linear predictions")
  expect_manual_output_match(res, "Covariance matrix")
})
