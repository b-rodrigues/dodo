# Manual entry: [LASSO] xpologit — Cross-fit partialing-out lasso logistic regression
# URL: https://www.stata.com/manuals/lassoxpologit.pdf

test_that("xpologit: or/coef, xfolds(), resample(), technique(dml2|dml1), vce(cluster), stored e()", {
  code <- '
use breathe.dta, clear
do no2
gen byte miss1 = (omissions >= 1) if !missing(omissions)
xpologit miss1 no2_class, controls($cc i.($fc)) rseed(12345)
display "CMD=" e(cmd)
display "MODEL=" e(model)
display "N=" e(N)
display "P=" e(k_controls)
display "KF=" e(n_xfolds)
display "NR=" e(n_resample)
display "B_COEF=" %12.7f _b[no2_class]
matrix T = r(table)
display "RT_OR=" %12.7f T[1,1]
display "RT_SE=" %12.7f T[2,1]

xpologit, coef
matrix TC = r(table)
display "RT_COEF=" %12.7f TC[1,1]

xpologit miss1 no2_class, controls($cc i.($fc)) xfolds(3) technique(dml1) rseed(12345)
display "DML1_KF=" e(n_xfolds)
display "DML1_B=" %12.7f _b[no2_class]

xpologit miss1 no2_class, controls($cc i.($fc)) xfolds(3) resample(2) rseed(12345)
display "RES_NR=" e(n_resample)
display "RES_B=" %12.7f _b[no2_class]

xpologit miss1 no2_class, controls($cc i.($fc)) xfolds(3) vce(cluster grade) rseed(12345)
display "CL_NCL=" e(N_clust)
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "CMD"), "xpologit")
  expect_equal(manual_tag(res, "MODEL"), "logit")
  expect_equal(manual_num(res, "N"), 1036)
  expect_equal(manual_num(res, "P"), 32)
  expect_equal(manual_num(res, "KF"), 10)
  expect_equal(manual_num(res, "NR"), 1)
  expect_manual_output_match(res, "Odds ratio")
  expect_manual_num_approx(res, "RT_OR", 1.027338, tol = 0.01)
  expect_manual_num_approx(res, "RT_SE", 0.0082854, tol = 0.005)
  expect_manual_num_approx(res, "RT_COEF", manual_num(res, "B_COEF"), tol = 1e-5)
  expect_equal(manual_num(res, "DML1_KF"), 3)
  expect_true(is.finite(manual_num(res, "DML1_B")))
  expect_equal(manual_num(res, "RES_NR"), 2)
  expect_true(is.finite(manual_num(res, "RES_B")))
  expect_gt(manual_num(res, "CL_NCL"), 1)
})
