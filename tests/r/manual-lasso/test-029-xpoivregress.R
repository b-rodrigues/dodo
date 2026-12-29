# Manual entry: [LASSO] xpoivregress — Cross-fit partialing-out lasso IV regression
# URL: https://www.stata.com/manuals/lassoxpoivregress.pdf

test_that("xpoivregress: mroz2 manual workflow, xfolds(), resample(), technique(dml2|dml1), vce(), stored e()", {
  code <- '
use mroz2.dta, clear
vl create vars = (kidslt6 kidsge6 age husage city exper)
vl substitute vars2 = c.vars c.vars#c.vars
vl create iv = (huseduc motheduc fatheduc)
vl substitute iv2 = c.iv c.iv#c.iv
xpoivregress lwage (educ = $iv2), controls($vars2) xfolds(3) rseed(12345)
display "CMD=" e(cmd)
display "N=" e(N)
display "P=" e(k_controls)
display "Z=" e(k_inst)
display "KF=" e(n_xfolds)
display "NR=" e(n_resample)
display "ENDO=" e(endog)
display "B=" %12.7f _b[educ]
display "SE=" %12.7f _se[educ]
lassoinfo
lassoinfo, each

xpoivregress lwage (educ = $iv2), controls($vars2) xfolds(3) technique(dml1) rseed(12345)
display "DML1_B=" %12.7f _b[educ]
display "DML1_SE=" %12.7f _se[educ]

xpoivregress lwage (educ = $iv2), controls($vars2) xfolds(3) resample(2) rseed(12345)
display "RES_NR=" e(n_resample)
display "RES_B=" %12.7f _b[educ]

xpoivregress lwage (educ = $iv2), controls($vars2) xfolds(3) vce(cluster city) rseed(12345)
display "CL_NCL=" e(N_clust)
'
  res <- run_manual_example(code, data = "mroz2")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "CMD"), "xpoivregress")
  expect_equal(manual_num(res, "N"), 428)
  expect_equal(manual_num(res, "P"), 27)
  expect_equal(manual_num(res, "Z"), 9)
  expect_equal(manual_num(res, "KF"), 3)
  expect_equal(manual_num(res, "NR"), 1)
  expect_equal(manual_tag(res, "ENDO"), "educ")
  expect_true(is.finite(manual_num(res, "B")) && manual_num(res, "B") > 0 && manual_num(res, "B") < 0.3)
  expect_gt(manual_num(res, "SE"), 0)
  expect_manual_output_match(res, "pred\\(educ\\)")
  expect_true(is.finite(manual_num(res, "DML1_B")))
  expect_gt(manual_num(res, "DML1_SE"), 0)
  expect_equal(manual_num(res, "RES_NR"), 2)
  expect_true(is.finite(manual_num(res, "RES_B")))
  expect_equal(manual_num(res, "CL_NCL"), 2)
})
