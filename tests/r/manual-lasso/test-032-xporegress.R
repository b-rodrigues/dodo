# Manual entry: [LASSO] xporegress — Cross-fit partialing-out lasso linear regression
# URL: https://www.stata.com/manuals/lassoxporegress.pdf

test_that("xporegress: breathe manual workflow, semi, xfolds(), resample(), technique(dml2|dml1), vce(), stored e()", {
  code <- '
use breathe.dta, clear
do no2
xporegress react no2_class, controls($cc i.($fc)) rseed(12345)
display "CMD=" e(cmd)
display "MODEL=" e(model)
display "N=" e(N)
display "P=" e(k_controls)
display "KF=" e(n_xfolds)
display "NR=" e(n_resample)
display "VCE=" e(vce)
display "B=" %12.7f _b[no2_class]
display "SE=" %12.7f _se[no2_class]

xporegress react no2_class, controls($cc i.($fc)) semi rseed(12345)
display "SEMI_B=" %12.7f _b[no2_class]
display "SEMI_SE=" %12.7f _se[no2_class]

xporegress react no2_class, controls($cc i.($fc)) xfolds(3) technique(dml1) rseed(12345)
display "DML1_KF=" e(n_xfolds)
display "DML1_B=" %12.7f _b[no2_class]
display "DML1_SE=" %12.7f _se[no2_class]

xporegress react no2_class, controls($cc i.($fc)) xfolds(3) resample(2) rseed(12345)
display "RES_NR=" e(n_resample)
display "RES_B=" %12.7f _b[no2_class]
display "RES_SE=" %12.7f _se[no2_class]

xporegress react no2_class, controls($cc i.($fc)) xfolds(3) vce(cluster grade) rseed(12345)
display "CL_NCL=" e(N_clust)
display "CL_SE=" %12.7f _se[no2_class]
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "CMD"), "xporegress")
  expect_equal(manual_tag(res, "MODEL"), "linear")
  expect_equal(manual_num(res, "N"), 1036)
  expect_equal(manual_num(res, "P"), 32)
  expect_equal(manual_num(res, "KF"), 10)
  expect_equal(manual_num(res, "NR"), 1)
  expect_equal(manual_tag(res, "VCE"), "robust")
  expect_manual_num_approx(res, "B", 2.316063, tol = 0.25)
  expect_manual_num_approx(res, "SE", 0.4843097, tol = 0.15)
  expect_true(manual_num(res, "SEMI_B") > 1.5 && manual_num(res, "SEMI_B") < 3.5)
  expect_gt(manual_num(res, "SEMI_SE"), 0)
  expect_equal(manual_num(res, "DML1_KF"), 3)
  expect_true(manual_num(res, "DML1_B") > 1.5 && manual_num(res, "DML1_B") < 3.5)
  expect_gt(manual_num(res, "DML1_SE"), 0)
  expect_equal(manual_num(res, "RES_NR"), 2)
  expect_true(manual_num(res, "RES_B") > 1.5 && manual_num(res, "RES_B") < 3.5)
  expect_gt(manual_num(res, "RES_SE"), 0)
  expect_gt(manual_num(res, "CL_NCL"), 1)
  expect_gt(manual_num(res, "CL_SE"), 0)
})
