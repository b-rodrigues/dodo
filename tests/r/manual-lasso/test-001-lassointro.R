# Manual entry: [LASSO] Lasso intro — Introduction to lasso
# URL: https://www.stata.com/manuals/lassolassointro.pdf

test_that("Lasso intro: prediction workflows across linear, logit, probit, poisson, cox, and dsregress", {
  # Manual outlines lasso linear/logit/probit/poisson/cox, predict newvarname, and dsregress
  # Using sysuse auto for fast smoke coverage plus real lungcancer for Cox.
  code <- '
sysuse auto, clear
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, rseed(12345)
display "LIN_N=" e(N)
display "LIN_P=" e(k_allvars)
display "LIN_CMD=" e(cmd)
display "LIN_MODEL=" e(model)
display "LIN_LMAX=" %12.7f e(lambda_gmax)
predict double yhat_lin, penalized
count if !missing(yhat_lin)
display "LIN_PRED_N=" r(N)

lasso logit foreign price mpg weight length turn displacement, rseed(12345)
display "LOG_CMD=" e(cmd)
display "LOG_MODEL=" e(model)
display "LOG_N=" e(N)
predict double phat, pr penalized
summarize phat, meanonly
display "LOG_PMIN=" %12.7f r(min)
display "LOG_PMAX=" %12.7f r(max)

lasso probit foreign price mpg weight length turn displacement, rseed(12345)
display "PROB_MODEL=" e(model)
display "PROB_N=" e(N)

gen long cnt = round(mpg)
lasso poisson cnt price weight length turn displacement i.foreign, rseed(12345)
display "POI_MODEL=" e(model)
display "POI_N=" e(N)
predict double nhat, n penalized
summarize nhat, meanonly
display "POI_NMIN=" %12.7f r(min)

use lungcancer.dta, clear
stset t, failure(died)
lasso cox histfeature1-histfeature50, rseed(12345)
display "COX_MODEL=" e(model)
display "COX_N=" e(N)
display "COX_P=" e(k_allvars)

sysuse auto, clear
lasso linear mpg (weight length) i.foreign i.rep78 headroom turn gear_ratio price trunk displacement, rseed(12345)
display "ALWAYS_N=" e(N)
display "ALWAYS_K=" e(k_alwaysvars)
dsregress mpg weight, controls(i.foreign i.rep78 headroom turn gear_ratio price trunk length displacement)
display "DS_CMD=" e(cmd)
display "DS_N=" e(N)
display "DS_B_WT=" %12.7f _b[weight]
display "DS_SE_WT=" %12.7f _se[weight]
'
  res <- run_manual_example(code, data = "lungcancer")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "LIN_CMD"), "lasso")
  expect_equal(manual_tag(res, "LIN_MODEL"), "linear")
  expect_equal(manual_num(res, "LIN_N"), 69)
  expect_equal(manual_num(res, "LIN_P"), 15)
  expect_manual_num_approx(res, "LIN_LMAX", 4.69114, tol = 1e-4)
  expect_equal(manual_num(res, "LIN_PRED_N"), 69)

  expect_equal(manual_tag(res, "LOG_CMD"), "lasso")
  expect_equal(manual_tag(res, "LOG_MODEL"), "logit")
  expect_equal(manual_num(res, "LOG_N"), 74)
  expect_true(manual_num(res, "LOG_PMIN") >= 0 && manual_num(res, "LOG_PMAX") <= 1)

  expect_equal(manual_tag(res, "PROB_MODEL"), "probit")
  expect_equal(manual_num(res, "PROB_N"), 74)

  expect_equal(manual_tag(res, "POI_MODEL"), "poisson")
  expect_equal(manual_num(res, "POI_N"), 74)
  expect_gt(manual_num(res, "POI_NMIN"), 0)

  expect_equal(manual_tag(res, "COX_MODEL"), "cox")
  expect_equal(manual_num(res, "COX_N"), 250)
  expect_equal(manual_num(res, "COX_P"), 50)

  expect_equal(manual_num(res, "ALWAYS_N"), 69)
  expect_equal(manual_num(res, "ALWAYS_K"), 2)

  expect_equal(manual_tag(res, "DS_CMD"), "dsregress")
  expect_equal(manual_num(res, "DS_N"), 69)
  expect_true(is.finite(manual_num(res, "DS_B_WT")))
  expect_gt(manual_num(res, "DS_SE_WT"), 0)
})
