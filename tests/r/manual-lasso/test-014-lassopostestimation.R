# Manual entry: [LASSO] lasso postestimation — Postestimation tools for lasso for prediction
# URL: https://www.stata.com/manuals/lassolassopostestimation.pdf

test_that("lasso postestimation: predict options for linear, logit, probit, poisson, and cox", {
  code <- '
sysuse auto, clear
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, rseed(12345)
predict double y_pen, penalized
predict double y_post, postselection
predict double y_xb, xb penalized
display "LIN_DIFF=" %12.8f abs(y_pen[1] - y_xb[1])
count if !missing(y_pen, y_post)
display "LIN_CNT=" r(N)

* Confirm postselection != penalized on shrunk linear model
gen double dpp = abs(y_pen - y_post)
summarize dpp, meanonly
display "LIN_MAXDIFF=" %12.7f r(max)

* Logit predictions: pr and xb, penalized and postselection
lasso logit foreign price mpg weight length turn displacement, rseed(12345)
predict double p_pen, pr penalized
predict double xb_log, xb penalized
gen double chk_log = abs(p_pen - invlogit(xb_log))
summarize chk_log, meanonly
display "LOG_CHK=" %12.10f r(max)

* Probit predictions: pr and xb
lasso probit foreign price mpg weight length turn displacement, rseed(12345)
predict double p_prob, pr penalized
predict double xb_prob, xb penalized
gen double chk_prob = abs(p_prob - normal(xb_prob))
summarize chk_prob, meanonly
display "PROB_CHK=" %12.10f r(max)

* Poisson predictions: n, ir, xb, and nooffset
gen long cnt = round(mpg)
gen double expv = 2.0
lasso poisson cnt price weight length turn displacement i.foreign, exposure(expv) rseed(12345)
predict double n_hat, n penalized
predict double ir_hat, ir penalized
predict double xb_no, xb nooffset penalized
gen double chk_ir = abs(ir_hat - exp(xb_no))
gen double chk_n = abs(n_hat - 2.0 * ir_hat)
summarize chk_ir, meanonly
display "POI_IR_CHK=" %12.10f r(max)
summarize chk_n, meanonly
display "POI_N_CHK=" %12.10f r(max)

* Cox predictions: hr, xb, basesurv, basechazard, basehc
use lungcancer.dta, clear
stset t, failure(died)
lasso cox histfeature1-histfeature30, rseed(12345)
predict double hr_hat, hr penalized
predict double xb_cox, xb penalized
predict double bs, basesurv penalized
predict double bch, basechazard penalized
predict double bhc, basehc penalized
gen double chk_hr = abs(hr_hat - exp(xb_cox))
summarize chk_hr, meanonly
display "COX_HR_CHK=" %12.10f r(max)
summarize bs, meanonly
display "COX_BS_MIN=" %12.7f r(min)
display "COX_BS_MAX=" %12.7f r(max)
summarize bch, meanonly
display "COX_BCH_MIN=" %12.7f r(min)
'
  res <- run_manual_example(code, data = "lungcancer")
  expect_equal(res$status, 0L, info = res$output)

  expect_lt(manual_num(res, "LIN_DIFF"), 1e-8)
  expect_equal(manual_num(res, "LIN_CNT"), 69)
  expect_gt(manual_num(res, "LIN_MAXDIFF"), 1e-4)
  expect_lt(manual_num(res, "LOG_CHK"), 1e-7)
  expect_lt(manual_num(res, "PROB_CHK"), 1e-7)
  expect_lt(manual_num(res, "POI_IR_CHK"), 1e-7)
  expect_lt(manual_num(res, "POI_N_CHK"), 1e-7)
  expect_lt(manual_num(res, "COX_HR_CHK"), 1e-7)
  expect_true(manual_num(res, "COX_BS_MIN") >= 0 && manual_num(res, "COX_BS_MAX") <= 1.00001)
  expect_gte(manual_num(res, "COX_BCH_MIN"), 0)
})
