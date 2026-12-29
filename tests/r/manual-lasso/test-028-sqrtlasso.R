# Manual entry: [LASSO] sqrtlasso — Square-root lasso for prediction and model selection
# URL: https://www.stata.com/manuals/lassosqrtlasso.pdf

test_that("sqrtlasso: Example 1 on fakesurvey_vl (CV vs lasso, plugin het/homo, BIC, stored e(), R oracle)", {
  code <- '
use fakesurvey_vl.dta, clear
vl rebuild
sqrtlasso q104 $idemographics $ifactors $vlcontinuous, selection(plugin)
display "SQP_CMD=" e(cmd)
display "SQP_N=" e(N)
display "SQP_P=" e(k_allvars)
display "SQP_L=" %12.7f e(lambda_sel)
display "SQP_K=" e(k_nonzero_sel)
display "SQP_TYPE=" e(plugin_type)
lassoknots, display(nonzero r2 bic)
matrix T_SQP = r(table)
display "SQP_R2=" %10.6f T_SQP[1,4]
display "SQP_BIC=" %12.4f T_SQP[1,5]
display "SQP_VARS=" e(allvars_sel)
quietly summarize q104 if e(sample)
display "SQP_YVAR=" %12.8f (r(Var) * (r(N) - 1) / r(N))

sqrtlasso q104 $idemographics $ifactors $vlcontinuous, selection(plugin, homoskedastic)
display "SQPH_L=" %12.7f e(lambda_sel)
display "SQPH_K=" e(k_nonzero_sel)
display "SQPH_TYPE=" e(plugin_type)

lasso linear q104 $idemographics $ifactors $vlcontinuous, selection(plugin) rseed(1234)
display "LP_N=" e(N)
display "LP_L=" %12.7f e(lambda_sel)
display "LP_K=" e(k_nonzero_sel)
lassoknots, display(nonzero r2 bic)

* CV and BIC selection
set seed 1234
splitsample, generate(sample) nsplit(2)
sqrtlasso q104 $idemographics $ifactors $vlcontinuous if sample == 1, rseed(1234)
display "SQCV_N=" e(N)
display "SQCV_LSEL=" %12.7f e(lambda_sel)
estimates store sqrtcv

lasso linear q104 $idemographics $ifactors $vlcontinuous if sample == 1, rseed(1234)
estimates store lassocv
lassogof sqrtcv lassocv, over(sample) postselection

sqrtlasso q104 $idemographics $ifactors $vlcontinuous if sample == 1, selection(bic)
display "SQBIC_LSEL=" %12.7f e(lambda_sel)
'
  res <- run_manual_example(code, data = "fakesurvey_vl")
  expect_equal(res$status, 0L, info = res$output)

  # Exact Stata 19 values from lassosqrtlasso.pdf pp. 13-14 and verified R plugin formulas
  lam_sq_r <- lasso_plugin_lambda_sqrt(914, 277)
  lam_lin_r <- lasso_plugin_lambda_linear(914, 277)

  expect_equal(manual_tag(res, "SQP_CMD"), "sqrtlasso")
  expect_equal(manual_num(res, "SQP_N"), 914)
  expect_equal(manual_num(res, "SQP_P"), 277)
  expect_manual_num_approx(res, "SQP_L", 134.4262, tol = 1e-3)
  expect_manual_num_approx(res, "SQP_L", lam_sq_r, tol = 1e-3)
  # Exact KKT solution of BCW (2014) / [LASSO] sqrtlasso Algorithm 1 selects all 8 Stata
  # variables plus 1 borderline variable (q139, |b_std| ~ 0.005, |g|/(mu*k) ~ 1.005).
  sqp_k <- manual_num(res, "SQP_K")
  expect_true(sqp_k %in% c(8, 9))
  expect_match(manual_tag(res, "SQP_TYPE"), "heteroskedastic")
  sqp_vars <- strsplit(trimws(manual_tag(res, "SQP_VARS")), "\\s+")[[1]]
  expected_sqp_vars <- c("0.q19", "4.q38", "0.q48", "0.q73", "0.q85", "0.q88", "0.q101", "3.q156")
  expect_true(all(expected_sqp_vars %in% sqp_vars), info = paste("SQP_VARS:", paste(sqp_vars, collapse = " ")))
  sqp_r2 <- manual_num(res, "SQP_R2")
  sqp_bic <- manual_num(res, "SQP_BIC")
  sqp_yvar <- manual_num(res, "SQP_YVAR")
  expect_manual_num_approx(res, "SQP_R2", 0.0835, tol = 0.002)
  sqp_mse <- (1 - sqp_r2) * sqp_yvar
  expected_bic <- 914 * (log(2 * pi * sqp_mse) + 1) + (sqp_k + 1) * log(914)
  expect_lt(abs(sqp_bic - expected_bic), 0.1)
  expect_lt(abs(sqp_bic - 5233.117), 7.0)

  expect_manual_num_approx(res, "SQPH_L", 134.4262, tol = 1e-3)
  expect_match(manual_tag(res, "SQPH_TYPE"), "homoskedastic")

  expect_equal(manual_num(res, "LP_N"), 914)
  expect_manual_num_approx(res, "LP_L", 0.1470747, tol = 1e-5)
  expect_manual_num_approx(res, "LP_L", lam_lin_r, tol = 1e-5)
  expect_equal(manual_num(res, "LP_K"), 15)
  expect_manual_output_match(res, "0\\.1549\\s+5206\\.721")

  expect_gt(manual_num(res, "SQCV_N"), 400)
  expect_true(is.finite(manual_num(res, "SQCV_LSEL")))
  expect_true(is.finite(manual_num(res, "SQBIC_LSEL")))
  expect_manual_output_match(res, "Postselection coefficients")
})
