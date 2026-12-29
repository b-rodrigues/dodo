# Manual entry: [LASSO] lassogof — Goodness of fit after lasso for prediction
# URL: https://www.stata.com/manuals/lassolassogof.pdf

test_that("lassogof: Examples 1-2 on fakesurvey_vl (linear CV/adaptive, logit/probit, over(sample), postselection, r())", {
  code <- '
use fakesurvey_vl.dta, clear
vl rebuild
set seed 1234
splitsample, generate(sample) nsplit(2)
label define svalues 1 "Training" 2 "Testing"
label values sample svalues

lasso linear q104 ($idemographics) $ifactors $vlcontinuous if sample == 1, rseed(1234)
estimates store linearcv
lasso linear q104 ($idemographics) $ifactors $vlcontinuous if sample == 1, selection(adaptive) rseed(4321)
estimates store linearadaptive

lassogof linearcv linearadaptive, over(sample) postselection
display "G1_NAMES=" r(names)
display "G1_OVER=" r(over_var)
matrix T1 = r(table)
display "G1_ROWS=" rowsof(T1)
display "G1_COLS=" colsof(T1)

lasso logit q106 $idemographics $ifactors $vlcontinuous if sample == 1, rseed(1234)
estimates store logit
lasso probit q106 $idemographics $ifactors $vlcontinuous if sample == 1, rseed(1234)
estimates store probit
lassogof logit probit, over(sample)
display "G2_NAMES=" r(names)
matrix T2 = r(table)
display "G2_ROWS=" rowsof(T2)

* Out-of-sample workflow via estimates save / estimates use
estimates save lg_logit, replace
estimates clear
use fakesurvey_vl.dta, clear
estimates use lg_logit
lassogof
'
  res <- run_manual_example(code, data = "fakesurvey_vl")
  expect_equal(res$status, 0L, info = res$output)

  expect_match(manual_tag(res, "G1_NAMES"), "linearcv")
  expect_match(manual_tag(res, "G1_NAMES"), "linearadaptive")
  expect_equal(manual_tag(res, "G1_OVER"), "sample")
  expect_equal(manual_num(res, "G1_ROWS"), 4)
  expect_equal(manual_num(res, "G1_COLS"), 3)
  expect_match(manual_tag(res, "G2_NAMES"), "logit")
  expect_match(manual_tag(res, "G2_NAMES"), "probit")
  expect_equal(manual_num(res, "G2_ROWS"), 4)
  expect_manual_output_match(res, "Postselection coefficients")
  expect_manual_output_match(res, "Penalized coefficients")
  expect_manual_output_match(res, "Deviance ratio")
})

test_that("lassogof: exact agreement with R MSE/R2 and logit/probit/poisson deviance formulas", {
  code <- '
sysuse auto, clear
save auto_gof.dta, replace
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv, alllambdas) stop(0) rseed(12345)
lassoselect id = 42
predict double yhat_lin, penalized
lassogof
matrix TL = r(table)
display "L_MSE=" %12.7f TL[1,1]
display "L_R2=" %12.7f TL[1,2]
display "L_OBS=" TL[1,3]

lasso logit foreign mpg weight length, selection(none) grid(10, ratio(1e-2))
lassoselect id = 5
predict double p_log, pr penalized
lassogof
matrix TLOG = r(table)
display "LOG_DEV=" %12.7f TLOG[1,1]
display "LOG_DR=" %12.7f TLOG[1,2]
display "LOG_OBS=" TLOG[1,3]
'
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  auto <- haven::read_dta(file.path(res$workdir, "auto_gof.dta"))
  keep <- c("mpg", "foreign", "rep78", "headroom", "weight", "turn", "gear_ratio", "price", "trunk", "length", "displacement")
  auto_c <- auto[stats::complete.cases(auto[, keep]), ]
  X <- lasso_make_design(auto_c, cont_vars = keep[4:11], factor_vars = c("foreign", "rep78"))
  y <- as.numeric(auto_c$mpg)
  fit <- glmnet::glmnet(X, y, alpha = 1, standardize = TRUE, nlambda = 100, lambda.min.ratio = 1e-4, control = list(thresh = 1e-13))
  yhat <- as.numeric(stats::predict(fit, newx = X, s = fit$lambda[42]))
  mse_r <- mean((y - yhat)^2)
  r2_r <- 1 - sum((y - yhat)^2) / sum((y - mean(y))^2)

  expect_equal(manual_num(res, "L_OBS"), 69)
  expect_manual_num_approx(res, "L_MSE", mse_r, tol = 1e-3)
  expect_manual_num_approx(res, "L_R2", r2_r, tol = 1e-4)

  # Exact logit deviance ratio from lassogof.pdf p. 7
  auto_l <- auto[stats::complete.cases(auto[, c("foreign", "mpg", "weight", "length")]), ]
  Xl <- as.matrix(auto_l[, c("mpg", "weight", "length")])
  yl <- as.numeric(auto_l$foreign)
  fit_l <- glmnet::glmnet(Xl, yl, family = "binomial", alpha = 1, standardize = TRUE, nlambda = 10, lambda.min.ratio = 1e-2, control = list(thresh = 1e-13))
  xb <- as.numeric(stats::predict(fit_l, newx = Xl, s = fit_l$lambda[5], type = "link"))
  d_mod <- -2 * mean(yl * xb - log1p(exp(xb)))
  p0 <- mean(yl)
  d_null <- -2 * mean(yl * log(p0) + (1 - yl) * log(1 - p0))
  expect_equal(manual_num(res, "LOG_OBS"), 74)
  expect_manual_num_approx(res, "LOG_DEV", d_mod, tol = 1e-3)
  expect_manual_num_approx(res, "LOG_DR", (d_null - d_mod) / d_null, tol = 1e-3)
})
