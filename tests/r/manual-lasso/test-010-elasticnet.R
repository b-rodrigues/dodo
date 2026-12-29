# Manual entry: [LASSO] elasticnet — Elastic net for prediction and model selection
# URL: https://www.stata.com/manuals/lassoelasticnet.pdf

test_that("elasticnet: Examples 1-4 on fakesurvey_vl and fakesurvey2_vl (alpha, crossgrid, ridge, lassogof)", {
  # Example 1: fakesurvey_vl alphas(0.5 0.75 1) crossgrid(augmented)
  code1 <- '
use fakesurvey_vl.dta, clear
vl rebuild
elasticnet linear q104 $idemographics $ifactors $vlcontinuous, alphas(.5 .75 1) rseed(1234)
display "E1_N=" e(N)
display "E1_P=" e(k_allvars)
display "E1_LMAX=" %12.7f e(lambda_gmax)
display "E1_ASEL=" %12.7f e(alpha_sel)
display "E1_LSEL=" %12.7f e(lambda_sel)
display "E1_KSEL=" e(k_nonzero_sel)
display "E1_CMD=" e(cmd)
'
  res1 <- run_manual_example(code1, data = "fakesurvey_vl")
  expect_equal(res1$status, 0L, info = res1$output)
  expect_equal(manual_tag(res1, "E1_CMD"), "elasticnet")
  expect_equal(manual_num(res1, "E1_N"), 914)
  expect_equal(manual_num(res1, "E1_P"), 277)
  # crossgrid(augmented): 0.9090511 / 0.5 = 1.818102
  expect_manual_num_approx(res1, "E1_LMAX", 1.818102, tol = 1e-4)

  # Examples 2-4: fakesurvey2_vl alphas(0.1 0.2 0.3), ridge alpha(0), lasso, and lassogof
  code2 <- '
use fakesurvey2_vl.dta, clear
vl rebuild
set seed 1234
splitsample, generate(sample) nsplit(2)
label define svalues 1 "Training" 2 "Testing"
label values sample svalues

elasticnet linear q104 $idemographics $ifactors $vlcontinuous if sample == 1, alphas(.1 .2 .3) rseed(1234)
display "E2_N=" e(N)
display "E2_P=" e(k_allvars)
display "E2_LMAX=" %12.7f e(lambda_gmax)
estimates store elasticnet

elasticnet linear q104 $idemographics $ifactors $vlcontinuous if sample == 1, alpha(0) rseed(1234)
display "E3_N=" e(N)
display "E3_P=" e(k_allvars)
display "E3_ALPHA=" %12.7f e(alpha_sel)
display "E3_KSEL=" e(k_nonzero_sel)
display "E3_L1=" %12.7f e(lambda_gmax)
display "E3_L100=" %12.7f e(lambda_gmin)
estimates store ridge

lasso linear q104 $idemographics $ifactors $vlcontinuous if sample == 1, rseed(1234)
display "E4_N=" e(N)
display "E4_LMAX=" %12.7f e(lambda_gmax)
estimates store lasso

lassogof elasticnet ridge lasso, over(sample)
lassogof lasso, over(sample) postselection
'
  res2 <- run_manual_example(code2, data = "fakesurvey2_vl")
  expect_equal(res2$status, 0L, info = res2$output)

  expect_equal(manual_num(res2, "E3_ALPHA"), 0)
  expect_equal(manual_num(res2, "E3_KSEL"), manual_num(res2, "E3_P"))
  # Ridge lambda grid spans 1000 * lmax_1 to 0.1 * lmax_1 (ratio 1e-4)
  lmax_lasso <- manual_num(res2, "E4_LMAX")
  expect_manual_num_approx(res2, "E3_L1", 1000 * lmax_lasso, rel_tol = 1e-4)
  expect_manual_num_approx(res2, "E3_L100", 0.1 * lmax_lasso, rel_tol = 1e-4)
  # crossgrid(augmented) with min alpha=0.1 -> max grid >= 10 * lmax_1
  expect_manual_num_approx(res2, "E2_LMAX", 10 * lmax_lasso, rel_tol = 1e-3)
  expect_manual_output_match(res2, "Penalized coefficients")
  expect_manual_output_match(res2, "Postselection coefficients")
})

test_that("elasticnet: closed-form ridge and rescaled glmnet match Stata eq. (2) exactly", {
  # Note: glmnet scales Gaussian L2 penalty by 1 / sd_pop(y), whereas Stata 19 eq. (2) does not.
  # Verify both exact closed-form ridge and rescaled glmnet elastic net!
  data(mtcars)
  X <- as.matrix(mtcars[, c("cyl", "disp", "hp", "drat", "wt", "qsec", "vs", "am", "gear", "carb")])
  y <- mtcars$mpg
  n <- nrow(X)
  xm <- colMeans(X)
  xs <- apply(X, 2, function(v) sqrt(mean((v - mean(v))^2)))
  Xs <- scale(X, xm, xs)
  ym <- mean(y)
  ys <- sqrt(mean((y - ym)^2))

  lam_r <- 2.5
  b_ridge_std <- as.numeric(solve(crossprod(Xs) / n + diag(lam_r, ncol(X)), crossprod(Xs, y - ym) / n))
  b_ridge_raw <- b_ridge_std / xs
  b0_ridge <- ym - sum(xm * b_ridge_raw)

  # Elastic net alpha = 0.5, lambda = 1.0 in Stata convention -> rescaled glmnet
  alpha_s <- 0.5
  lam_s <- 1.0
  denom <- alpha_s + ys * (1 - alpha_s)
  fit_en <- glmnet::glmnet(
    X, y,
    alpha = alpha_s / denom,
    lambda = lam_s * denom,
    standardize = TRUE,
    control = list(thresh = 1e-13)
  )
  b_en_raw <- as.numeric(stats::coef(fit_en)[-1])
  b0_en <- as.numeric(stats::coef(fit_en)[1])

  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(mtcars, dta_path)

  code <- sprintf('
use "%s", clear
elasticnet linear mpg cyl disp hp drat wt qsec vs am gear carb, alpha(0) grid(1, min(2.5)) selection(none)
matrix B_R = e(b)
display "R_CONS=" %%12.7f _b[_cons]
display "R_WT=" %%12.7f _b[wt]
display "R_CYL=" %%12.7f _b[cyl]
display "R_HP=" %%12.7f _b[hp]

elasticnet linear mpg cyl disp hp drat wt qsec vs am gear carb, alpha(0.5) grid(1, min(1.0)) selection(none)
display "EN_CONS=" %%12.7f _b[_cons]
display "EN_WT=" %%12.7f _b[wt]
display "EN_CYL=" %%12.7f _b[cyl]
display "EN_HP=" %%12.7f _b[hp]
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "R_CONS", b0_ridge, tol = 1e-4)
  expect_manual_num_approx(res, "R_WT", b_ridge_raw[5], tol = 1e-4)
  expect_manual_num_approx(res, "R_CYL", b_ridge_raw[1], tol = 1e-4)
  expect_manual_num_approx(res, "R_HP", b_ridge_raw[3], tol = 1e-4)

  expect_manual_num_approx(res, "EN_CONS", b0_en, tol = 1e-3)
  expect_manual_num_approx(res, "EN_WT", b_en_raw[5], tol = 1e-3)
  expect_manual_num_approx(res, "EN_CYL", b_en_raw[1], tol = 1e-3)
  expect_manual_num_approx(res, "EN_HP", b_en_raw[3], tol = 1e-3)
})
