# Manual entry: [LASSO] lasso — Lasso for prediction and model selection
# URL: https://www.stata.com/manuals/lassolasso.pdf

test_that("lasso: sysuse auto worked example matches Stata 19 and R glmnet", {
  code <- '
sysuse auto, clear
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv, alllambdas) stop(0) rseed(12345)
display "N=" e(N)
display "P=" e(k_allvars)
display "KF=" e(n_folds)
display "L1=" %12.7f e(lambda_gmax)
display "L100=" %12.7f e(lambda_last)
display "LSEL=" %12.7f e(lambda_sel)
display "IDSEL=" e(ID_sel)
display "KSEL=" e(k_nonzero_sel)
lassoknots
cvplot, saving(auto_cv.svg, replace)

lassocoef, display(coef, penalized)
lassoselect id = 42
display "ID42_L=" %12.7f e(lambda_sel)
display "ID42_K=" e(k_nonzero_sel)
display "ID42_CONS=" %12.7f _b[_cons]
display "ID42_F0=" %12.7f _b[0.foreign]
display "ID42_F1=" %12.7f _b[1.foreign]

lassoselect id = 15
display "ID15_K=" e(k_nonzero_sel)
'
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  # Exact Stata 19 numbers from lassolasso.pdf & lassocoefpath.pdf
  expect_equal(manual_num(res, "N"), 69)
  expect_equal(manual_num(res, "P"), 15)
  expect_equal(manual_num(res, "KF"), 10)
  expect_manual_num_approx(res, "L1", 4.69114, tol = 1e-4)
  expect_manual_num_approx(res, "L100", 0.0004691, tol = 1e-6)
  expect_manual_plot_saved(res, "auto_cv.svg")

  # Verify exact penalized coefs at ID 42 against R glmnet
  auto <- haven::read_dta(file.path(res$workdir, "auto.dta"))
  auto <- auto[stats::complete.cases(auto[, c("mpg", "foreign", "rep78", "headroom", "weight", "turn", "gear_ratio", "price", "trunk", "length", "displacement")]), ]
  X <- lasso_make_design(
    auto,
    cont_vars = c("headroom", "weight", "turn", "gear_ratio", "price", "trunk", "length", "displacement"),
    factor_vars = c("foreign", "rep78")
  )
  y <- as.numeric(auto$mpg)
  fit <- glmnet::glmnet(X, y, alpha = 1, standardize = TRUE, nlambda = 100, lambda.min.ratio = 1e-4, control = list(thresh = 1e-13))
  expect_manual_num_approx(res, "L1", fit$lambda[1], tol = 1e-5)
  expect_manual_num_approx(res, "ID42_L", fit$lambda[42], tol = 1e-5)
  b42 <- stats::coef(fit, s = fit$lambda[42])
  expect_manual_num_approx(res, "ID42_CONS", as.numeric(b42["(Intercept)", 1]), tol = 2e-3)
  expect_manual_num_approx(res, "ID42_F0", as.numeric(b42["0.foreign", 1]), tol = 1e-3)
  expect_equal(manual_num(res, "ID42_F1"), 0)
  expect_equal(manual_num(res, "ID42_K"), 8)
})

test_that("lasso: auto example exact glmnet check without relying on rhea extdata", {
  code <- '
sysuse auto, clear
save auto_local.dta, replace
lasso linear mpg i.foreign i.rep78 headroom weight turn gear_ratio price trunk length displacement, selection(cv, alllambdas) stop(0) rseed(12345)
lassoselect id = 42
display "L1=" %12.7f e(lambda_gmax)
display "L42=" %12.7f e(lambda_sel)
display "K42=" e(k_nonzero_sel)
display "CONS42=" %12.7f _b[_cons]
display "F0_42=" %12.7f _b[0.foreign]
display "WT42=" %12.7f _b[weight]
display "R5_42=" %12.7f _b[5.rep78]
'
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  auto <- haven::read_dta(file.path(res$workdir, "auto_local.dta"))
  keep <- c("mpg", "foreign", "rep78", "headroom", "weight", "turn", "gear_ratio", "price", "trunk", "length", "displacement")
  auto <- auto[stats::complete.cases(auto[, keep]), ]
  X <- lasso_make_design(auto, cont_vars = keep[4:11], factor_vars = c("foreign", "rep78"))
  y <- as.numeric(auto$mpg)
  fit <- glmnet::glmnet(X, y, alpha = 1, standardize = TRUE, nlambda = 100, lambda.min.ratio = 1e-4, control = list(thresh = 1e-13))
  b42 <- stats::coef(fit, s = fit$lambda[42])

  expect_manual_num_approx(res, "L1", fit$lambda[1], tol = 1e-5)
  expect_manual_num_approx(res, "L42", fit$lambda[42], tol = 1e-5)
  expect_manual_num_approx(res, "CONS42", as.numeric(b42["(Intercept)", 1]), tol = 2e-3)
  expect_manual_num_approx(res, "F0_42", as.numeric(b42["0.foreign", 1]), tol = 1e-3)
  expect_manual_num_approx(res, "WT42", as.numeric(b42["weight", 1]), tol = 1e-4)
  expect_manual_num_approx(res, "R5_42", as.numeric(b42["5.rep78", 1]), tol = 1e-3)
  expect_equal(manual_num(res, "K42"), 8)
})
