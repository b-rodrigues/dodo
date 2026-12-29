# Manual entry: [LASSO] Collinear covariates — Treatment of collinear covariates
# URL: https://www.stata.com/manuals/lassocollinearcovariates.pdf

test_that("Collinear covariates: full indicator set g1 g2 g3 matches i.group and ignores base on othervars", {
  code <- '
clear
set obs 120
set seed 12345
gen int group = mod(_n - 1, 3) + 1
gen byte g1 = (group == 1)
gen byte g2 = (group == 2)
gen byte g3 = (group == 3)
gen double x1 = rnormal()
gen double x2 = rnormal()
gen double y = 4.0 * g1 + 0.0 * g2 + 0.0 * g3 + 1.5 * x1 + rnormal(0, 0.5)

lasso linear y g1 g2 g3 x1 x2, rseed(42)
display "MAN_P=" e(k_allvars)
display "MAN_LMAX=" %12.7f e(lambda_gmax)
display "MAN_LSEL=" %12.7f e(lambda_sel)
estimates store man

lasso linear y i.group x1 x2, rseed(42)
display "FV_P=" e(k_allvars)
display "FV_LMAX=" %12.7f e(lambda_gmax)
display "FV_LSEL=" %12.7f e(lambda_sel)
estimates store fv

* Base level on othervars is ignored (all 3 levels retained)
lasso linear y ib2.group x1 x2, rseed(42)
display "IB_P=" e(k_allvars)
display "IB_LMAX=" %12.7f e(lambda_gmax)

* alwaysvars omit collinear variables and keep a base level
lasso linear y (i.group) x1 x2, rseed(42)
display "ALW_FV_K=" e(k_alwaysvars)
display "ALW_FV_P=" e(k_allvars)

lasso linear y (g1 g2 g3) x1 x2, rseed(42)
display "ALW_MAN_K=" e(k_alwaysvars)
lassocoef, display(coef, penalized)

* Same principle in dsregress controls()
dsregress y x1, controls(g1 g2 g3 x2)
display "DS_MAN_P=" e(k_controls)
dsregress y x1, controls(i.group x2)
display "DS_FV_P=" e(k_controls)
'
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "MAN_P"), 5)
  expect_equal(manual_num(res, "FV_P"), 5)
  expect_equal(manual_num(res, "IB_P"), 5)
  expect_manual_num_approx(res, "MAN_LMAX", manual_num(res, "FV_LMAX"), tol = 1e-6)
  expect_manual_num_approx(res, "MAN_LMAX", manual_num(res, "IB_LMAX"), tol = 1e-6)
  expect_manual_num_approx(res, "MAN_LSEL", manual_num(res, "FV_LSEL"), tol = 1e-6)

  # alwaysvars: 3 indicators with constant -> 2 non-collinear alwaysvars kept (1 omitted); k_allvars counts all 5 expanded terms
  expect_equal(manual_num(res, "ALW_FV_K"), 2)
  expect_equal(manual_num(res, "ALW_MAN_K"), 2)
  expect_equal(manual_num(res, "ALW_FV_P"), 5)

  expect_equal(manual_num(res, "DS_MAN_P"), 4)
  expect_equal(manual_num(res, "DS_FV_P"), 4)
})
