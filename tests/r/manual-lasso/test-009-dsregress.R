# Manual entry: [LASSO] dsregress — Double-selection lasso linear regression
# URL: https://www.stata.com/manuals/lassodsregress.pdf

test_that("dsregress: vce(robust|cluster|ols|hc2|hc3), selection(), sqrtlasso, missingok, reestimate, stored e()", {
  code <- '
use breathe.dta, clear
do no2
dsregress react no2_class, controls($cc i.($fc))
display "CMD=" e(cmd)
display "MODEL=" e(model)
display "N=" e(N)
display "P=" e(k_controls)
display "KSEL=" e(k_controls_sel)
display "KVOI=" e(k_varsofinterest)
display "VCE=" e(vce)
display "CHI2TYPE=" e(chi2type)
display "DF=" e(df)
display "RANK=" e(rank)
display "B=" %12.7f _b[no2_class]
display "SE_ROB=" %12.7f _se[no2_class]

dsregress react no2_class, controls($cc i.($fc)) vce(ols)
display "OLS_VCE=" e(vce)
display "SE_OLS=" %12.7f _se[no2_class]

dsregress react no2_class, controls($cc i.($fc)) vce(hc2)
display "SE_HC2=" %12.7f _se[no2_class]

dsregress react no2_class, controls($cc i.($fc)) vce(hc3)
display "SE_HC3=" %12.7f _se[no2_class]

dsregress react no2_class, controls($cc i.($fc)) vce(cluster grade)
display "CL_N=" e(N_clust)
display "SE_CL=" %12.7f _se[no2_class]

dsregress react no2_class, controls($cc i.($fc)) sqrtlasso
display "SQ_B=" %12.7f _b[no2_class]

dsregress react no2_class, controls($cc i.($fc)) selection(cv) rseed(12345)
display "CV_B=" %12.7f _b[no2_class]
lassoselect id = 5, for(react)
dsregress, reestimate
display "RE_B=" %12.7f _b[no2_class]
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "CMD"), "dsregress")
  expect_equal(manual_tag(res, "MODEL"), "linear")
  expect_equal(manual_num(res, "N"), 1036)
  expect_equal(manual_num(res, "P"), 32)
  expect_equal(manual_num(res, "KVOI"), 1)
  expect_equal(manual_tag(res, "VCE"), "robust")
  expect_equal(manual_tag(res, "CHI2TYPE"), "Wald")
  expect_equal(manual_num(res, "DF"), 1)
  expect_equal(manual_num(res, "RANK"), 1)
  expect_true(manual_num(res, "B") > 1.5 && manual_num(res, "B") < 3.5)
  expect_gt(manual_num(res, "SE_ROB"), 0)
  expect_equal(manual_tag(res, "OLS_VCE"), "ols")
  expect_gt(manual_num(res, "SE_OLS"), 0)
  expect_gt(manual_num(res, "SE_HC2"), 0)
  expect_gt(manual_num(res, "SE_HC3"), 0)
  expect_gt(manual_num(res, "CL_N"), 1)
  expect_gt(manual_num(res, "SE_CL"), 0)
  expect_true(is.finite(manual_num(res, "SQ_B")))
  expect_true(is.finite(manual_num(res, "RE_B")))
})

test_that("dsregress: exact agreement with R ols_vce_oracle across OLS/HC1/HC2/HC3/cluster", {
  set.seed(101)
  n <- 180
  cl <- rep(1:18, each = 10)
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  d <- 1.1 * x1 - 0.8 * x2 + rnorm(n)
  y <- 2.0 + 1.5 * d + 2.5 * x1 - 2.0 * x2 + rnorm(n, sd = 0.7)
  df <- data.frame(y = y, d = d, x1 = x1, x2 = x2, cl = cl)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  X <- cbind(1, d, x1, x2)
  o_ols <- ols_vce_oracle(y, X, "ols")
  o_hc1 <- ols_vce_oracle(y, X, "robust")
  o_hc2 <- ols_vce_oracle(y, X, "hc2")
  o_hc3 <- ols_vce_oracle(y, X, "hc3")
  o_cl  <- ols_vce_oracle(y, X, "cluster", cluster = cl)

  code <- sprintf('
use "%s", clear
dsregress y d, controls(x1 x2) vce(ols)
display "KSEL=" e(k_controls_sel)
display "B=" %%12.8f _b[d]
display "SE_OLS=" %%12.8f _se[d]
dsregress y d, controls(x1 x2) vce(robust)
display "SE_HC1=" %%12.8f _se[d]
dsregress y d, controls(x1 x2) vce(hc2)
display "SE_HC2=" %%12.8f _se[d]
dsregress y d, controls(x1 x2) vce(hc3)
display "SE_HC3=" %%12.8f _se[d]
dsregress y d, controls(x1 x2) vce(cluster cl)
display "SE_CL=" %%12.8f _se[d]
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_num(res, "KSEL"), 2)
  expect_manual_num_approx(res, "B", unname(o_ols$coef[2]), tol = 1e-6)
  expect_manual_num_approx(res, "SE_OLS", unname(o_ols$se[2]), tol = 1e-6)
  expect_manual_num_approx(res, "SE_HC1", unname(o_hc1$se[2]), tol = 1e-6)
  expect_manual_num_approx(res, "SE_HC2", unname(o_hc2$se[2]), tol = 1e-6)
  expect_manual_num_approx(res, "SE_HC3", unname(o_hc3$se[2]), tol = 1e-6)
  expect_manual_num_approx(res, "SE_CL", unname(o_cl$se[2]), tol = 1e-6)
})

test_that("dsregress: missingok expands final estimation sample when unselected noise controls are missing", {
  set.seed(303)
  n <- 220
  x1 <- rnorm(n)
  x_noise <- rnorm(n)
  d <- 1.0 * x1 + rnorm(n)
  y <- 1.5 + 1.2 * d + 2.2 * x1 + rnorm(n, sd = 0.6)
  x_noise[1:35] <- NA_real_
  df <- data.frame(y = y, d = d, x1 = x1, x_noise = x_noise)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  X_full <- cbind(1, d, x1)
  o_full <- ols_vce_oracle(y, X_full, "ols")

  code <- sprintf('
use "%s", clear
dsregress y d, controls(x1 x_noise) vce(ols)
display "CC_N=" e(N)
dsregress y d, controls(x1 x_noise) vce(ols) missingok
display "MO_N=" e(N)
display "MO_KSEL=" e(k_controls_sel)
display "MO_B=" %%12.8f _b[d]
display "MO_SE=" %%12.8f _se[d]
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "CC_N"), n - 35)
  expect_equal(manual_num(res, "MO_N"), n)
  expect_equal(manual_num(res, "MO_KSEL"), 1)
  expect_manual_num_approx(res, "MO_B", unname(o_full$coef[2]), tol = 1e-6)
  expect_manual_num_approx(res, "MO_SE", unname(o_full$se[2]), tol = 1e-6)
})
