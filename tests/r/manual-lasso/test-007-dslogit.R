# Manual entry: [LASSO] dslogit — Double-selection lasso logistic regression
# URL: https://www.stata.com/manuals/lassodslogit.pdf

test_that("dslogit: or default vs coef, vce(robust|cluster|oim), offset, sqrtlasso, reestimate, stored e()", {
  code <- '
use breathe.dta, clear
do no2
gen byte miss1 = (omissions >= 1) if !missing(omissions)
dslogit miss1 no2_class, controls($cc i.($fc))
display "CMD=" e(cmd)
display "MODEL=" e(model)
display "N=" e(N)
display "P=" e(k_controls)
display "KSEL=" e(k_controls_sel)
display "KVOI=" e(k_varsofinterest)
display "VCE=" e(vce)
display "DF=" e(df)
display "CHI2=" %12.7f e(chi2)
display "B_COEF=" %12.7f _b[no2_class]
display "SE_COEF=" %12.7f _se[no2_class]
matrix T = r(table)
display "RT_OR=" %12.7f T[1,1]

* Display as odds ratio header vs coef header
dslogit, coef
matrix TC = r(table)
display "RT_COEF=" %12.7f TC[1,1]

* vce(cluster) and selection(cv) and sqrtlasso for varsofinterest
dslogit miss1 no2_class, controls($cc i.($fc)) vce(cluster grade)
display "CL_NCL=" e(N_clust)
display "CL_SE=" %12.7f _se[no2_class]

dslogit miss1 no2_class, controls($cc i.($fc)) vce(oim)
display "OIM_VCE=" e(vce)
display "OIM_SE=" %12.7f _se[no2_class]

dslogit miss1 no2_class, controls($cc i.($fc)) sqrtlasso
display "SQ_N=" e(N)
display "SQ_B=" %12.7f _b[no2_class]

* offset() and reestimate via lassoselect
gen double offv = 0.1 * (grade - 2)
dslogit miss1 no2_class, controls($cc i.($fc)) offset(offv) selection(cv) rseed(12345)
display "OFF_VAR=" e(offset)
display "OFF_B=" %12.7f _b[no2_class]
lassoselect id = 5, for(miss1)
dslogit, reestimate
display "RE_B=" %12.7f _b[no2_class]
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "CMD"), "dslogit")
  expect_equal(manual_tag(res, "MODEL"), "logit")
  expect_equal(manual_num(res, "N"), 1036)
  expect_equal(manual_num(res, "P"), 32)
  expect_equal(manual_num(res, "KVOI"), 1)
  expect_equal(manual_tag(res, "VCE"), "robust")
  expect_equal(manual_num(res, "DF"), 1)
  expect_manual_output_match(res, "Odds ratio")
  expect_manual_num_approx(res, "RT_OR", exp(manual_num(res, "B_COEF")), tol = 1e-5)
  expect_manual_num_approx(res, "RT_COEF", manual_num(res, "B_COEF"), tol = 1e-5)
  expect_gt(manual_num(res, "CL_NCL"), 1)
  expect_gt(manual_num(res, "CL_SE"), 0)
  expect_equal(manual_tag(res, "OIM_VCE"), "oim")
  expect_gt(manual_num(res, "OIM_SE"), 0)
  expect_equal(manual_num(res, "SQ_N"), 1036)
  expect_equal(manual_tag(res, "OFF_VAR"), "offv")
  expect_true(is.finite(manual_num(res, "RE_B")))
})

test_that("dslogit: agrees exactly with R glm(binomial) when controls are all selected", {
  set.seed(2025)
  n <- 200
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  d <- 0.8 * x1 + 0.5 * x2 + rnorm(n)
  eta <- -0.3 + 0.7 * d + 1.2 * x1 - 0.9 * x2
  y <- rbinom(n, 1, plogis(eta))
  df <- data.frame(y = y, d = d, x1 = x1, x2 = x2)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  fit <- stats::glm(y ~ d + x1 + x2, family = stats::binomial(), data = df)
  b_r <- unname(stats::coef(fit)["d"])
  # Robust sandwich variance (HC0/robust matching Stata logit vce(robust))
  X <- stats::model.matrix(fit)
  p <- stats::fitted(fit)
  score <- X * (y - p)
  bread <- solve(t(X) %*% (X * (p * (1 - p))))
  V_rob <- (n / (n - 1)) * bread %*% crossprod(score) %*% bread
  se_oim <- sqrt(stats::vcov(fit)["d", "d"])
  se_rob <- sqrt(V_rob["d", "d"])

  code <- sprintf('
use "%s", clear
dslogit y d, controls(x1 x2) vce(oim)
display "KSEL=" e(k_controls_sel)
display "B=" %%12.8f _b[d]
display "SE_OIM=" %%12.8f _se[d]
dslogit y d, controls(x1 x2) vce(robust)
display "SE_ROB=" %%12.8f _se[d]
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "KSEL"), 2)
  expect_manual_num_approx(res, "B", b_r, tol = 1e-5)
  expect_manual_num_approx(res, "SE_OIM", se_oim, tol = 1e-5)
  expect_manual_num_approx(res, "SE_ROB", se_rob, tol = 1e-4)
})

test_that("dslogit: missingok expands final estimation sample when unselected noise controls are missing", {
  set.seed(404)
  n <- 260
  x1 <- rnorm(n)
  x_noise <- rnorm(n)
  d <- 0.9 * x1 + rnorm(n)
  eta <- -0.2 + 0.8 * d + 1.3 * x1
  y <- rbinom(n, 1, plogis(eta))
  x_noise[1:40] <- NA_real_
  df <- data.frame(y = y, d = d, x1 = x1, x_noise = x_noise)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  fit_full <- stats::glm(
    y ~ d + x1,
    family = stats::binomial(),
    data = df,
    control = list(epsilon = 1e-12, maxit = 100)
  )
  b_full <- unname(stats::coef(fit_full)["d"])
  se_full <- sqrt(stats::vcov(fit_full)["d", "d"])

  code <- sprintf('
use "%s", clear
dslogit y d, controls(x1 x_noise) vce(oim)
display "CC_N=" e(N)
dslogit y d, controls(x1 x_noise) vce(oim) missingok
display "MO_N=" e(N)
display "MO_KSEL=" e(k_controls_sel)
display "MO_B=" %%12.8f _b[d]
display "MO_SE=" %%12.8f _se[d]
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "CC_N"), n - 40)
  expect_equal(manual_num(res, "MO_N"), n)
  expect_equal(manual_num(res, "MO_KSEL"), 1)
  expect_manual_num_approx(res, "MO_B", b_full, tol = 1e-5)
  expect_manual_num_approx(res, "MO_SE", se_full, tol = 1e-5)
})
