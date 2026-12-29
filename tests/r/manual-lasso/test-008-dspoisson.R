# Manual entry: [LASSO] dspoisson — Double-selection lasso Poisson regression
# URL: https://www.stata.com/manuals/lassodspoisson.pdf

test_that("dspoisson: irr default vs coef, vce(robust|cluster|oim), offset/exposure, stored e()", {
  code <- '
use breathe.dta, clear
do no2
dspoisson omissions no2_class, controls($cc i.($fc))
display "CMD=" e(cmd)
display "MODEL=" e(model)
display "N=" e(N)
display "P=" e(k_controls)
display "VCE=" e(vce)
display "B_COEF=" %12.7f _b[no2_class]
display "SE_COEF=" %12.7f _se[no2_class]
matrix T = r(table)
display "RT_IRR=" %12.7f T[1,1]

dspoisson, coef
matrix TC = r(table)
display "RT_COEF=" %12.7f TC[1,1]

gen double expv = 1 + 0.1 * age
dspoisson omissions no2_class, controls($cc i.($fc)) exposure(expv)
display "EXP_OFF=" e(offset)
display "EXP_B=" %12.7f _b[no2_class]

dspoisson omissions no2_class, controls($cc i.($fc)) vce(cluster grade)
display "CL_NCL=" e(N_clust)
display "CL_SE=" %12.7f _se[no2_class]

dspoisson omissions no2_class, controls($cc i.($fc)) vce(oim)
display "OIM_VCE=" e(vce)
display "OIM_SE=" %12.7f _se[no2_class]
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "CMD"), "dspoisson")
  expect_equal(manual_tag(res, "MODEL"), "poisson")
  expect_equal(manual_num(res, "N"), 1036)
  expect_equal(manual_num(res, "P"), 32)
  expect_equal(manual_tag(res, "VCE"), "robust")
  expect_manual_output_match(res, "\\bIRR\\b")
  expect_manual_num_approx(res, "RT_IRR", exp(manual_num(res, "B_COEF")), tol = 1e-5)
  expect_manual_num_approx(res, "RT_COEF", manual_num(res, "B_COEF"), tol = 1e-5)
  expect_match(manual_tag(res, "EXP_OFF"), "ln\\(expv\\)|expv")
  expect_gt(manual_num(res, "CL_NCL"), 1)
  expect_equal(manual_tag(res, "OIM_VCE"), "oim")
  expect_gt(manual_num(res, "OIM_SE"), 0)
})

test_that("dspoisson: agrees exactly with R glm(poisson) when controls are all selected", {
  set.seed(2026)
  n <- 250
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  d <- 0.7 * x1 - 0.5 * x2 + rnorm(n)
  expv <- runif(n, 0.5, 2.0)
  mu <- exp(log(expv) - 0.2 + 0.4 * d + 0.8 * x1 - 0.6 * x2)
  y <- rpois(n, mu)
  df <- data.frame(y = y, d = d, x1 = x1, x2 = x2, expv = expv)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  fit <- stats::glm(y ~ d + x1 + x2 + offset(log(expv)), family = stats::poisson(), data = df)
  b_r <- unname(stats::coef(fit)["d"])
  se_oim <- sqrt(stats::vcov(fit)["d", "d"])
  X <- stats::model.matrix(fit)
  mu_hat <- stats::fitted(fit)
  bread <- solve(t(X) %*% (X * mu_hat))
  V_rob <- (n / (n - 1)) * bread %*% crossprod(X * (y - mu_hat)) %*% bread
  se_rob <- sqrt(V_rob["d", "d"])

  code <- sprintf('
use "%s", clear
dspoisson y d, controls(x1 x2) exposure(expv) vce(oim)
display "KSEL=" e(k_controls_sel)
display "B=" %%12.8f _b[d]
display "SE_OIM=" %%12.8f _se[d]
dspoisson y d, controls(x1 x2) exposure(expv) vce(robust)
display "SE_ROB=" %%12.8f _se[d]
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "KSEL"), 2)
  expect_manual_num_approx(res, "B", b_r, tol = 1e-5)
  expect_manual_num_approx(res, "SE_OIM", se_oim, tol = 1e-5)
  expect_manual_num_approx(res, "SE_ROB", se_rob, tol = 1e-4)
})
