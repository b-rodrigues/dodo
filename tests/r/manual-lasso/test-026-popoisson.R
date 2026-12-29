# Manual entry: [LASSO] popoisson — Partialing-out lasso Poisson regression
# URL: https://www.stata.com/manuals/lassopopoisson.pdf

test_that("popoisson: irr default vs coef, offset/exposure, vce(robust|cluster), reestimate, stored e()", {
  code <- '
use breathe.dta, clear
do no2
popoisson omissions no2_class, controls($cc i.($fc))
display "CMD=" e(cmd)
display "MODEL=" e(model)
display "N=" e(N)
display "P=" e(k_controls)
display "VCE=" e(vce)
display "B_COEF=" %12.7f _b[no2_class]
display "SE_COEF=" %12.7f _se[no2_class]
matrix T = r(table)
display "RT_IRR=" %12.7f T[1,1]

popoisson, coef
matrix TC = r(table)
display "RT_COEF=" %12.7f TC[1,1]

gen double expv = 1 + 0.05 * age
popoisson omissions no2_class, controls($cc i.($fc)) exposure(expv)
display "EXP_OFF=" e(offset)

popoisson omissions no2_class, controls($cc i.($fc)) vce(cluster grade)
display "CL_NCL=" e(N_clust)
display "CL_SE=" %12.7f _se[no2_class]

popoisson omissions no2_class, controls($cc i.($fc)) selection(cv) rseed(12345)
lassoselect id = 5, for(omissions)
popoisson, reestimate
display "RE_B=" %12.7f _b[no2_class]
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "CMD"), "popoisson")
  expect_equal(manual_tag(res, "MODEL"), "poisson")
  expect_equal(manual_num(res, "N"), 1036)
  expect_equal(manual_num(res, "P"), 32)
  expect_equal(manual_tag(res, "VCE"), "robust")
  expect_manual_output_match(res, "\\bIRR\\b")
  expect_manual_num_approx(res, "RT_IRR", exp(manual_num(res, "B_COEF")), tol = 1e-5)
  expect_manual_num_approx(res, "RT_COEF", manual_num(res, "B_COEF"), tol = 1e-5)
  expect_match(manual_tag(res, "EXP_OFF"), "ln\\(expv\\)|expv")
  expect_gt(manual_num(res, "CL_NCL"), 1)
  expect_gt(manual_num(res, "CL_SE"), 0)
  expect_true(is.finite(manual_num(res, "RE_B")))
})

test_that("popoisson: agrees with R Neyman-orthogonal partialing-out Poisson GMM oracle", {
  set.seed(505)
  n <- 350
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  d <- 0.8 * x1 - 0.6 * x2 + rnorm(n, sd = 0.7)
  mu <- exp(-0.1 + 0.45 * d + 0.7 * x1 - 0.5 * x2)
  y <- rpois(n, mu)
  df <- data.frame(y = y, d = d, x1 = x1, x2 = x2)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  fit_y <- stats::glm(y ~ d + x1 + x2, family = stats::poisson(), data = df)
  b_full <- stats::coef(fit_y)
  xb_ctrl <- b_full["(Intercept)"] + b_full["x1"] * x1 + b_full["x2"] * x2
  w <- stats::fitted(fit_y)
  z_tilde <- stats::resid(stats::lm(d ~ x1 + x2, weights = w))
  psi_fn <- function(alpha) {
    mu_a <- exp(xb_ctrl + alpha * d)
    mean((y - mu_a) * z_tilde)
  }
  alpha_hat <- stats::uniroot(psi_fn, interval = c(-2, 3), tol = 1e-10)$root
  mu_hat <- exp(xb_ctrl + alpha_hat * d)
  psi_i <- (y - mu_hat) * z_tilde
  jac <- -mean(mu_hat * d * z_tilde)
  se_gmm <- sqrt(mean(psi_i^2) / (n * jac^2))

  code <- sprintf('
use "%s", clear
popoisson y d, controls(x1 x2) coef
display "KSEL=" e(k_controls_sel)
display "B=" %%12.8f _b[d]
display "SE=" %%12.8f _se[d]
', dta_path)
  res <- run_manual_example(code)
  expect_equal(res$status, 0L, info = res$output)
  expect_equal(manual_num(res, "KSEL"), 2)
  expect_manual_num_approx(res, "B", alpha_hat, tol = 1e-3)
  expect_manual_num_approx(res, "SE", se_gmm, tol = 5e-3)
})
