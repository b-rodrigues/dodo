# Manual entry: [LASSO] pologit — Partialing-out lasso logistic regression
# URL: https://www.stata.com/manuals/lassopologit.pdf

test_that("pologit: or default vs coef, offset(), vce(robust|cluster), sqrtlasso, reestimate, stored e()", {
  code <- '
use breathe.dta, clear
do no2
gen byte miss1 = (omissions >= 1) if !missing(omissions)
pologit miss1 no2_class, controls($cc i.($fc))
display "CMD=" e(cmd)
display "MODEL=" e(model)
display "N=" e(N)
display "P=" e(k_controls)
display "KSEL=" e(k_controls_sel)
display "KVOI=" e(k_varsofinterest)
display "VCE=" e(vce)
display "DF=" e(df)
display "B_COEF=" %12.7f _b[no2_class]
display "SE_COEF=" %12.7f _se[no2_class]
matrix T = r(table)
display "RT_OR=" %12.7f T[1,1]

pologit, coef
matrix TC = r(table)
display "RT_COEF=" %12.7f TC[1,1]

gen double offv = 0.05 * (grade - 2)
pologit miss1 no2_class, controls($cc i.($fc)) offset(offv)
display "OFF_VAR=" e(offset)
display "OFF_B=" %12.7f _b[no2_class]

pologit miss1 no2_class, controls($cc i.($fc)) vce(cluster grade)
display "CL_NCL=" e(N_clust)
display "CL_SE=" %12.7f _se[no2_class]

pologit miss1 no2_class, controls($cc i.($fc)) sqrtlasso
display "SQ_N=" e(N)

pologit miss1 no2_class, controls($cc i.($fc)) selection(cv) rseed(12345)
display "CV_B=" %12.7f _b[no2_class]
lassoselect id = 5, for(miss1)
pologit, reestimate
display "RE_B=" %12.7f _b[no2_class]
'
  res <- run_manual_example(code, data = "breathe", files = "no2.do")
  expect_equal(res$status, 0L, info = res$output)

  expect_equal(manual_tag(res, "CMD"), "pologit")
  expect_equal(manual_tag(res, "MODEL"), "logit")
  expect_equal(manual_num(res, "N"), 1036)
  expect_equal(manual_num(res, "P"), 32)
  expect_equal(manual_num(res, "KVOI"), 1)
  expect_equal(manual_tag(res, "VCE"), "robust")
  expect_equal(manual_num(res, "DF"), 1)
  expect_manual_output_match(res, "Odds ratio")
  expect_manual_num_approx(res, "RT_OR", exp(manual_num(res, "B_COEF")), tol = 1e-5)
  expect_manual_num_approx(res, "RT_COEF", manual_num(res, "B_COEF"), tol = 1e-5)
  expect_equal(manual_tag(res, "OFF_VAR"), "offv")
  expect_gt(manual_num(res, "CL_NCL"), 1)
  expect_gt(manual_num(res, "CL_SE"), 0)
  expect_equal(manual_num(res, "SQ_N"), 1036)
  expect_true(is.finite(manual_num(res, "RE_B")))
})

test_that("pologit: agrees with R Neyman-orthogonal partialing-out GMM logit oracle", {
  set.seed(404)
  n <- 350
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  d <- 0.9 * x1 - 0.7 * x2 + rnorm(n, sd = 0.8)
  eta <- -0.2 + 0.65 * d + 1.1 * x1 - 0.8 * x2
  y <- rbinom(n, 1, plogis(eta))
  df <- data.frame(y = y, d = d, x1 = x1, x2 = x2)
  dta_path <- tempfile(fileext = ".dta")
  on.exit(unlink(dta_path), add = TRUE)
  haven::write_dta(df, dta_path)

  # Exact Belloni-Chernozhukov-Wei (2016) partialing-out logistic GMM oracle when controls {x1, x2} are selected
  fit_y <- stats::glm(y ~ d + x1 + x2, family = stats::binomial(), data = df)
  # Partial out d using WLS with weights p*(1-p)
  b_full <- stats::coef(fit_y)
  xb_ctrl <- b_full["(Intercept)"] + b_full["x1"] * x1 + b_full["x2"] * x2
  w <- plogis(b_full["(Intercept)"] + b_full["d"] * d + b_full["x1"] * x1 + b_full["x2"] * x2)
  w <- w * (1 - w)
  z_tilde <- stats::resid(stats::lm(d ~ x1 + x2, weights = w))
  psi_fn <- function(alpha) {
    p_a <- plogis(xb_ctrl + alpha * d)
    mean((y - p_a) * z_tilde)
  }
  alpha_hat <- stats::uniroot(psi_fn, interval = c(-2, 4), tol = 1e-10)$root
  p_hat <- plogis(xb_ctrl + alpha_hat * d)
  psi_i <- (y - p_hat) * z_tilde
  jac <- -mean(p_hat * (1 - p_hat) * d * z_tilde)
  se_gmm <- sqrt(mean(psi_i^2) / (n * jac^2))

  code <- sprintf('
use "%s", clear
pologit y d, controls(x1 x2) coef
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
