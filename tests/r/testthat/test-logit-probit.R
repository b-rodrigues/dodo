test_that("logit and probit match R glm(binomial) coefficients, SEs, LL, and predictions", {
  set.seed(12345)
  n <- 120
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  p_true <- 1 / (1 + exp(-(0.3 + 0.9 * x1 - 0.6 * x2)))
  y <- as.numeric(runif(n) < p_true)
  df <- data.frame(y = y, x1 = x1, x2 = x2)

  fit_logit <- glm(y ~ x1 + x2, data = df, family = binomial(link = "logit"), control = glm.control(epsilon = 1e-12))
  fit_probit <- glm(y ~ x1 + x2, data = df, family = binomial(link = "probit"), control = glm.control(epsilon = 1e-12))
  b_log <- coef(fit_logit)
  se_log <- summary(fit_logit)$coefficients[, "Std. Error"]
  ll_log <- as.numeric(logLik(fit_logit))
  pr_log <- as.numeric(predict(fit_logit, type = "response"))
  xb_log <- as.numeric(predict(fit_logit, type = "link"))

  b_prb <- coef(fit_probit)
  # Stata's `probit` reports OIM (observed negative Hessian) SEs by default,
  # whereas R's `glm(binomial("probit"))` reports Fisher scoring (EIM) SEs.
  X_prb <- model.matrix(fit_probit)
  eta_prb <- as.numeric(predict(fit_probit, type = "link"))
  phi_prb <- dnorm(eta_prb)
  p_prb <- pnorm(eta_prb)
  r1_prb <- phi_prb / p_prb
  r0_prb <- phi_prb / (1 - p_prb)
  w_oim_prb <- df$y * r1_prb * (r1_prb + eta_prb) + (1 - df$y) * r0_prb * (r0_prb - eta_prb)
  se_prb <- sqrt(diag(solve(crossprod(X_prb, X_prb * w_oim_prb))))
  ll_prb <- as.numeric(logLik(fit_probit))
  pr_prb <- as.numeric(predict(fit_probit, type = "response"))

  res <- run_do_string(c(
    'use "input.dta", clear',
    'logit y x1 x2',
    sprintf('assert abs(_b[x1] - %.12f) < 1e-6', b_log[["x1"]]),
    sprintf('assert abs(_b[x2] - %.12f) < 1e-6', b_log[["x2"]]),
    sprintf('assert abs(_b[_cons] - %.12f) < 1e-6', b_log[["(Intercept)"]]),
    sprintf('assert abs(_se[x1] - %.12f) < 1e-5', se_log[["x1"]]),
    sprintf('assert abs(_se[x2] - %.12f) < 1e-5', se_log[["x2"]]),
    sprintf('assert abs(e(ll) - %.12f) < 1e-6', ll_log),
    'assert e(N) == 120',
    'assert e(converged) == 1',
    'predict double p_logit',
    'predict double xb_logit, xb',
    'test x1 x2',
    'assert r(df) == 2',
    'assert r(chi2) > 0',
    'lincom x1 - x2',
    sprintf('assert abs(r(estimate) - %.12f) < 1e-6', b_log[["x1"]] - b_log[["x2"]]),
    'probit y x1 x2',
    sprintf('assert abs(_b[x1] - %.12f) < 1e-5', b_prb[["x1"]]),
    sprintf('assert abs(_b[x2] - %.12f) < 1e-5', b_prb[["x2"]]),
    sprintf('assert abs(_b[_cons] - %.12f) < 1e-5', b_prb[["(Intercept)"]]),
    sprintf('assert abs(_se[x1] - %.12f) < 1e-5', se_prb[["x1"]]),
    sprintf('assert abs(e(ll) - %.12f) < 1e-5', ll_prb),
    'predict double p_probit',
    'save "out.dta", replace'
  ), input_df = df)
  expect_identical(res$status, 0L, info = res$output)

  out <- haven::read_dta(file.path(res$workdir, "out.dta"))
  expect_equal(as.numeric(out$p_logit), pr_log, tolerance = 1e-6)
  expect_equal(as.numeric(out$xb_logit), xb_log, tolerance = 1e-6)
  expect_equal(as.numeric(out$p_probit), pr_prb, tolerance = 1e-5)
})
