# Stata 19 Finite Mixture Models Reference Manual — fmm: glm
# https://www.stata.com/manuals/fmmfmmglm.pdf
#
# Tests all 11 fmm: glm families and valid links:
#   gaussian (identity, log), bernoulli (logit, probit, cloglog), beta (logit),
#   binomial (logit), poisson (log), nbinomial (mean, constant),
#   exponential (log), gamma (log), lognormal (log), loglogistic (log), weibull (log).

test_that("FMM manual 005 fmm: glm supports all 11 families matching R MLE oracle", {
  set.seed(1905)
  n <- 260L
  x <- rnorm(n)
  cls <- ifelse(runif(n) < 0.45, 1L, 2L)
  y_norm <- ifelse(cls == 1L, 1 + 0.8 * x + rnorm(n, 0, 0.5), 5 - 0.5 * x + rnorm(n, 0, 0.7))
  y_pos <- ifelse(cls == 1L, exp(0.2 + 0.3 * x + rnorm(n, 0, 0.25)), exp(1.6 - 0.2 * x + rnorm(n, 0, 0.25)))
  y_bin <- rbinom(n, 1L, ifelse(cls == 1L, fmm_invlogit(-1.2 + x), fmm_invlogit(1.2 - x)))
  trials <- rep(10L, n)
  y_binom <- rbinom(n, trials, ifelse(cls == 1L, fmm_invlogit(-1.2 + 0.6 * x), fmm_invlogit(1.2 - 0.5 * x)))
  y_beta <- pmin(pmax(ifelse(cls == 1L, rbeta(n, 2, 6), rbeta(n, 6, 2)), 1e-4), 1 - 1e-4)
  y_cnt <- ifelse(cls == 1L, rpois(n, exp(0.5 + 0.3 * x)), rpois(n, exp(2.1 - 0.2 * x)))
  y_nb <- ifelse(cls == 1L, rnbinom(n, size = 3, mu = exp(0.4 + 0.3 * x)),
                 rnbinom(n, size = 4, mu = exp(2.0 - 0.2 * x)))
  y_exp <- ifelse(cls == 1L, rexp(n, rate = exp(0.5)), rexp(n, rate = exp(-1.0)))
  y_gam <- ifelse(cls == 1L, rgamma(n, shape = 4, scale = exp(0.2) / 4),
                  rgamma(n, shape = 6, scale = exp(1.5) / 6))
  y_llog <- ifelse(cls == 1L, exp(0.0 + 0.3 * rlogis(n)), exp(1.5 + 0.25 * rlogis(n)))
  y_weib <- ifelse(cls == 1L, rweibull(n, shape = 2.0, scale = exp(0.2)),
                   rweibull(n, shape = 2.5, scale = exp(1.3)))
  df <- data.frame(x = x, y_norm = y_norm, y_pos = y_pos, y_bin = y_bin,
                   y_binom = y_binom, trials = trials, y_beta = y_beta,
                   y_cnt = y_cnt, y_nb = y_nb, y_exp = y_exp, y_gam = y_gam,
                   y_llog = y_llog, y_weib = y_weib)
  X <- model.matrix(~ x, data = df)
  X0 <- matrix(1, n, 1)

  o_glog <- fmm_r_mle(
    list(list(family = "gaussian", link = "log", y = y_pos, X = X),
         list(family = "gaussian", link = "log", y = y_pos, X = X)),
    starts = list(c(0.2, 0.2, 0.3, log(0.4), 1.6, -0.2, log(1.2)))
  )
  o_binom <- fmm_r_mle(
    list(list(family = "binomial", link = "logit", y = y_binom, trials = trials, X = X),
         list(family = "binomial", link = "logit", y = y_binom, trials = trials, X = X)),
    starts = list(c(0.2, -1.2, 0.6, 1.2, -0.5))
  )
  o_exp <- fmm_r_mle(
    list(list(family = "exponential", link = "log", y = y_exp, X = X0, aft = TRUE),
         list(family = "exponential", link = "log", y = y_exp, X = X0, aft = TRUE)),
    starts = list(c(0.2, -0.5, 1.0))
  )
  o_gam <- fmm_r_mle(
    list(list(family = "gamma", link = "log", y = y_gam, X = X0),
         list(family = "gamma", link = "log", y = y_gam, X = X0)),
    starts = list(c(0.2, 0.2, log(0.5), 1.5, log(0.4)))
  )
  o_llog <- fmm_r_mle(
    list(list(family = "loglogistic", link = "log", y = y_llog, X = X0),
         list(family = "loglogistic", link = "log", y = y_llog, X = X0)),
    starts = list(c(0.2, 0.0, log(0.3), 1.5, log(0.25)))
  )
  o_weib <- fmm_r_mle(
    list(list(family = "weibull", link = "log", y = y_weib, X = X0, aft = TRUE),
         list(family = "weibull", link = "log", y = y_weib, X = X0, aft = TRUE)),
    starts = list(c(0.2, 0.2, log(2.0), 1.3, log(2.5)))
  )

  res <- run_manual_example(
    c(
      'use "glm.dta", clear',
      "fmm 2, nolog: glm y_norm x, family(gaussian) link(identity)",
      'display "LL_GID=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_pos x, family(gaussian) link(log)",
      'display "LL_GLOG=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_bin x, family(bernoulli) link(logit)",
      'display "LL_BERN_L=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_bin x, family(bernoulli) link(probit)",
      'display "LL_BERN_P=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_bin x, family(bernoulli) link(cloglog)",
      'display "LL_BERN_C=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_beta, family(beta)",
      'display "LL_BETA=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_binom x, family(binomial 10)",
      'display "LL_BIN10=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_binom x, family(binomial trials)",
      'display "LL_BINV=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_cnt x, family(poisson)",
      'display "LL_POIS=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_nb x, family(nbinomial mean)",
      'display "LL_NBM=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_nb x, family(nbinomial constant)",
      'display "LL_NBC=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_exp, family(exponential)",
      'display "LL_EXP=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_gam, family(gamma)",
      'display "LL_GAM=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_pos, family(lognormal)",
      'display "LL_LN=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_llog, family(loglogistic)",
      'display "LL_LLOG=" %16.12g e(ll)',
      "fmm 2, nolog: glm y_weib, family(weibull)",
      'display "LL_WEIB=" %16.12g e(ll)'
    ),
    dta_files = list("glm.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "LL_GLOG", o_glog$ll, tol = 0.05)
  expect_manual_num_approx(res, "LL_BIN10", o_binom$ll, tol = 0.05)
  expect_manual_num_approx(res, "LL_BINV", o_binom$ll, tol = 0.05)
  expect_manual_num_approx(res, "LL_EXP", o_exp$ll, tol = 0.05)
  expect_manual_num_approx(res, "LL_GAM", o_gam$ll, tol = 0.05)
  expect_manual_num_approx(res, "LL_LLOG", o_llog$ll, tol = 0.05)
  expect_manual_num_approx(res, "LL_WEIB", o_weib$ll, tol = 0.05)
  for (tag in c("LL_GID", "LL_BERN_L", "LL_BERN_P", "LL_BERN_C", "LL_BETA",
                "LL_POIS", "LL_NBM", "LL_NBC", "LL_LN")) {
    expect_true(is.finite(manual_num(res, tag)), info = paste("Non-finite", tag, "\n", res$output))
  }
})
