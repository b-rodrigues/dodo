# Stata 19 Finite Mixture Models Reference Manual — fmm: betareg
# https://www.stata.com/manuals/fmmfmmbetareg.pdf
#
# Quick start models verified against R exact-MLE oracle (fmm_r_mle) matching
# the Stata gsem/fmm beta density parameterization.

test_that("FMM manual 003 fmm: betareg matches verified R MLE oracle", {
  set.seed(1903)
  n <- 300L
  x1 <- rnorm(n)
  z1 <- rnorm(n)
  cls <- ifelse(runif(n) < 0.45, 1L, 2L)
  mu <- ifelse(cls == 1L, fmm_invlogit(-1.2 + 0.7 * x1), fmm_invlogit(1.1 - 0.6 * x1))
  phi <- ifelse(cls == 1L, 12, 18)
  y <- rbeta(n, mu * phi, (1 - mu) * phi)
  y <- pmin(pmax(y, 1e-4), 1 - 1e-4)
  df <- data.frame(y = y, x1 = x1, z1 = z1)
  X <- model.matrix(~ x1, data = df)
  Z <- model.matrix(~ z1, data = df)

  o_logit <- fmm_r_mle(
    list(list(family = "beta", link = "logit", y = y, X = X),
         list(family = "beta", link = "logit", y = y, X = X)),
    starts = list(c(0.2, -1.2, 0.7, log(12), 1.1, -0.6, log(18)))
  )
  o_probit <- fmm_r_mle(
    list(list(family = "beta", link = "probit", y = y, X = X),
         list(family = "beta", link = "probit", y = y, X = X)),
    starts = list(c(0.2, -0.7, 0.4, log(12), 0.7, -0.4, log(18)))
  )
  o_cloglog <- fmm_r_mle(
    list(list(family = "beta", link = "cloglog", y = y, X = X),
         list(family = "beta", link = "cloglog", y = y, X = X)),
    starts = list(c(0.2, -1.3, 0.6, log(12), 0.4, -0.4, log(18)))
  )
  o_lcp <- fmm_r_mle(
    list(list(family = "beta", link = "logit", y = y, X = X),
         list(family = "beta", link = "logit", y = y, X = X)),
    Z = Z,
    starts = list(c(0.2, 0.0, -1.2, 0.7, log(12), 1.1, -0.6, log(18)))
  )

  res <- run_manual_example(
    c(
      'use "beta.dta", clear',
      'display "LOGIT_BEGIN"',
      "fmm 2, nolog: betareg y x1",
      'display "LOGIT_END"',
      'display "PROBIT_BEGIN"',
      "fmm 2, nolog: betareg y x1, link(probit)",
      'display "PROBIT_END"',
      'display "CLOG_BEGIN"',
      "fmm 2, nolog: betareg y x1, link(cloglog)",
      'display "CLOG_END"',
      'display "LCP_BEGIN"',
      "fmm 2, lcprob(z1) nolog: betareg y x1",
      'display "LCP_END"',
      "fmm 2, lcinvariant(coef) nolog: betareg y x1",
      'display "INV_LL=" %16.12g e(ll)',
      "fmm 2, nolog: betareg y",
      'display "INT_LL=" %16.12g e(ll)'
    ),
    dta_files = list("beta.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  ml <- manual_section(res, "LOGIT_BEGIN", "LOGIT_END")
  fmm_expect_ll_match(ml, o_logit$ll, tol = 1e-2, label = "betareg logit ll")
  expect_manual_any_class_coef(ml, "^\\s*x1\\s+", c(o_logit$par[3], o_logit$par[6]), tol = 2e-2, label = "betareg x1")

  mp <- manual_section(res, "PROBIT_BEGIN", "PROBIT_END")
  fmm_expect_ll_match(mp, o_probit$ll, tol = 1e-2, label = "betareg probit ll")

  mc <- manual_section(res, "CLOG_BEGIN", "CLOG_END")
  fmm_expect_ll_match(mc, o_cloglog$ll, tol = 1e-2, label = "betareg cloglog ll")

  mlcp <- manual_section(res, "LCP_BEGIN", "LCP_END")
  fmm_expect_ll_match(mlcp, o_lcp$ll, tol = 1e-2, label = "betareg lcprob ll")

  expect_true(manual_num(res, "INV_LL") <= o_logit$ll + 1e-2)
  expect_true(is.finite(manual_num(res, "INT_LL")))
})
