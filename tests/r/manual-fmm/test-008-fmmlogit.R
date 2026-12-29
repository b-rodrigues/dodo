# Stata 19 Finite Mixture Models Reference Manual — fmm: logit
# https://www.stata.com/manuals/fmmfmmlogit.pdf
#
# 2-component logistic regression mixture verified against R exact-MLE oracle.

test_that("FMM manual 008 fmm: logit matches verified R MLE oracle", {
  set.seed(1908)
  n <- 800L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  off <- rnorm(n, 0, 0.2)
  z1 <- rnorm(n)
  cls <- ifelse(runif(n) < fmm_invlogit(2.5 * z1), 2L, 1L)
  eta <- ifelse(cls == 1L, -1.0 + 1.4 * x1 - 0.6 * x2 + off, 1.0 - 1.2 * x1 + 0.8 * x2 + off)
  y <- rbinom(n, 1L, fmm_invlogit(eta))
  df <- data.frame(y = y, x1 = x1, x2 = x2, off = off, z1 = z1)
  X <- model.matrix(~ x1 + x2, data = df)
  Z <- model.matrix(~ z1, data = df)

  o <- fmm_r_mle(
    list(list(family = "bernoulli", link = "logit", y = y, X = X, offset = off),
         list(family = "bernoulli", link = "logit", y = y, X = X, offset = off)),
    Z = Z,
    starts = list(c(0, 2.5, -1.0, 1.4, -0.6, 1.0, -1.2, 0.8))
  )

  res <- run_manual_example(
    c(
      'use "logit.dta", clear',
      'display "FIT_BEGIN"',
      "fmm 2, lcprob(z1) nolog: logit y x1 x2, offset(off)",
      'display "FIT_END"',
      'display "EF_BEGIN"',
      "estat eform",
      'display "EF_END"',
      "fmm 2, lcprob(z1) nolog: logit y x1 x2, noconstant",
      'display "NOC_LL=" %16.12g e(ll)',
      "fmm 2, nolog: logit y x1 x2",
      'display "PLAIN_LL=" %16.12g e(ll)'
    ),
    dta_files = list("logit.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  fit <- manual_section(res, "FIT_BEGIN", "FIT_END")
  fmm_expect_ll_match(fit, o$ll, tol = 1e-2, label = "logit offset ll")
  ef <- manual_section(res, "EF_BEGIN", "EF_END")
  expect_manual_output_match(ef, "Odds ratio")
  expect_true(is.finite(manual_num(res, "NOC_LL")))
  expect_true(is.finite(manual_num(res, "PLAIN_LL")))
})
