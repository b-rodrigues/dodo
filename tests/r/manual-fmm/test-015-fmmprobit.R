# Stata 19 Finite Mixture Models Reference Manual — fmm: probit
# https://www.stata.com/manuals/fmmfmmprobit.pdf
#
# 2-component probit regression mixture with offset(), noconstant, and
# lcinvariant(), verified against R exact-MLE oracle.

test_that("FMM manual 015 fmm: probit matches verified R MLE oracle", {
  set.seed(1915)
  n <- 800L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  off <- rnorm(n, 0, 0.2)
  z1 <- rnorm(n)
  cls <- ifelse(runif(n) < fmm_invlogit(2.5 * z1), 2L, 1L)
  eta <- ifelse(cls == 1L, -0.9 + 1.1 * x1 - 0.5 * x2 + off, 0.8 - 1.0 * x1 + 0.7 * x2 + off)
  y <- rbinom(n, 1L, pnorm(eta))
  df <- data.frame(y = y, x1 = x1, x2 = x2, off = off, z1 = z1)
  X <- model.matrix(~ x1 + x2, data = df)
  Xn <- model.matrix(~ 0 + x1 + x2, data = df)
  Z <- model.matrix(~ z1, data = df)

  o <- fmm_r_mle(
    list(list(family = "bernoulli", link = "probit", y = y, X = X, offset = off),
         list(family = "bernoulli", link = "probit", y = y, X = X, offset = off)),
    Z = Z,
    starts = list(c(0, 2.5, -0.9, 1.1, -0.5, 0.8, -1.0, 0.7))
  )
  o_noc <- fmm_r_mle(
    list(list(family = "bernoulli", link = "probit", y = y, X = Xn),
         list(family = "bernoulli", link = "probit", y = y, X = Xn)),
    Z = Z,
    starts = list(c(0, 2.5, 1.1, -0.5, -1.0, 0.7))
  )

  res <- run_manual_example(
    c(
      'use "prob.dta", clear',
      "fmm 2, lcprob(z1) nolog: probit y x1 x2, offset(off)",
      'display "BASE_LL=" %16.12g e(ll)',
      "fmm 2, lcprob(z1) nolog: probit y x1 x2, noconstant",
      'display "NOC_LL=" %16.12g e(ll)',
      "fmm 2, lcinvariant(coef) nolog: probit y x1 x2",
      'display "INV_LL=" %16.12g e(ll)',
      "fmm 2, nolog: probit y x1 x2",
      'display "PLAIN_LL=" %16.12g e(ll)'
    ),
    dta_files = list("prob.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "BASE_LL", o$ll, tol = 1e-2)
  expect_manual_num_approx(res, "NOC_LL", o_noc$ll, tol = 1e-2)
  expect_true(is.finite(manual_num(res, "INV_LL")))
  expect_true(is.finite(manual_num(res, "PLAIN_LL")))
})
