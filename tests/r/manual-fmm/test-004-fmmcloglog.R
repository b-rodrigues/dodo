# Stata 19 Finite Mixture Models Reference Manual — fmm: cloglog
# https://www.stata.com/manuals/fmmfmmcloglog.pdf
#
# 2-component complementary log-log regression mixture verified against R oracle.

test_that("FMM manual 004 fmm: cloglog matches verified R MLE oracle", {
  set.seed(1904)
  n <- 800L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  off <- rnorm(n, 0, 0.25)
  z1 <- rnorm(n)
  cls <- ifelse(runif(n) < fmm_invlogit(2.5 * z1), 2L, 1L)
  eta <- ifelse(cls == 1L, -1.2 + 1.0 * x1 - 0.5 * x2 + off, 0.5 - 0.9 * x1 + 1.0 * x2 + off)
  p <- -expm1(-exp(eta))
  y <- rbinom(n, 1L, p)
  df <- data.frame(y = y, x1 = x1, x2 = x2, off = off, z1 = z1)
  X <- model.matrix(~ x1 + x2, data = df)
  Xn <- model.matrix(~ 0 + x1 + x2, data = df)
  Z <- model.matrix(~ z1, data = df)

  o_base <- fmm_r_mle(
    list(list(family = "bernoulli", link = "cloglog", y = y, X = X, offset = off),
         list(family = "bernoulli", link = "cloglog", y = y, X = X, offset = off)),
    Z = Z,
    starts = list(c(0, 2.5, -1.2, 1.0, -0.5, 0.5, -0.9, 1.0))
  )
  o_noc <- fmm_r_mle(
    list(list(family = "bernoulli", link = "cloglog", y = y, X = Xn),
         list(family = "bernoulli", link = "cloglog", y = y, X = Xn)),
    Z = Z,
    starts = list(c(0, 2.5, 1.0, -0.5, -0.9, 1.0))
  )

  res <- run_manual_example(
    c(
      'use "clog.dta", clear',
      'display "BASE_BEGIN"',
      "fmm 2, lcprob(z1) nolog: cloglog y x1 x2, offset(off)",
      'display "BASE_END"',
      'display "NOC_BEGIN"',
      "fmm 2, lcprob(z1) nolog: cloglog y x1 x2, noconstant",
      'display "NOC_END"',
      "fmm 2, lcprob(z1) lcinvariant(coef) nolog: cloglog y x1 x2",
      'display "LCP_LL=" %16.12g e(ll)',
      "fmm 2, nolog: cloglog y x1 x2",
      'display "PLAIN_LL=" %16.12g e(ll)'
    ),
    dta_files = list("clog.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  mb <- manual_section(res, "BASE_BEGIN", "BASE_END")
  fmm_expect_ll_match(mb, o_base$ll, tol = 1e-2, label = "cloglog offset ll")

  mn <- manual_section(res, "NOC_BEGIN", "NOC_END")
  fmm_expect_ll_match(mn, o_noc$ll, tol = 1e-2, label = "cloglog noconstant ll")
  expect_true(is.finite(manual_num(res, "LCP_LL")))
  expect_true(is.finite(manual_num(res, "PLAIN_LL")))
})
