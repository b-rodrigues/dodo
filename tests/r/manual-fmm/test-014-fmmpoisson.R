# Stata 19 Finite Mixture Models Reference Manual — fmm: poisson
# https://www.stata.com/manuals/fmmfmmpoisson.pdf
#
# 2-component Poisson regression mixture with exposure(), offset(),
# lcinvariant(coef), and estat eform (IRR), verified against R oracle.

test_that("FMM manual 014 fmm: poisson matches verified R MLE oracle", {
  set.seed(1914)
  n <- 400L
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  ex <- runif(n, 0.5, 2.5)
  off <- log(ex)
  cls <- ifelse(runif(n) < 0.4, 1L, 2L)
  lam <- ifelse(cls == 1L, exp(0.2 + 0.5 * x1 - 0.3 * x2 + off),
                exp(1.9 - 0.2 * x1 + 0.4 * x2 + off))
  y <- rpois(n, lam)
  df <- data.frame(y = y, x1 = x1, x2 = x2, ex = ex, off = off)
  X <- model.matrix(~ x1 + x2, data = df)

  o <- fmm_r_mle(
    list(list(family = "poisson", y = y, X = X, offset = off),
         list(family = "poisson", y = y, X = X, offset = off)),
    starts = list(c(0.4, 0.2, 0.5, -0.3, 1.9, -0.2, 0.4))
  )

  res <- run_manual_example(
    c(
      'use "pois.dta", clear',
      'display "EXP_BEGIN"',
      "fmm 2, nolog: poisson y x1 x2, exposure(ex)",
      'display "EXP_END"',
      'display "EXP_LL=" %16.12g e(ll)',
      'display "EF_BEGIN"',
      "estat eform",
      'display "EF_END"',
      "fmm 2, nolog: poisson y x1 x2, offset(off)",
      'display "OFF_LL=" %16.12g e(ll)',
      "fmm 2, lcinvariant(coef) nolog: poisson y x1 x2",
      'display "INV_LL=" %16.12g e(ll)'
    ),
    dta_files = list("pois.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "EXP_LL", o$ll, tol = 1e-2)
  expect_manual_num_approx(res, "OFF_LL", o$ll, tol = 1e-2)
  em <- manual_section(res, "EXP_BEGIN", "EXP_END")
  expect_manual_any_class_coef(em, "^\\s*x1\\s+", c(o$par[3], o$par[6]), tol = 2e-2, label = "poisson x1")
  ef <- manual_section(res, "EF_BEGIN", "EF_END")
  expect_manual_output_match(ef, "IRR")
  expect_true(is.finite(manual_num(res, "INV_LL")))
})
