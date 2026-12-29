# Stata 19 Finite Mixture Models Reference Manual — fmm: tobit
# https://www.stata.com/manuals/fmmfmmtobit.pdf
#
# 2-component Tobit regression mixture with scalar & variable ll()/ul()
# censoring limits and offset(), verified against R exact-MLE oracle.

test_that("FMM manual 018 fmm: tobit matches verified R MLE oracle", {
  set.seed(1918)
  n <- 350L
  x <- rnorm(n)
  off <- rnorm(n, 0, 0.15)
  cls <- ifelse(runif(n) < 0.45, 1L, 2L)
  ystar <- ifelse(cls == 1L, 0.2 + 1.0 * x + off + rnorm(n, 0, 0.7),
                  4.0 - 0.8 * x + off + rnorm(n, 0, 0.8))
  y <- pmin(pmax(ystar, 0), 5)
  ll_v <- rep(0, n)
  ul_v <- rep(5, n)
  df <- data.frame(y = y, x = x, off = off, ll_v = ll_v, ul_v = ul_v)
  X <- model.matrix(~ x, data = df)

  o <- fmm_r_mle(
    list(list(family = "tobit", y = y, ll = ll_v, ul = ul_v, X = X, offset = off),
         list(family = "tobit", y = y, ll = ll_v, ul = ul_v, X = X, offset = off)),
    starts = list(c(0.2, 0.2, 1.0, log(0.7), 4.0, -0.8, log(0.8)))
  )

  res <- run_manual_example(
    c(
      'use "tobit.dta", clear',
      'display "SC_BEGIN"',
      "fmm 2, nolog: tobit y x, ll(0) ul(5) offset(off)",
      'display "SC_END"',
      'display "SC_LL=" %16.12g e(ll)',
      "fmm 2, nolog: tobit y x, ll(ll_v) ul(ul_v) offset(off)",
      'display "VAR_LL=" %16.12g e(ll)'
    ),
    dta_files = list("tobit.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "SC_LL", o$ll, tol = 2e-2)
  expect_manual_num_approx(res, "VAR_LL", o$ll, tol = 2e-2)
  sc <- manual_section(res, "SC_BEGIN", "SC_END")
  expect_manual_any_class_coef(sc, "^\\s*x\\s+", c(o$par[3], o$par[6]), tol = 2e-2, label = "tobit x")
})
