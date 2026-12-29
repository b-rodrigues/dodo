# Stata 19 Finite Mixture Models Reference Manual — fmm: truncreg
# https://www.stata.com/manuals/fmmfmmtruncreg.pdf
#
# 2-component truncated linear regression mixture with ll(), ul(), and
# offset(), verified against R exact-MLE oracle.

test_that("FMM manual 020 fmm: truncreg matches verified R MLE oracle", {
  set.seed(1920)
  n <- 350L
  x <- rnorm(n)
  off <- rnorm(n, 0, 0.15)
  cls <- ifelse(runif(n) < 0.45, 1L, 2L)
  y <- numeric(n)
  for (i in seq_len(n)) {
    mu <- if (cls[i] == 1L) 0.8 + 0.7 * x[i] + off[i] else 4.2 - 0.6 * x[i] + off[i]
    sd <- if (cls[i] == 1L) 0.7 else 0.8
    repeat {
      v <- rnorm(1L, mu, sd)
      if (v > 0 && v < 6) { y[i] <- v; break }
    }
  }
  ll_v <- rep(0, n)
  ul_v <- rep(6, n)
  df <- data.frame(y = y, x = x, off = off, ll_v = ll_v, ul_v = ul_v)
  X <- model.matrix(~ x, data = df)

  o <- fmm_r_mle(
    list(list(family = "truncreg", y = y, ll = ll_v, ul = ul_v, X = X, offset = off),
         list(family = "truncreg", y = y, ll = ll_v, ul = ul_v, X = X, offset = off)),
    starts = list(c(0.2, 0.8, 0.7, log(0.7), 4.2, -0.6, log(0.8)))
  )

  res <- run_manual_example(
    c(
      'use "trunc.dta", clear',
      "fmm 2, nolog: truncreg y x, ll(0) ul(6) offset(off)",
      'display "SC_LL=" %16.12g e(ll)',
      "fmm 2, nolog: truncreg y x, ll(ll_v) ul(ul_v) offset(off)",
      'display "VAR_LL=" %16.12g e(ll)'
    ),
    dta_files = list("trunc.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "SC_LL", o$ll, tol = 5e-2)
  expect_manual_num_approx(res, "VAR_LL", o$ll, tol = 5e-2)
})
