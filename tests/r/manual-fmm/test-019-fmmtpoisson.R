# Stata 19 Finite Mixture Models Reference Manual — fmm: tpoisson
# https://www.stata.com/manuals/fmmfmmtpoisson.pdf
#
# 2-component left-truncated Poisson mixture with default ll(0), custom ll(#),
# ll(varname), exposure(), and offset(), verified against R exact-MLE oracle.

test_that("FMM manual 019 fmm: tpoisson matches verified R MLE oracle", {
  set.seed(1919)
  n <- 350L
  x <- rnorm(n)
  ex <- runif(n, 0.7, 2.0)
  off <- log(ex)
  cls <- ifelse(runif(n) < 0.45, 1L, 2L)
  rtpois <- function(m, lam, L = 0) {
    out <- integer(m)
    for (i in seq_len(m)) {
      repeat {
        v <- rpois(1L, lam[i])
        if (v > L) { out[i] <- v; break }
      }
    }
    out
  }
  lam <- ifelse(cls == 1L, exp(0.2 + 0.4 * x + off), exp(2.0 - 0.3 * x + off))
  y <- rtpois(n, lam, L = 0)
  y2 <- rtpois(n, lam, L = 1)
  df <- data.frame(y = y, y2 = y2, x = x, ex = ex, off = off, lv = rep(1, n))
  X <- model.matrix(~ x, data = df)

  o0 <- fmm_r_mle(
    list(list(family = "tpoisson", y = y, ll = rep(0, n), X = X, offset = off),
         list(family = "tpoisson", y = y, ll = rep(0, n), X = X, offset = off)),
    starts = list(c(0.2, 0.2, 0.4, 2.0, -0.3))
  )
  o1 <- fmm_r_mle(
    list(list(family = "tpoisson", y = y2, ll = rep(1, n), X = X),
         list(family = "tpoisson", y = y2, ll = rep(1, n), X = X)),
    starts = list(c(0.2, 0.4, 0.4, 2.2, -0.3))
  )

  res <- run_manual_example(
    c(
      'use "tpois.dta", clear',
      "fmm 2, nolog: tpoisson y x, exposure(ex)",
      'display "LL0_EXP=" %16.12g e(ll)',
      "fmm 2, nolog: tpoisson y x, ll(0) offset(off)",
      'display "LL0_OFF=" %16.12g e(ll)',
      "fmm 2, nolog: tpoisson y2 x, ll(1)",
      'display "LL1_SC=" %16.12g e(ll)',
      "fmm 2, nolog: tpoisson y2 x, ll(lv)",
      'display "LL1_VAR=" %16.12g e(ll)'
    ),
    dta_files = list("tpois.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "LL0_EXP", o0$ll, tol = 5e-2)
  expect_manual_num_approx(res, "LL0_OFF", o0$ll, tol = 5e-2)
  expect_manual_num_approx(res, "LL1_SC", o1$ll, tol = 5e-2)
  expect_manual_num_approx(res, "LL1_VAR", o1$ll, tol = 5e-2)
})
