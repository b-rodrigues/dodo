# Stata 19 Finite Mixture Models Reference Manual — fmm: ivregress
# https://www.stata.com/manuals/fmmfmmivregress.pdf
#
# Joint multivariate normal likelihood for outcome + endogenous covariate
# with correlated errors, verified against R MVN MLE oracle.

test_that("FMM manual 007 fmm: ivregress matches verified R MVN MLE oracle", {
  set.seed(1907)
  n <- 350L
  x1 <- rnorm(n)
  z1 <- rnorm(n)
  z2 <- rnorm(n)
  cls <- ifelse(runif(n) < 0.45, 1L, 2L)
  e1 <- rnorm(n)
  e2 <- rnorm(n)
  # Correlated errors in each class
  u_y2 <- ifelse(cls == 1L, 0.7 * e1, 0.8 * e1)
  u_y  <- ifelse(cls == 1L, 0.4 * e1 + 0.5 * e2, -0.5 * e1 + 0.6 * e2)
  y2 <- ifelse(cls == 1L, -0.5 + 0.6 * x1 + 0.9 * z1 - 0.5 * z2 + u_y2,
               2.0 - 0.4 * x1 - 0.7 * z1 + 0.8 * z2 + u_y2)
  y  <- ifelse(cls == 1L, 1.0 + 0.5 * x1 + 1.2 * y2 + u_y,
               5.0 - 0.6 * x1 - 0.8 * y2 + u_y)
  df <- data.frame(y = y, y2 = y2, x1 = x1, z1 = z1, z2 = z2)

  # R exact MVN MLE for 1-class ivregress
  X_s <- model.matrix(~ x1 + y2, data = df)
  Z_s <- model.matrix(~ x1 + z1 + z2, data = df)
  nll_iv1 <- function(p) {
    b <- p[1:3]; pi_v <- p[4:7]
    l11 <- exp(p[8]); l21 <- p[9]; l22 <- exp(p[10])
    L <- matrix(c(l11, l21, 0, l22), 2, 2)
    Sig <- L %*% t(L)
    e <- cbind(y - as.vector(X_s %*% b), y2 - as.vector(Z_s %*% pi_v))
    Sinv <- solve(Sig)
    logdet <- 2 * (p[8] + p[10])
    quad <- rowSums((e %*% Sinv) * e)
    0.5 * sum(2 * log(2 * pi) + logdet + quad)
  }
  o1 <- nlminb(c(2, 0, 0.2, 1, 0, 0, 0, log(1), 0, log(1)), nll_iv1, control = list(rel.tol = 1e-13))

  # R exact MVN MLE for 2-class ivregress
  nll_iv2 <- function(p) {
    lpi <- c(0, p[1]) - fmm_logsumexp(c(0, p[1]))
    ll_mat <- matrix(0, n, 2)
    for (c in 1:2) {
      off <- 1L + (c - 1L) * 10L
      b <- p[(off + 1):(off + 3)]; pi_v <- p[(off + 4):(off + 7)]
      l11 <- exp(p[off + 8]); l21 <- p[off + 9]; l22 <- exp(p[off + 10])
      L <- matrix(c(l11, l21, 0, l22), 2, 2)
      Sig <- L %*% t(L)
      e <- cbind(y - as.vector(X_s %*% b), y2 - as.vector(Z_s %*% pi_v))
      Sinv <- solve(Sig)
      logdet <- 2 * (p[off + 8] + p[off + 10])
      quad <- rowSums((e %*% Sinv) * e)
      ll_mat[, c] <- lpi[c] - 0.5 * (2 * log(2 * pi) + logdet + quad)
    }
    -sum(fmm_logsumexp(ll_mat))
  }
  p0_iv2 <- c(0.2,
              1.0, 0.5, 1.2, -0.5, 0.6, 0.9, -0.5, log(0.6), 0.3, log(0.5),
              5.0, -0.6, -0.8, 2.0, -0.4, -0.7, 0.8, log(0.7), -0.4, log(0.6))
  o2 <- nlminb(p0_iv2, nll_iv2, control = list(rel.tol = 1e-13, eval.max = 5000, iter.max = 2000))

  res <- run_manual_example(
    c(
      'use "iv.dta", clear',
      "fmm 1, nolog: ivregress y x1 (y2 = z1 z2)",
      'display "IV1_LL=" %16.12g e(ll)',
      'display "IV1_KDV=" %16.12g e(k_dv)',
      'display "IV2_BEGIN"',
      "fmm 2, nolog: ivregress y x1 (y2 = z1 z2)",
      'display "IV2_END"',
      'display "IV2_LL=" %16.12g e(ll)',
      'display "LCM_BEGIN"',
      "estat lcmean",
      'display "LCM_END"'
    ),
    dta_files = list("iv.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "IV1_LL", -o1$objective, tol = 1e-2)
  expect_equal(manual_num(res, "IV1_KDV"), 2)
  expect_manual_num_approx(res, "IV2_LL", -o2$objective, tol = 5e-2)
  iv2 <- manual_section(res, "IV2_BEGIN", "IV2_END")
  expect_manual_output_match(iv2, "cov\\(e\\.y2,e\\.y\\)|cov\\(e\\.y,e\\.y2\\)")
  lcm <- manual_section(res, "LCM_BEGIN", "LCM_END")
  expect_manual_output_match(lcm, "Latent class marginal means")
})
