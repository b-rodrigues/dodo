# Stata 19 Finite Mixture Models Reference Manual — fmm: mlogit
# https://www.stata.com/manuals/fmmfmmmlogit.pdf
#
# 2-component multinomial logistic regression mixture with baseoutcome(#),
# e(k_out1), e(out1), estat eform (RRR), estat lcmean, and predict outcome().

test_that("FMM manual 009 fmm: mlogit matches verified R MLE oracle", {
  set.seed(1909)
  n <- 800L
  x1 <- rnorm(n)
  z1 <- rnorm(n)
  cls <- ifelse(runif(n) < fmm_invlogit(2.5 * z1), 2L, 1L)
  y <- integer(n)
  for (i in seq_len(n)) {
    if (cls[i] == 1L) {
      lp <- c(0, -0.5 + 1.1 * x1[i], -0.9 - 0.9 * x1[i])
    } else {
      lp <- c(0, 0.8 - 1.0 * x1[i], 0.4 + 0.9 * x1[i])
    }
    p <- exp(lp - fmm_logsumexp(lp))
    y[i] <- sample(c(1L, 2L, 3L), 1L, prob = p)
  }
  df <- data.frame(y = y, x1 = x1, z1 = z1)
  X <- model.matrix(~ x1, data = df)
  Z <- model.matrix(~ z1, data = df)

  nll_ml1 <- function(p) {
    l1 <- rep(0, n)
    l2 <- as.vector(X %*% p[1:2])
    l3 <- as.vector(X %*% p[3:4])
    lse <- fmm_logsumexp(cbind(l1, l2, l3))
    chosen <- cbind(l1, l2, l3)[cbind(seq_len(n), y)]
    -sum(chosen - lse)
  }
  o1 <- nlminb(rep(0, 4), nll_ml1, control = list(rel.tol = 1e-13))

  nll_ml2 <- function(p) {
    g <- cbind(0, as.vector(Z %*% p[1:2]))
    lpi <- g - fmm_logsumexp(g)
    ll_mat <- matrix(0, n, 2)
    for (c in 1:2) {
      off <- 2L + (c - 1L) * 4L
      l1 <- rep(0, n)
      l2 <- as.vector(X %*% p[(off + 1):(off + 2)])
      l3 <- as.vector(X %*% p[(off + 3):(off + 4)])
      lse <- fmm_logsumexp(cbind(l1, l2, l3))
      chosen <- cbind(l1, l2, l3)[cbind(seq_len(n), y)]
      ll_mat[, c] <- lpi[, c] + chosen - lse
    }
    -sum(fmm_logsumexp(ll_mat))
  }
  o2 <- nlminb(c(0, 2.5, -0.5, 1.1, -0.9, -0.9, 0.8, -1.0, 0.4, 0.9), nll_ml2,
               control = list(rel.tol = 1e-13, eval.max = 5000, iter.max = 2000))

  res <- run_manual_example(
    c(
      'use "mlog.dta", clear',
      "fmm 1, nolog: mlogit y x1, baseoutcome(1)",
      'display "M1_LL=" %16.12g e(ll)',
      'display "M1_KOUT=" %16.12g e(k_out1)',
      'display "M2_BEGIN"',
      "fmm 2, lcprob(z1) nolog: mlogit y x1, baseoutcome(1)",
      'display "M2_END"',
      'display "M2_LL=" %16.12g e(ll)',
      'display "M2_OUT2=" %16.12g el(e(out1),1,2)',
      'display "EF_BEGIN"',
      "estat eform",
      'display "EF_END"',
      'display "LCM_BEGIN"',
      "estat lcmean",
      'display "LCM_END"',
      "predict p_o2_c1, mu outcome(y 2) class(1)",
      "summarize p_o2_c1",
      'display "P_MEAN=" %16.12g r(mean)',
      "fmm 2, nolog: mlogit y x1, baseoutcome(1)",
      'display "PLAIN_LL=" %16.12g e(ll)'
    ),
    dta_files = list("mlog.dta" = df)
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "M1_LL", -o1$objective, tol = 1e-3)
  expect_equal(manual_num(res, "M1_KOUT"), 3)
  expect_manual_num_approx(res, "M2_LL", -o2$objective, tol = 1e-2)
  expect_equal(manual_num(res, "M2_OUT2"), 2)
  ef <- manual_section(res, "EF_BEGIN", "EF_END")
  expect_manual_output_match(ef, "RRR")
  lcm <- manual_section(res, "LCM_BEGIN", "LCM_END")
  expect_manual_output_match(lcm, "Latent class marginal means")
  pm <- manual_num(res, "P_MEAN")
  expect_true(is.finite(pm) && pm >= 0 && pm <= 1)
  expect_true(is.finite(manual_num(res, "PLAIN_LL")))
})
