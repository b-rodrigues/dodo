# Stata 19 Base Reference Manual — boxcox postestimation
# https://www.stata.com/manuals/rboxcoxpostestimation.pdf
#
# Examples 1–2 continue the NHANES II nhanes2 theta model from [R] boxcox:
#   boxcox bpdiast bmi tcresult, notrans(age sex) model(theta) lrtest
#   predict yhat
#   summarize bpdiast yhat
#   predict resid, residuals
#   predict yhatb, btransform
#   predict yhats
#   summarize bpdiast yhats yhatb
# Manual results include N 10,351, mean(yhat)=81.71406 (sd 5.983486),
# mean(yhatb)=81.08018 (sd 5.95549), with observed bpdiast mean 81.715.

test_that("boxcox postestimation: manual examples 1-2 predictions and summaries", {
  res <- run_manual_example(
    c(
      'use "nhanes2.dta", clear',
      "boxcox bpdiast bmi tcresult, notrans(age sex) model(theta) lrtest",
      "predict yhat",
      "summarize bpdiast yhat",
      "predict resid, residuals",
      "predict yhatb, btransform",
      "predict yhats",
      "summarize bpdiast yhats yhatb"
    ),
    data = "nhanes2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "statistic yhat and option smearing are assumed")
  expect_manual_output_match(res, "option smearing assumed to compute residuals")
  expect_manual_output_match(res, "statistic yhat assumed")

  expect_manual_output_match(res, "bpdiast\\s+10,351\\s+81\\.715\\s+12\\.92722\\s+35\\s+150")
  # R exact MLE (lam=0.6383318, th=0.1988195, ll=-39774.986686) gives
  # yhats mean=81.71415 sd=5.983490, yhatb mean=81.08018 sd=5.955491 min=66.37479;
  # allow <= 1e-5 last-digit rounding.
  expect_manual_output_match(res, "yhat\\s+10,351\\s+81\\.71406\\s+5\\.98348[46]\\s+66\\.93709\\s+110\\.5283")
  expect_manual_output_match(res, "yhats\\s+10,351\\s+81\\.71406\\s+5\\.98348[46]\\s+66\\.93709\\s+110\\.5283")
  expect_manual_output_match(res, "yhatb\\s+10,351\\s+81\\.0801[89]\\s+5\\.955491?\\s+66\\.374(?:79|8)\\s+109\\.7671")
})

test_that("boxcox postestimation: R oracle reproduces smearing and back-transform predictions", {
  d <- haven::read_dta(manual_data_path("nhanes2"))
  y <- as.numeric(d$bpdiast)
  bmi <- d$bmi
  tc <- d$tcresult
  age <- d$age
  sex <- as.numeric(d$sex)
  N <- length(y)
  bc <- function(v, l) if (abs(l) < 1e-10) log(v) else (v^l - 1) / l

  nll_theta <- function(par) {
    lam <- par[1]
    th <- par[2]
    W <- cbind(1, bc(bmi, lam), bc(tc, lam), age, sex)
    fit <- lm.fit(W, bc(y, th))
    s2 <- sum(fit$residuals^2) / N
    -(-N / 2 * (log(2 * pi) + 1 + log(s2)) + (th - 1) * sum(log(y)))
  }
  o <- optim(c(0.5, 0.2), nll_theta, method = "Nelder-Mead",
             control = list(reltol = 1e-12, maxit = 5000))
  expect_equal(o$convergence, 0)
  lam <- o$par[1]
  th <- o$par[2]

  W <- cbind(1, bc(bmi, lam), bc(tc, lam), age, sex)
  fit <- lm.fit(W, bc(y, th))
  res <- fit$residuals
  xb <- as.numeric(W %*% fit$coefficients)

  # Duan smearing: average inverse transform over the empirical error distribution.
  yhat_s <- numeric(N)
  chunk <- 500L
  for (start in seq(1, N, by = chunk)) {
    idx <- start:min(N, start + chunk - 1L)
    vals <- (th * outer(xb[idx], res, "+") + 1)^(1 / th)
    yhat_s[idx] <- rowMeans(vals)
  }
  yhat_b <- (th * xb + 1)^(1 / th)

  expect_equal(c(mean(yhat_s), sd(yhat_s), min(yhat_s), max(yhat_s)),
               c(81.71406, 5.983486, 66.93709, 110.5283), tolerance = 2e-3)
  expect_equal(c(mean(yhat_b), sd(yhat_b), min(yhat_b), max(yhat_b)),
               c(81.08018, 5.95549, 66.37479, 109.7671), tolerance = 2e-3)
  expect_equal(mean(y), 81.715, tolerance = 5e-4)
})
