# Stata 19 Base Reference Manual — cloglog postestimation
# https://www.stata.com/manuals/rcloglogpostestimation.pdf
#
# Example 1 continues `cloglog foreign weight mpg` on auto.dta:
#   predict p
#   summarize foreign p
# Manual: p mean .2928348 (sd .29732), min .0032726, max .9446067.

test_that("cloglog postestimation: manual example 1 predicted probabilities", {
  res <- run_manual_example(
    c(
      'use "auto.dta", clear',
      "cloglog foreign weight mpg",
      "predict p",
      "summarize foreign p"
    )
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "option pr assumed; Pr\\(foreign\\)")
  expect_manual_output_match(res, "foreign\\s+74\\s+\\.2972973\\s+\\.4601885\\s+0\\s+1")
  expect_manual_output_match(res, "p\\s+74\\s+\\.2928348\\s+\\.29732\\s+\\.0032726\\s+\\.9446067")
})

test_that("cloglog postestimation: R oracle reproduces predicted probabilities", {
  d <- manual_auto_df()
  X <- cbind(1, as.numeric(d$weight), as.numeric(d$mpg))
  y <- as.numeric(d$foreign)
  nll <- function(b) {
    eta <- as.numeric(X %*% b)
    p <- 1 - exp(-exp(eta))
    -sum(y * log(p) + (1 - y) * log(1 - p))
  }
  grad <- function(b) {
    eta <- as.numeric(X %*% b)
    lam <- exp(eta)
    p <- 1 - exp(-lam)
    -colSums(X * ifelse(y == 1, lam * (1 - p) / p, -lam))
  }
  fit0 <- glm(y ~ 0 + X, family = binomial(link = "cloglog"))
  o <- optim(unname(coef(fit0)), nll, grad, method = "BFGS",
             control = list(reltol = 1e-15, maxit = 1000))
  expect_equal(o$convergence, 0)
  p <- 1 - exp(-exp(as.numeric(X %*% o$par)))
  expect_equal(c(mean(p), sd(p), min(p), max(p)),
               c(0.2928348, 0.29732, 0.0032726, 0.9446067),
               tolerance = 5e-4)
})
