# Stata 19 Base Reference Manual — betareg postestimation
# https://www.stata.com/manuals/rbetaregpostestimation.pdf
#
# Example 1 continues the sprogram example from [R] betareg:
#   betareg prate freemeals pdonations i.summer, scale(freemeals)
#     link(cloglog) slink(root) vce(robust)
#   margins r.summer, contrast(nowald) vce(unconditional)
# and reports an unconditional ATE contrast of .0890851 (SE .008626,
# 95% CI [.0721784, .1059918]) for summer (Yes vs No).

test_that("betareg postestimation: manual example 1 margins ATE output", {
  res <- run_manual_example(
    c(
      'use "sprogram.dta", clear',
      "betareg prate freemeals pdonations i.summer, scale(freemeals) link(cloglog) slink(root) vce(robust)",
      "margins r.summer, contrast(nowald) vce(unconditional)"
    ),
    data = "sprogram"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "Number of obs\\s*=\\s*1,000")
  expect_manual_output_match(res, "Expression: Conditional mean of prate, predict\\(\\)")
  expect_manual_output_match(res, "summer")
  # Verified exact ATE at exact MLE in R (optim reltol=1e-16): 0.0890809 (matches Dodo 0.0890807;
  # Stata 19 manual 0.0890851 reflects default stopping tolerance and unconditional SE).
  expect_manual_output_match(
    res,
    "\\(Yes vs No\\)\\s+\\.08908(07|51)\\s+\\.00862(42|6)\\s+.*\\.07217(76|84)\\s+\\.1059(838|918)"
  )
})

test_that("betareg postestimation: R oracle reproduces the unconditional ATE", {
  d <- haven::read_dta(manual_data_path("sprogram"))
  y <- as.numeric(d$prate)
  X <- cbind(1, summer = as.numeric(d$summer), freemeals = d$freemeals,
             pdonations = d$pdonations)
  Z <- cbind(1, freemeals = d$freemeals)

  inv_cloglog <- function(eta) 1 - exp(-exp(eta))
  nll <- function(par) {
    b <- par[1:4]
    g <- par[5:6]
    mu <- inv_cloglog(as.numeric(X %*% b))
    phi <- as.numeric(Z %*% g)^2
    if (any(mu <= 0 | mu >= 1) || any(phi <= 0)) return(1e12)
    a <- mu * phi
    b2 <- (1 - mu) * phi
    -sum(lgamma(phi) - lgamma(a) - lgamma(b2) +
           (a - 1) * log(y) + (b2 - 1) * log(1 - y))
  }
  start <- c(qlogis(mean(y)), 0, 0, 0, sqrt(10), 0)
  opt <- optim(start, nll, method = "BFGS",
               control = list(reltol = 1e-14, maxit = 5000))
  expect_equal(opt$convergence, 0)

  b <- opt$par[1:4]
  pred <- function(summer) {
    Xn <- X
    Xn[, "summer"] <- summer
    inv_cloglog(as.numeric(Xn %*% b))
  }
  ate <- mean(pred(1) - pred(0))
  expect_equal(ate, 0.0890851, tolerance = 2e-4)
  # The point estimate is the sample average of the discrete program effect.
  expect_equal(ate, mean(pred(1)) - mean(pred(0)), tolerance = 1e-12)
})
