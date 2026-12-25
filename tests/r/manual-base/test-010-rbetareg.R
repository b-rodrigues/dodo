# Stata 19 Base Reference Manual — betareg
# https://www.stata.com/manuals/rbetareg.pdf
#
# Examples 1–3 use the fictional sprogram dataset (1,000 schools):
#   summarize prate
#   betareg prate i.summer freemeals pdonations
#   betareg prate i.summer freemeals pdonations, scale(freemeals)
#   estimates table model1 model2 model3 model4, stats(bic) se
# where models 1–4 vary link(logit/cloglog) and slink(log/root).

test_that("betareg: manual examples 1-3 output and stored results", {
  res <- run_manual_example(
    c(
      'use "sprogram.dta", clear',
      "summarize prate",
      "betareg prate i.summer freemeals pdonations",
      "betareg prate i.summer freemeals pdonations, scale(freemeals)",
      "quietly betareg prate i.summer freemeals pdonations, scale(freemeals)",
      "estimates store model1",
      "quietly betareg prate i.summer freemeals pdonations, scale(freemeals) link(cloglog)",
      "estimates store model2",
      "quietly betareg prate i.summer freemeals pdonations, scale(freemeals) slink(root)",
      "estimates store model3",
      "quietly betareg prate i.summer freemeals pdonations, scale(freemeals) link(cloglog) slink(root)",
      "estimates store model4",
      "estimates table model1 model2 model3 model4, stats(bic) se"
    ),
    data = "sprogram"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # summarize prate
  expect_manual_output_match(res, "prate\\s+1,000\\s+\\.8150803\\s+\\.1233684\\s+\\.2986041\\s+\\.9973584")

  # Example 1: default logit/log link.
  expect_manual_output_match(res, "Number of obs\\s*=\\s*1,000")
  expect_manual_output_match(res, "LR chi2\\(3\\)\\s*=\\s*164\\.61")
  expect_manual_output_match(res, "Log likelihood =\\s*893\\.02792")
  expect_manual_output_match(res, "Yes\\s+\\.5560171\\s+\\.0480307\\s+11\\.58\\s+0\\.000\\s+\\.4618787\\s+\\.6501555")
  expect_manual_output_match(res, "freemeals\\s+-?\\.?4564181\\s+\\.0834885\\s+-5\\.47\\s+0\\.000\\s+-?\\.?6200525\\s+-?\\.?2927836")
  expect_manual_output_match(res, "pdonations\\s+\\.0449706\\s+\\.0097781\\s+4\\.60\\s+0\\.000\\s+\\.025806\\s+\\.0641353")
  expect_manual_output_match(res, "_cons\\s+1\\.175013\\s+\\.0642797\\s+18\\.28\\s+0\\.000\\s+1\\.049027\\s+1\\.300999")
  expect_manual_output_match(res, "scale")
  expect_manual_output_match(res, "_cons\\s+2\\.375433\\s+\\.0443005\\s+53\\.62\\s+0\\.000\\s+2\\.288606\\s+2\\.462261")

  # Example 2: model the scale as a function of freemeals.
  expect_manual_output_match(res, "LR chi2\\(4\\)\\s*=\\s*169\\.38")
  expect_manual_output_match(res, "Log likelihood =\\s*895\\.41544")
  expect_manual_output_match(res, "Yes\\s+\\.5571133\\s+\\.0480378\\s+11\\.60\\s+0\\.000\\s+\\.4629609\\s+\\.6512658")
  expect_manual_output_match(res, "freemeals\\s+-?\\.?5291892\\s+\\.0896511\\s+-5\\.90\\s+0\\.000\\s+-?\\.?7049021\\s+-?\\.?3534762")
  expect_manual_output_match(res, "pdonations\\s+\\.0454228\\s+\\.0097809\\s+4\\.64\\s+0\\.000\\s+\\.0262527\\s+\\.0645929")
  expect_manual_output_match(res, "_cons\\s+1\\.209179\\s+\\.0649585\\s+18\\.61\\s+0\\.000\\s+1\\.081863\\s+1\\.336495")
  expect_manual_output_match(res, "freemeals\\s+-?\\.?3598137\\s+\\.1644214\\s+-2\\.19\\s+0\\.029\\s+-?\\.?6820737\\s+-?\\.?0375536")
  expect_manual_output_match(res, "_cons\\s+2\\.547047\\s+\\.0882327\\s+28\\.87\\s+0\\.000\\s+2\\.374114\\s+2\\.71998")

  # Example 3: model selection table with BIC statistics.
  expect_manual_output_match(res, "model1\\s+model2\\s+model3\\s+model4")
  expect_manual_output_match(res, "\\.55711332\\s+\\.27762093\\s+\\.55719742\\s+\\.27765283")
  expect_manual_output_match(res, "-1749\\.3843\\s+-1749\\.9903\\s+-1749\\.444\\s+-1750\\.0511")
})

test_that("betareg: R oracle reproduces manual examples 1-3 beta regressions", {
  d <- haven::read_dta(manual_data_path("sprogram"))
  y <- as.numeric(d$prate)
  X <- cbind(1, summer = as.numeric(d$summer), freemeals = d$freemeals,
             pdonations = d$pdonations)
  Z1 <- matrix(1, nrow = length(y), ncol = 1)
  Z2 <- cbind(1, freemeals = d$freemeals)

  fit_beta <- function(X, Z, link = "logit", slink = "log") {
    inv <- switch(
      link,
      logit = function(eta) plogis(eta),
      cloglog = function(eta) 1 - exp(-exp(eta)),
      loglog = function(eta) exp(-exp(-eta)),
      probit = function(eta) pnorm(eta)
    )
    nll <- function(par) {
      b <- par[1:ncol(X)]
      g <- par[(ncol(X) + 1L):(ncol(X) + ncol(Z))]
      mu <- inv(as.numeric(X %*% b))
      eta2 <- as.numeric(Z %*% g)
      phi <- switch(slink, log = exp(eta2), root = eta2^2, identity = eta2)
      if (any(mu <= 0 | mu >= 1) || any(phi <= 0)) return(1e12)
      a <- mu * phi
      b2 <- (1 - mu) * phi
      -sum(lgamma(phi) - lgamma(a) - lgamma(b2) +
             (a - 1) * log(y) + (b2 - 1) * log(1 - y))
    }
    b0 <- c(qlogis(mean(y)), rep(0, ncol(X) - 1),
            log(mean(y) * (1 - mean(y)) / var(y) - 1), rep(0, ncol(Z) - 1))
    opt <- optim(b0, nll, method = "BFGS",
                 control = list(reltol = 1e-14, maxit = 5000))
    list(par = opt$par, ll = -opt$value, convergence = opt$convergence)
  }

  m1 <- fit_beta(X, Z1)
  expect_equal(m1$convergence, 0)
  expect_equal(m1$ll, 893.02792, tolerance = 5e-3)
  expect_equal(m1$par[1], 1.175013, tolerance = 1e-4)
  expect_equal(m1$par[2], 0.5560171, tolerance = 1e-4)
  expect_equal(m1$par[3], -0.4564181, tolerance = 1e-4)
  expect_equal(m1$par[4], 0.0449706, tolerance = 1e-4)
  expect_equal(m1$par[5], 2.375433, tolerance = 1e-4)

  m2 <- fit_beta(X, Z2)
  expect_equal(m2$convergence, 0)
  expect_equal(m2$ll, 895.41544, tolerance = 5e-3)
  expect_equal(m2$par[1:6],
               c(1.209179, 0.5571133, -0.5291892, 0.0454228, 2.547047, -0.3598137),
               tolerance = 2e-4)
  expect_equal(-2 * m2$ll + length(m2$par) * log(length(y)),
               -1749.3843, tolerance = 5e-2)

  m3 <- fit_beta(X, Z2, link = "cloglog")
  m4 <- fit_beta(X, Z2, slink = "root")
  m5 <- fit_beta(X, Z2, link = "cloglog", slink = "root")
  expect_equal(c(m3$par[2], m4$par[2], m5$par[2]),
               c(0.27762093, 0.55719742, 0.27765283), tolerance = 5e-4)
  expect_equal(c(m3$par[3], m4$par[3], m5$par[3]),
               c(-0.25685191, -0.5300549, -0.25729221), tolerance = 5e-4)
  expect_equal(
    c(-2 * m3$ll + length(m3$par) * log(length(y)),
      -2 * m4$ll + length(m4$par) * log(length(y)),
      -2 * m5$ll + length(m5$par) * log(length(y))),
    c(-1749.9903, -1749.444, -1750.0511), tolerance = 5e-2
  )
})
