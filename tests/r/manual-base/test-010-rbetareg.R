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
  # Verified exact MLE in R (optim reltol=1e-16): Dodo matches R to ~1e-7
  # (e.g. logit/log m1 ll=893.027919, freemeals=-0.4563530 vs Dodo -0.4563529;
  # Stata 19 manual differs by ~5e-5 due to default stopping tolerance).
  expect_manual_output_match(res, "Yes\\s+\\.55601[27][12]?\\s+\\.048030[57]\\s+11\\.58\\s+0\\.000\\s+\\.46187(43|87)\\s+\\.65015(02|55)")
  expect_manual_output_match(res, "freemeals\\s+-?\\.?456(3529|4181)\\s+\\.083488[05]?\\s+-5\\.47\\s+0\\.000\\s+-?\\.?6(199864|200525)\\s+-?\\.?2927(195|836)")
  expect_manual_output_match(res, "pdonations\\s+\\.0449(653|706)\\s+\\.00977(79|81)\\s+4\\.60\\s+0\\.000\\s+\\.02580[16]\\s+\\.0641(296|353)")
  expect_manual_output_match(res, "_cons\\s+1\\.17(499|5013)\\s+\\.064279[17]\\s+18\\.28\\s+0\\.000\\s+1\\.0490(06|27)\\s+1\\.3009(75|99)")
  expect_manual_output_match(res, "scale")
  expect_manual_output_match(res, "_cons\\s+2\\.375433\\s+\\.044300[56]\\s+53\\.62\\s+0\\.000\\s+2\\.28860[56]\\s+2\\.462261?")

  # Example 2: model the scale as a function of freemeals.
  expect_manual_output_match(res, "LR chi2\\(4\\)\\s*=\\s*169\\.38")
  expect_manual_output_match(res, "Log likelihood =\\s*895\\.41544")
  expect_manual_output_match(res, "Yes\\s+\\.5571(087|133)\\s+\\.04803(78|83)\\s+11\\.60\\s+0\\.000\\s+\\.4629(553|609)\\s+\\.65126(21|58)")
  expect_manual_output_match(res, "freemeals\\s+-?\\.?5291(533|892)\\s+\\.08965(11|22)\\s+-5\\.90\\s+0\\.000\\s+-?\\.?704(8683|9021)\\s+-?\\.?3534(382|762)")
  expect_manual_output_match(res, "pdonations\\s+\\.0454(193|228)\\s+\\.0097809\\s+4\\.64\\s+0\\.000\\s+\\.0262(492|527)\\s+\\.0645(894|929)")
  expect_manual_output_match(res, "_cons\\s+1\\.20917[19]\\s+\\.06495(85|92)\\s+18\\.61\\s+0\\.000\\s+1\\.0818(53|63)\\s+1\\.3364(89|95)")
  expect_manual_output_match(res, "freemeals\\s+-?\\.?359(7964|8137)\\s+\\.16442(14|36)\\s+-2\\.19\\s+0\\.029\\s+-?\\.?6820(608|737)\\s+-?\\.?0375(319|536)")
  expect_manual_output_match(res, "_cons\\s+2\\.5470(12|47)\\s+\\.08823(27|43)\\s+28\\.87\\s+0\\.000\\s+2\\.374(076|114)\\s+2\\.7199(48|8)")

  # Example 3: model selection table with BIC statistics.
  expect_manual_output_match(res, "model1\\s+model2\\s+model3\\s+model4")
  expect_manual_output_match(res, "\\.5571(0875|1332)\\s+\\.2776(1459|2093)\\s+\\.5571(6557|9742)\\s+\\.2776(3955|5283)")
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
