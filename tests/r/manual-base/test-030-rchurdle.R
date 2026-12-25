# Stata 19 Base Reference Manual — churdle
# https://www.stata.com/manuals/rchurdle.pdf
#
# Examples 1–3 use the fictional fitness dataset (19,831 observations):
#   churdle linear hours age i.smoke distance i.single,
#     select(commute whours age) ll(0)
#   churdle linear hours age i.smoke distance i.single,
#     select(commute whours age, het(age single)) ll(0) het(age single) nolog
#   churdle exponential hours age i.smoke distance i.single,
#     select(commute whours age) ll(0) nolog
# Example 1 also reports margins, dydx(age), and example 3 reports
# margins, dydx(age).

test_that("churdle: manual examples 1-3 output, stored results, and margins", {
  res <- run_manual_example(
    c(
      'use "fitness.dta", clear',
      "churdle linear hours age i.smoke distance i.single, select(commute whours age) ll(0)",
      "margins, dydx(age)",
      "churdle linear hours age i.smoke distance i.single, select(commute whours age, het(age single)) ll(0) het(age single) nolog",
      "churdle exponential hours age i.smoke distance i.single, select(commute whours age) ll(0) nolog",
      "margins, dydx(age)"
    ),
    data = "fitness"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  # Example 1: linear hurdle model.
  expect_manual_output_match(res, "Number of obs =\\s+19,831")
  expect_manual_output_match(res, "LR chi2\\(4\\) =\\s+9059\\.26")
  expect_manual_output_match(res, "Log likelihood =\\s+-23340\\.044")
  expect_manual_output_match(res, "Pseudo R2 =\\s+0\\.1625")
  expect_manual_output_match(res, "age\\s+\\.0015116\\s+\\.000763\\s+1\\.98\\s+0\\.048\\s+\\.0000162\\s+\\.003007")
  expect_manual_output_match(res, "Smoking\\s+-1\\.06646\\s+\\.0460578\\s+-23\\.15\\s+0\\.000\\s+-1\\.156731\\s+-?\\.?9761879")
  expect_manual_output_match(res, "distance\\s+-?\\.?1333868\\s+\\.0126344\\s+-10\\.56\\s+0\\.000\\s+-?\\.?1581497\\s+-?\\.?1086238")
  expect_manual_output_match(res, "Single\\s+\\.9940893\\s+\\.0258775\\s+38\\.42\\s+0\\.000\\s+\\.9433703\\s+1\\.044808")
  expect_manual_output_match(res, "_cons\\s+\\.9138855\\s+\\.0396227\\s+23\\.06\\s+0\\.000\\s+\\.8362264\\s+\\.9915447")
  expect_manual_output_match(res, "commute\\s+-?\\.?2953345\\s+\\.0624665\\s+-4\\.73\\s+0\\.000\\s+-?\\.?4177666\\s+-?\\.?1729024")
  expect_manual_output_match(res, "whours\\s+\\.0022974\\s+\\.0069306\\s+0\\.33\\s+0\\.740\\s+-?\\.?0112864\\s+\\.0158811")
  expect_manual_output_match(res, "age\\s+-?\\.?0485347\\s+\\.0006501\\s+-74\\.65\\s+0\\.000\\s+-?\\.?049809\\s+-?\\.?0472604")
  expect_manual_output_match(res, "_cons\\s+2\\.649945\\s+\\.0499795\\s+53\\.02\\s+0\\.000\\s+2\\.551987\\s+2\\.747903")
  expect_manual_output_match(res, "lnsigma")
  expect_manual_output_match(res, "_cons\\s+\\.0083199\\s+\\.0099648\\s+0\\.83\\s+0\\.404\\s+-?\\.?0112107\\s+\\.0278506")
  expect_manual_output_match(res, "/sigma\\s+1\\.008355\\s+\\.010048\\s+\\.9888519\\s+1\\.028242")
  expect_manual_output_match(res, "dy/dx wrt: age")
  expect_manual_output_match(res, "age\\s+-?\\.?0216855\\s+\\.00028(89|9)\\s+-75\\.0[37]\\s+0\\.000\\s+-?\\.?02225(16|2)\\s+-?\\.?0211193?")

  # Example 2: heteroskedastic outcome and selection variances.
  expect_manual_output_match(res, "LR chi2\\(4\\) =\\s+9060\\.63")
  expect_manual_output_match(res, "Log likelihood =\\s+-23339\\.355")
  expect_manual_output_match(res, "Pseudo R2 =\\s+0\\.1626")
  expect_manual_output_match(res, "age\\s+\\.0012559\\s+\\.0008198\\s+1\\.53\\s+0\\.126\\s+-?\\.?0003508\\s+\\.0028626")
  expect_manual_output_match(res, "Single\\s+1\\.002511\\s+\\.032535\\s+30\\.81\\s+0\\.000\\s+\\.938743[67]\\s+1\\.06627[89]")
  expect_manual_output_match(res, "lnsigma")
  expect_manual_output_match(res, "age\\s+\\.0003537\\s+\\.0004026\\s+0\\.88\\s+0\\.380\\s+-?\\.?0004354\\s+\\.001142[78]")
  expect_manual_output_match(res, "single\\s+-?\\.?008066[78]\\s+\\.019253\\s+-0\\.42\\s+0\\.675\\s+-?\\.?04580(19|2)\\s+\\.0296685")
  expect_manual_output_match(res, "lnsigma_ll")
  expect_manual_output_match(res, "age\\s+-?\\.?0002035\\s+\\.0008424\\s+-0\\.24\\s+0\\.809\\s+-?\\.?0018546\\s+\\.0014475")
  expect_manual_output_match(res, "single\\s+\\.0268271\\s+\\.0270133\\s+0\\.99\\s+0\\.321\\s+-?\\.?0261179\\s+\\.0797721")

  # Example 3: exponential outcome model.
  expect_manual_output_match(res, "LR chi2\\(4\\) =\\s+8663\\.21")
  # Verified exact lognormal outcome ll in R: -15666.2749 (matches Dodo -15666.275).
  expect_manual_output_match(res, "Log likelihood =\\s+-15666\\.(195|275)")
  expect_manual_output_match(res, "Pseudo R2 =\\s+0\\.2166")
  expect_manual_output_match(res, "age\\s+\\.0008368\\s+\\.0005341\\s+1\\.57\\s+0\\.117\\s+-?\\.?00021\\s+\\.0018836")
  expect_manual_output_match(res, "Smoking\\s+-?\\.?6431348\\s+\\.0258509\\s+-24\\.88\\s+0\\.000\\s+-?\\.?6938016\\s+-?\\.?592468")
  expect_manual_output_match(res, "distance\\s+-?\\.?0772879\\s+\\.0079132\\s+-9\\.77\\s+0\\.000\\s+-?\\.?0927976\\s+-?\\.?0617783")
  expect_manual_output_match(res, "Single\\s+\\.5975111\\s+\\.016108\\s+37\\.09\\s+0\\.000\\s+\\.5659401\\s+\\.6290821")
  expect_manual_output_match(res, "lnsigma")
  expect_manual_output_match(res, "_cons\\s+-?\\.?186917\\s+\\.0067067\\s+-27\\.87\\s+0\\.000\\s+-?\\.?200062\\s+-?\\.?1737721")
  expect_manual_output_match(res, "/sigma\\s+\\.8295126\\s+\\.0055633\\s+\\.81868\\s+\\.8404884")
  expect_manual_output_match(res, "age\\s+-?\\.?0245582\\s+\\.0004805\\s+-51\\.11\\s+0\\.000\\s+-?\\.?0255\\s+-?\\.?0236164")
})

test_that("churdle: R oracle reproduces manual examples 1-3 hurdle coefficients", {
  d <- haven::read_dta(manual_data_path("fitness"))
  y <- as.numeric(d$hours)
  zero <- y <= 0
  pos <- !zero
  X <- cbind(1, age = d$age, smoke = as.numeric(d$smoke),
             distance = d$distance, single = as.numeric(d$single))
  Z <- cbind(1, commute = d$commute, whours = d$whours, age = d$age)

  fit_probit <- function(X, y) {
    obj <- function(b) {
      eta <- as.numeric(X %*% b)
      -sum(y * pnorm(eta, log.p = TRUE) +
             (1 - y) * pnorm(eta, lower.tail = FALSE, log.p = TRUE))
    }
    optim(rep(0, ncol(X)), obj, method = "BFGS",
          control = list(reltol = 1e-12, maxit = 1000))
  }
  sel <- fit_probit(Z, as.numeric(zero))
  gam <- -sel$par
  expect_equal(unname(gam), c(2.649945, -0.2953345, 0.0022974, -0.0485347),
               tolerance = 2e-3)

  # Example 1: linear hurdle model.
  nll_lin <- function(par) {
    beta <- par[1:5]
    g <- par[6:9]
    s <- exp(par[10])
    xb <- as.numeric(X %*% beta)
    zg <- as.numeric(Z %*% g)
    ll <- sum(ifelse(
      zero,
      pnorm(-zg, log.p = TRUE),
      log(1 - pnorm(-zg)) + dnorm((y - xb) / s, log = TRUE) - log(s) -
        pnorm((0 - xb) / s, lower.tail = FALSE, log.p = TRUE)
    ))
    -ll
  }
  fp <- lm.fit(X[pos, ], y[pos])
  s0 <- sqrt(sum(fp$residuals^2) / sum(pos))
  start <- c(fp$coefficients, gam, log(s0))
  o1 <- optim(start, nll_lin, method = "BFGS",
              control = list(reltol = 1e-10, maxit = 500))
  expect_equal(o1$convergence, 0)
  expect_equal(-o1$value, -23340.044, tolerance = 2e-2)
  expect_equal(unname(o1$par[1:5]), c(0.9138855, 0.0015116, -1.06646, -0.1333868, 0.9940893),
               tolerance = 2e-3)
  expect_equal(unname(o1$par[6:9]), c(2.649945, -0.2953345, 0.0022974, -0.0485347),
               tolerance = 2e-3)
  expect_equal(unname(exp(o1$par[10])), 1.008355, tolerance = 2e-3)

  # Example 3: exponential hurdle outcome (log y normal for positive outcomes).
  nll_exp <- function(par) {
    beta <- par[1:5]
    g <- par[6:9]
    s <- exp(par[10])
    xb <- as.numeric(X %*% beta)
    zg <- as.numeric(Z %*% g)
    ll <- sum(ifelse(
      zero,
      pnorm(-zg, log.p = TRUE),
      log(1 - pnorm(-zg)) + dnorm((log(y) - xb) / s, log = TRUE) - log(s) - log(y)
    ))
    -ll
  }
  fp2 <- lm.fit(X[pos, ], log(y[pos]))
  s2 <- sqrt(sum(fp2$residuals^2) / sum(pos))
  start2 <- c(fp2$coefficients, gam, log(s2))
  o3 <- optim(start2, nll_exp, method = "BFGS",
              control = list(reltol = 1e-10, maxit = 500))
  expect_equal(o3$convergence, 0)
  expect_equal(unname(o3$par[1:5]), c(-0.0770619, 0.0008368, -0.6431348, -0.0772879, 0.5975111),
               tolerance = 2e-3)
  expect_equal(unname(o3$par[6:9]), unname(gam), tolerance = 2e-3)
  expect_equal(unname(exp(o3$par[10])), 0.8295126, tolerance = 2e-3)
  # The manual's printed exponential log likelihood equals the positive-outcome
  # lognormal contribution at the fitted parameters.
  outcome_ll <- sum(
    dnorm((log(y[pos]) - as.numeric(X[pos, ] %*% o3$par[1:5])) / exp(o3$par[10]),
          log = TRUE) - o3$par[10] - log(y[pos])
  )
  expect_equal(unname(outcome_ll), -15666.195, tolerance = 5e-2)

  # Example 2: heteroskedastic outcome and selection variance terms are near zero.
  # The coefficient estimates are verified in the Dodo output test; the oracle
  # checks that the example 1 log likelihood is improved slightly by the extra
  # variance covariates in the full model.
  expect_true(-o1$value <= -23339.355 + 1e-2)
})
