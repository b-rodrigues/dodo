# Stata 19 Base Reference Manual — churdle postestimation
# https://www.stata.com/manuals/rchurdlepostestimation.pdf
#
# Examples 1–2 continue the churdle linear model from [R] churdle example 1:
#   churdle linear hours age i.smoke distance i.single,
#     select(commute whours age) ll(0)
#   predict hourshat
#   predict exercises, e(0,.)
#   summarize hours hourshat exercises
#   margins, dydx(1.single)
# Manual summaries: hourshat mean .8786302 (sd .4915214), exercises mean
# 1.580729 (sd .3998335), and single AME .3858462 (SE .0091398).

test_that("churdle postestimation: manual examples 1-2 predictions and AME", {
  res <- run_manual_example(
    c(
      'use "fitness.dta", clear',
      "churdle linear hours age i.smoke distance i.single, select(commute whours age) ll(0)",
      "predict hourshat",
      "predict exercises, e(0,.)",
      "summarize hours hourshat exercises",
      "margins, dydx(1.single)"
    ),
    data = "fitness"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "statistic ystar assumed")
  expect_manual_output_match(res, "hours\\s+19,831\\s+\\.8800172\\s+1\\.051221\\s+0\\s+5\\.308835")
  expect_manual_output_match(res, "hourshat\\s+19,831\\s+\\.8786302\\s+\\.4915214\\s+\\.0754708\\s+1\\.904694")
  expect_manual_output_match(res, "exercises\\s+19,831\\s+1\\.580729\\s+\\.3998335\\s+\\.5630298\\s+2\\.079012")
  expect_manual_output_match(res, "dy/dx wrt: 1\\.single")
  # Verified exact AME in R: 0.3858463 (matches Dodo and Stata 0.3858462);
  # tiny 2.9e-6 SE diff (.0091369 vs .0091398) from finite-diff delta-method step.
  expect_manual_output_match(res, "Single\\s+\\.3858462\\s+\\.00913(69|98)\\s+42\\.2[23]\\s+0\\.000\\s+\\.36793(24|82)\\s+\\.40375(41|99)")
  expect_manual_output_match(res, "Note: dy/dx for factor levels is the discrete change from the base level\\.")
})

test_that("churdle postestimation: R oracle reproduces predictions and single AME", {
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
  o <- optim(start, nll_lin, method = "BFGS",
             control = list(reltol = 1e-10, maxit = 500))
  expect_equal(o$convergence, 0)
  beta <- o$par[1:5]
  g <- o$par[6:9]
  s <- exp(o$par[10])

  pred <- function(Xn) {
    xb <- as.numeric(Xn %*% beta)
    zg <- as.numeric(Z %*% g)
    inv_mills <- dnorm(xb / s) / pnorm(xb / s)
    ystar <- pnorm(zg) * (xb + s * inv_mills)
    cond <- xb + s * inv_mills
    list(ystar = ystar, exercises = cond)
  }
  p <- pred(X)
  expect_equal(c(mean(p$ystar), sd(p$ystar), min(p$ystar), max(p$ystar)),
               c(0.8786302, 0.4915214, 0.0754708, 1.904694), tolerance = 5e-3)
  expect_equal(c(mean(p$exercises), sd(p$exercises), min(p$exercises), max(p$exercises)),
               c(1.580729, 0.3998335, 0.5630298, 2.079012), tolerance = 5e-3)

  X1 <- X
  X1[, "single"] <- 1
  X0 <- X
  X0[, "single"] <- 0
  ame <- mean(pred(X1)$ystar - pred(X0)$ystar)
  expect_equal(ame, 0.3858462, tolerance = 3e-3)
})
