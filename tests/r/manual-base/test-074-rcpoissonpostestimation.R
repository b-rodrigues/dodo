# Stata 19 Base Reference Manual — cpoisson postestimation
# https://www.stata.com/manuals/rcpoissonpostestimation.pdf
#
# Example 1 continues the censored Poisson model on trips.dta:
#   cpoisson trips income children, ul(3)
#   margins, at(children = generate(children))
#            at(children = generate(children+1)) post
#   contrast r._at, nowald

test_that("cpoisson postestimation: manual example 1 predictive margins and contrast", {
  res <- run_manual_example(
    c(
      'use "trips.dta", clear',
      "cpoisson trips income children, ul(3)",
      "margins, at(children = generate(children)) at(children = generate(children+1)) post",
      "contrast r._at, nowald"
    ),
    data = "trips"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Predictive margins\\s+Number of obs\\s*=\\s*500")
  expect_manual_output_match(res, "Model VCE:\\s*OIM")
  expect_manual_output_match(res, "Expression:\\s*Predicted number of events, predict\\(\\)")
  expect_manual_output_match(res, "1\\._at:\\s+children =\\s+children")
  expect_manual_output_match(res, "2\\._at:\\s+children = children\\+1")
  expect_manual_output_match(res, "1\\s+2\\.525517\\s+\\.0836237\\s+30\\.20\\s+0\\.000\\s+2\\.361618\\s+2\\.689417")
  expect_manual_output_match(res, "2\\s+2\\.889658\\s+\\.1337997\\s+21\\.60\\s+0\\.000\\s+2\\.62741[56]\\s+3\\.151901")
  expect_manual_output_match(res, "Contrasts of predictive margins")
  expect_manual_output_match(res, "\\(2 vs 1\\)\\s+\\.3641407\\s+\\.0849951\\s+\\.1975535\\s+\\.530728")
})

test_that("cpoisson postestimation: R oracle reproduces margins and delta-method contrast", {
  d <- haven::read_dta(manual_data_path("trips"))
  y <- as.numeric(d$trips)
  income <- as.numeric(d$income)
  children <- as.numeric(d$children)
  uncensored <- y < 3

  eta <- function(b) b[1] + b[2] * income + b[3] * children
  nll <- function(b) {
    lambda <- exp(eta(b))
    val <- numeric(length(y))
    val[uncensored] <- dpois(y[uncensored], lambda[uncensored], log = TRUE)
    val[!uncensored] <- ppois(2, lambda[!uncensored], lower.tail = FALSE, log.p = TRUE)
    -sum(val)
  }
  grad <- function(b) {
    lambda <- exp(eta(b))
    score <- numeric(length(y))
    score[uncensored] <- y[uncensored] - lambda[uncensored]
    score[!uncensored] <-
      lambda[!uncensored] * dpois(2, lambda[!uncensored]) /
      ppois(2, lambda[!uncensored], lower.tail = FALSE)
    -c(sum(score), sum(score * income), sum(score * children))
  }
  opt <- optim(c(0, 0, 0), nll, grad, method = "BFGS", hessian = TRUE,
               control = list(reltol = 1e-14, maxit = 1000))
  V <- solve(opt$hessian)
  b <- opt$par

  lambda0 <- exp(b[1] + b[2] * income + b[3] * children)
  lambda1 <- exp(b[1] + b[2] * income + b[3] * (children + 1))
  m0 <- mean(lambda0)
  m1 <- mean(lambda1)
  g0 <- c(m0, mean(income * lambda0), mean(children * lambda0))
  g1 <- c(m1, mean(income * lambda1), mean((children + 1) * lambda1))

  expect_equal(m0, 2.525517, tolerance = 5e-6)
  expect_equal(sqrt(drop(t(g0) %*% V %*% g0)), 0.0836237, tolerance = 5e-6)
  expect_equal(m1, 2.889658, tolerance = 5e-6)
  expect_equal(sqrt(drop(t(g1) %*% V %*% g1)), 0.1337997, tolerance = 5e-6)

  diff_m <- m1 - m0
  gd <- g1 - g0
  expect_equal(diff_m, 0.3641407, tolerance = 5e-6)
  expect_equal(sqrt(drop(t(gd) %*% V %*% gd)), 0.0849951, tolerance = 5e-6)
})
