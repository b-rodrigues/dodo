# Stata 19 Base Reference Manual — cpoisson
# https://www.stata.com/manuals/rcpoisson.pdf
#
# Example 1 fits a right-censored Poisson model to top-coded trips:
#   use https://www.stata-press.com/data/r19/trips
#   cpoisson trips income children, ul(3)

test_that("cpoisson: manual example 1 censored Poisson output and stored results", {
  res <- run_manual_example(
    c(
      'use "trips.dta", clear',
      "cpoisson trips income children, ul(3)",
      'display "CP_N=" e(N)',
      'display "CP_NUNC=" e(N_unc)',
      'display "CP_NLC=" e(N_lc)',
      'display "CP_NRC=" e(N_rc)',
      'display "CP_DFM=" e(df_m)',
      'display "CP_LL=" e(ll)',
      'display "CP_CHI2=" e(chi2)',
      'display "CP_CMD=" e(cmd)',
      'display "CP_UL=" e(ulopt)'
    ),
    data = "trips"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Censored Poisson regression\\s+Number of obs\\s*=\\s*500")
  expect_manual_output_match(res, "Uncensored\\s*=\\s*278")
  expect_manual_output_match(res, "Limits: Lower = 0\\s+Left-censored\\s*=\\s*0")
  expect_manual_output_match(res, "Upper = 3\\s+Right-censored\\s*=\\s*222")
  expect_manual_output_match(res, "LR chi2\\(2\\)\\s*=\\s*49\\.29")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.0000")
  expect_manual_output_match(res, "Log likelihood =\\s*-600\\.78415")
  expect_manual_output_match(res, "income\\s+\\.0740477\\s+\\.0137653\\s+5\\.38\\s+0\\.000\\s+\\.0470683\\s+\\.1010272")
  expect_manual_output_match(res, "children\\s+\\.1346922\\s+\\.028617\\s+4\\.71\\s+0\\.000\\s+\\.078604\\s+\\.1907805")
  expect_manual_output_match(res, "_cons\\s+\\.0033918\\s+\\.1455473\\s+0\\.02\\s+0\\.981\\s+-?\\.?2818756\\s+\\.2886592")

  expect_equal(manual_num(res, "CP_N"), 500)
  expect_equal(manual_num(res, "CP_NUNC"), 278)
  expect_equal(manual_num(res, "CP_NLC"), 0)
  expect_equal(manual_num(res, "CP_NRC"), 222)
  expect_equal(manual_num(res, "CP_DFM"), 2)
  expect_equal(manual_num(res, "CP_LL"), -600.78415, tolerance = 5e-5)
  expect_equal(manual_num(res, "CP_CHI2"), 49.29, tolerance = 5e-2)
  expect_equal(manual_tag(res, "CP_CMD"), "cpoisson")
  expect_equal(manual_tag(res, "CP_UL"), "3")
})

test_that("cpoisson: R oracle reproduces censored Poisson estimates and standard errors", {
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
  expect_equal(opt$convergence, 0)
  expect_equal(-opt$value, -600.78415, tolerance = 5e-1)
  expect_equal(unname(opt$par), c(0.0033918, 0.0740477, 0.1346922),
               tolerance = 5e-5)
  se <- sqrt(diag(solve(opt$hessian)))
  expect_equal(unname(se), c(0.1455473, 0.0137653, 0.0286170),
               tolerance = 5e-5)

  expect_equal(sum(uncensored), 278)
  expect_equal(sum(!uncensored), 222)
  expect_equal(sum(y == 3), 222)
  expect_equal(max(y), 3)
})
