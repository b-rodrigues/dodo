# Stata 19 Base Reference Manual — biprobit
# https://www.stata.com/manuals/rbiprobit.pdf
#
# Example 1 uses the school dataset (95 observations, Pindyck and Rubinfeld
# 1998, 332):
#   biprobit private vote years logptax loginc
#   biprobit (private=years logptax loginc) (vote=years logptax loginc)
# Manual results include N 95, Wald chi2(6) = 9.59, Prob > chi2 = 0.1431,
# log likelihood -89.254028, rho -0.2696186, LR test of rho=0 chi2(1) = 1.38444.

test_that("biprobit: manual example 1 output, stored results, and both syntaxes", {
  res <- run_manual_example(
    c(
      'use "school.dta", clear',
      "biprobit private vote years logptax loginc",
      "biprobit (private=years logptax loginc) (vote=years logptax loginc)"
    ),
    data = "school"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)

  expect_identical(res$status, 0L, info = res$output)

  expect_manual_output_match(res, "Number of obs\\s*=\\s*95")
  expect_manual_output_match(res, "Wald chi2\\(6\\)\\s*=\\s*9\\.59")
  expect_manual_output_match(res, "Prob > chi2\\s*=\\s*0\\.1431")
  expect_manual_output_match(res, "Log likelihood =\\s*-89\\.254028")

  # private equation
  expect_manual_output_match(res, "years\\s+-?\\.?0118884\\s+\\.0256778\\s+-0\\.46\\s+0\\.643\\s+-?\\.?0622159\\s+\\.0384391")
  expect_manual_output_match(res, "logptax\\s+-?\\.?1066962\\s+\\.666978[12]\\s+-0\\.16\\s+0\\.873\\s+-1\\.413949\\s+1\\.200557")
  expect_manual_output_match(res, "loginc\\s+\\.3762037\\s+\\.5306484\\s+0\\.71\\s+0\\.478\\s+-?\\.?663848\\s+1\\.416255")
  expect_manual_output_match(res, "_cons\\s+-4\\.184694\\s+4\\.837817\\s+-0\\.86\\s+0\\.387\\s+-13\\.66664\\s+5\\.297253")

  # vote equation
  expect_manual_output_match(res, "years\\s+-?\\.?0168561\\s+\\.0147834\\s+-1\\.14\\s+0\\.254\\s+-?\\.?0458309\\s+\\.0121188")
  expect_manual_output_match(res, "logptax\\s+-1\\.288707\\s+\\.5752266\\s+-2\\.24\\s+0\\.025\\s+-2\\.416131\\s+-?\\.?1612839")
  expect_manual_output_match(res, "loginc\\s+\\.998286\\s+\\.4403565\\s+2\\.27\\s+0\\.023\\s+\\.1352031\\s+1\\.861369")
  expect_manual_output_match(res, "_cons\\s+-?\\.?536057[23]\\s+4\\.068509\\s+-0\\.13\\s+0\\.895\\s+-8\\.510188\\s+7\\.438073")

  # auxiliary correlation and LR test
  expect_manual_output_match(res, "/athrho\\s+-?\\.?2764525\\s+\\.2412099\\s+-1\\.15\\s+0\\.252\\s+-?\\.?7492153\\s+\\.1963102")
  expect_manual_output_match(res, "rho\\s+-?\\.?269618[67]\\s+\\.2236753\\s+-?\\.?6346806\\s+\\.1938267")
  expect_manual_output_match(res, "LR test of rho=0: chi2\\(1\\) = 1\\.38444\\s+Prob > chi2 = 0\\.2393")

  # Both syntaxes produce the same model header and estimates.
  expect_true(sum(grepl("Log likelihood =\\s*-89\\.254028", res$lines)) >= 2L)
})

test_that("biprobit: R oracle reproduces manual example 1 estimates", {
  d <- haven::read_dta(manual_data_path("school"))
  y1 <- as.numeric(d$private)
  y2 <- as.numeric(d$vote)
  X <- cbind(1, years = d$years, logptax = d$logptax, loginc = d$loginc)

  bvn <- function(a, b, r) {
    if (abs(r) < 1e-12) return(pnorm(a) * pnorm(b))
    integrate(
      function(x) dnorm(x) * pnorm((b - r * x) / sqrt(1 - r^2)),
      -Inf, a, rel.tol = 1e-10, subdivisions = 200L
    )$value
  }
  nll <- function(par) {
    b1 <- par[1:4]
    b2 <- par[5:8]
    r <- tanh(par[9])
    e1 <- as.numeric(X %*% b1)
    e2 <- as.numeric(X %*% b2)
    s <- 0
    for (i in seq_along(y1)) {
      p11 <- bvn(e1[i], e2[i], r)
      p10 <- pnorm(e1[i]) - p11
      p01 <- pnorm(e2[i]) - p11
      p00 <- 1 - pnorm(e1[i]) - pnorm(e2[i]) + p11
      p <- c(p00, p10, p01, p11)[1 + y1[i] + 2 * y2[i]]
      if (p <= 0) return(1e9)
      s <- s + log(p)
    }
    -s
  }
  fit_probit <- function(X, y) {
    obj <- function(b) {
      eta <- as.numeric(X %*% b)
      -sum(y * pnorm(eta, log.p = TRUE) +
             (1 - y) * pnorm(eta, lower.tail = FALSE, log.p = TRUE))
    }
    optim(rep(0, ncol(X)), obj, method = "BFGS")$par
  }
  b1 <- fit_probit(X, y1)
  b2 <- fit_probit(X, y2)
  ll_probit <- function(X, y, b) {
    eta <- as.numeric(X %*% b)
    sum(y * pnorm(eta, log.p = TRUE) +
          (1 - y) * pnorm(eta, lower.tail = FALSE, log.p = TRUE))
  }
  llama <- ll_probit(X, y1, b1) + ll_probit(X, y2, b2)
  expect_equal(llama, -89.94653, tolerance = 5e-4)

  opt <- optim(c(b1, b2, 0), nll, method = "BFGS",
               control = list(reltol = 1e-12, maxit = 1000))
  expect_equal(opt$convergence, 0)
  expect_equal(-opt$value, -89.254028, tolerance = 5e-4)
  expect_equal(tanh(opt$par[9]), -0.2696186, tolerance = 5e-3)
  expect_equal(opt$par[2], -0.0118884, tolerance = 1e-2)
  expect_equal(opt$par[3], -0.1066962, tolerance = 2e-2)
  expect_equal(opt$par[4], 0.3762037, tolerance = 2e-2)
  expect_equal(opt$par[6], -0.0168561, tolerance = 1e-2)
  expect_equal(opt$par[7], -1.288707, tolerance = 2e-2)
  expect_equal(opt$par[8], 0.998286, tolerance = 2e-2)
  expect_equal(2 * (-89.254028 - llama), 1.38444, tolerance = 5e-3)
})
