# Manual entry: https://www.stata.com/manuals/mimiimputemvn.pdf
# Worked examples from [MI] mi impute mvn (Stata 19) + independent R EM oracle

test_that("mi impute mvn: Example 1 & 2 on mheart5s0 with exact R EM oracle", {
  # Independent R EM oracle (uniform prior, init(ac), tol=1e-5, Stata omits -0.5*no*log(2*pi))
  d_m0 <- read_dta(manual_data_path("mheart5s0"))
  d_m0 <- d_m0[d_m0$`_mi_m` == 0, ]
  Z_all <- cbind(as.matrix(d_m0[, c("attack", "smokes", "hsgrad", "female")]), 1)
  X_all <- as.matrix(d_m0[, c("age", "bmi")])
  obs_any <- rowSums(!is.na(X_all)) > 0
  Z <- Z_all[obs_any, ]
  X <- X_all[obs_any, ]
  miss <- is.na(X)
  n_e <- nrow(Z); q <- ncol(Z); p <- ncol(X)
  beta <- matrix(0, q, p); sigma <- diag(p)
  for (j in 1:p) {
    ok <- !miss[, j]
    fit <- lm.fit(Z[ok, ], X[ok, j])
    beta[, j] <- fit$coefficients
    sigma[j, j] <- mean(fit$residuals^2)
  }
  ZtZ_inv <- solve(crossprod(Z))
  for (it in 1:100) {
    old_th <- c(as.vector(beta), sigma[lower.tri(sigma, diag = TRUE)])
    E1 <- matrix(0, q, p); E2 <- matrix(0, p, p)
    for (i in 1:n_e) {
      o <- which(!miss[i, ]); m <- which(miss[i, ])
      xs <- X[i, ]
      mu <- as.vector(Z[i, ] %*% beta)
      if (length(m) > 0) {
        if (length(o) > 0) {
          kg <- sigma[m, o, drop = FALSE] %*% solve(sigma[o, o, drop = FALSE])
          xs[m] <- mu[m] + as.vector(kg %*% (X[i, o] - mu[o]))
          cm <- sigma[m, m, drop = FALSE] - kg %*% sigma[o, m, drop = FALSE]
        } else {
          xs[m] <- mu[m]; cm <- sigma[m, m, drop = FALSE]
        }
        E2[m, m] <- E2[m, m] + cm
      }
      E1 <- E1 + outer(Z[i, ], xs)
      E2 <- E2 + outer(xs, xs)
    }
    beta <- ZtZ_inv %*% E1
    sigma <- (E2 - crossprod(E1, beta)) / n_e
    sigma <- 0.5 * (sigma + t(sigma))
    new_th <- c(as.vector(beta), sigma[lower.tri(sigma, diag = TRUE)])
    if (max(abs(new_th - old_th) / pmax(abs(old_th), 1e-8)) < 1e-5) break
  }
  ll_em <- 0
  for (i in 1:n_e) {
    o <- which(!miss[i, ])
    mu <- as.vector(Z[i, ] %*% beta)
    r <- X[i, o] - mu[o]
    soo <- sigma[o, o, drop = FALSE]
    ll_em <- ll_em - 0.5 * as.numeric(determinant(soo, logarithm = TRUE)$modulus) -
      0.5 * drop(t(r) %*% solve(soo) %*% r)
  }
  # Verify R agrees with Stata 19 manual printed value -651.75868
  expect_equal(ll_em, -651.75868, tolerance = 1e-4)

  # Run Dodo Examples 1 & 2
  res <- run_manual_example(c(
    "use mheart5s0, clear",
    "mi impute mvn age bmi = attack smokes hsgrad female, add(10) rseed(2232)",
    "display \"M=\" r(M)",
    "display \"LLOBS=\" %12.5f r(llobs_em)",
    "display \"NITER=\" r(niter_em)",
    "display \"CONV=\" r(converged_em)",
    "display \"NEM=\" r(N_em)",
    "display \"NEEM=\" r(N_e_em)",
    "display \"NS=\" r(N_S_em)",
    "matrix B = r(Beta_em)",
    "matrix S = r(Sigma_em)",
    "display \"B11=\" B[1,1]",
    "display \"B52=\" B[5,2]",
    "display \"S11=\" S[1,1]",
    "display \"S22=\" S[2,2]",
    "display \"S12=\" S[1,2]",
    "mi impute mvn age bmi = attack smokes hsgrad female, mcmconly burnin(1000) rseed(2232) savewlf(wlf, replace)",
    "use wlf, clear",
    "display \"WLFN=\" _N"
  ), data = "mheart5s0")

  expect_equal(res$status, 0L, info = res$output)
  expect_manual_output_match(res, "observed log likelihood =\\s*-651\\.75868")
  expect_manual_output_match(res, "12 observations omitted from EM estimation")
  expect_manual_row_approx(res, "^\\s*age\\s*\\|", c(142, 12, 12, 154), tol = 0)
  expect_manual_row_approx(res, "^\\s*bmi\\s*\\|", c(126, 28, 28, 154), tol = 0)
  expect_manual_num_approx(res, "M", 10, tol = 0)
  expect_manual_num_approx(res, "LLOBS", -651.75868, tol = 1e-4)
  expect_manual_num_approx(res, "CONV", 1, tol = 0)
  expect_manual_num_approx(res, "NEM", 154, tol = 0)
  expect_manual_num_approx(res, "NEEM", 142, tol = 0)
  expect_manual_num_approx(res, "B11", beta[1, 1], tol = 1e-3)
  expect_manual_num_approx(res, "B52", beta[5, 2], tol = 1e-3)
  expect_manual_num_approx(res, "S11", sigma[1, 1], tol = 1e-3)
  expect_manual_num_approx(res, "S22", sigma[2, 2], tol = 1e-3)
  expect_manual_num_approx(res, "S12", sigma[1, 2], tol = 1e-3)
  expect_manual_num_approx(res, "WLFN", 1000, tol = 0)
})

test_that("mi impute mvn: Example 3 (mhouses1993) and Example 5 (mvnexample0 ridge)", {
  # Example 3: arbitrary missingness on mhouses1993 (Stata llobs_em = 112.1464)
  res3 <- run_manual_example(c(
    "use mhouses1993, clear",
    "generate lnage = ln(age)",
    "generate lntax = ln(tax)",
    "mi set mlong",
    "mi register imputed lnage lntax",
    "mi register regular price sqft nfeatures ne custom corner",
    "mi impute mvn lnage lntax = price sqft nfeatures ne custom corner, emonly",
    "display \"LLOBS3=\" %12.4f r(llobs_em)",
    "display \"EMONLY=\" r(emonly)"
  ), data = "mhouses1993")

  expect_equal(res3$status, 0L, info = res3$output)
  expect_manual_num_approx(res3, "LLOBS3", 112.1464, tol = 1e-2)
  expect_manual_num_approx(res3, "EMONLY", 1, tol = 0)

  # Example 5: prior(ridge, df(0.1)) on mvnexample0
  res5 <- run_manual_example(c(
    "use mvnexample0, clear",
    "mi impute mvn x1-x3, add(10) prior(ridge, df(0.1)) burnin(50) burnbetween(20) rseed(332247)",
    "display \"PRIOR=\" r(prior)",
    "display \"DFPRIOR=\" r(df_prior)",
    "display \"M=\" r(M)"
  ), data = "mvnexample0")

  expect_equal(res5$status, 0L, info = res5$output)
  expect_equal(manual_tag(res5, "PRIOR"), "ridge")
  expect_manual_num_approx(res5, "DFPRIOR", 0.1, tol = 1e-6)
  expect_manual_num_approx(res5, "M", 10, tol = 0)
})
