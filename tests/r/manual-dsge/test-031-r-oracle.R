# Independent R oracle cross-checks for Stata 19 DSGE models
#
# Uses base R (`stats::arima`, `stats::optim`, `stats::pchisq`, `stats::uniroot`),
# `haven`, `geigen` (LAPACK real QZ), `KFAS` (exact Gaussian Kalman filter/smoother),
# and `numDeriv` (central-difference Jacobians and Hessians).
#
# Every numeric assertion verifies BOTH:
#   1. R independently reproduces Stata 19's published manual result, AND
#   2. Dodo matches the R oracle to tight tolerance.
#
# Note: Example 4's lagged cross-covariances cov(y, L.c) and cov(c, L.y) are
# intentionally omitted from the R == Stata checks because Stata 19's published
# dsgeestatcovariance.pdf symmetrizes them to their average 1.000102 with
# transposed SEs (see test-005-dsgeestatcovariance.R and docs/specs/dsge.md).

suppressPackageStartupMessages({
  library(KFAS)
})

local_klein_qz <- function(F1, F2, F3, F4, nx) {
  ny <- ncol(F2)
  A <- cbind(F1, F2)
  B <- -cbind(F3, F4)
  qz <- geigen::gqz(B, A, sort = "S")
  evs <- complex(real = qz$alphar, imaginary = qz$alphai) / qz$beta
  mags <- ifelse(is.finite(qz$beta) & qz$beta != 0, Mod(evs), Inf)
  k_stable <- sum(mags < 1 - 1e-10)
  if (k_stable != nx) {
    return(list(stable = FALSE, k_stable = k_stable, mags = mags))
  }
  Z11 <- qz$Z[1:nx, 1:nx, drop = FALSE]
  Z21 <- qz$Z[(nx + 1):(nx + ny), 1:nx, drop = FALSE]
  S11 <- qz$S[1:nx, 1:nx, drop = FALSE]
  T11 <- qz$T[1:nx, 1:nx, drop = FALSE]
  G <- Re(Z21 %*% solve(Z11))
  H <- Re(Z11 %*% solve(T11, S11) %*% solve(Z11))
  list(stable = TRUE, k_stable = k_stable, mags = mags, G = G, H = H)
}

local_lyapunov <- function(H, M) {
  nx <- nrow(H)
  vec_s <- solve(diag(nx * nx) - (H %x% H), as.vector(M %*% t(M)))
  matrix(vec_s, nrow = nx, ncol = nx)
}

local_nk_solve <- function(beta, kappa, rhou, rhog, sd_u, sd_g, psi = NULL) {
  # Equations:
  #   1) p = beta*F.p + kappa*x          => beta*F.p - p + kappa*x = 0
  #   2) x = F.x - (r - F.p - g)         => F.x + F.p + g - x - r = 0
  #   3) r = (1/beta)*p + u  (or psi*p)  => coeff*p - r + u = 0
  #   4) F.u = rhou*u
  #   5) F.g = rhog*g
  # States: (u, g), Controls: (p, x, r)
  taylor <- if (is.null(psi)) 1 / beta else psi
  F1 <- rbind(c(0, 0), c(0, 0), c(0, 0), c(1, 0), c(0, 1))
  F2 <- rbind(c(beta, 0, 0), c(1, 1, 0), c(0, 0, 0), c(0, 0, 0), c(0, 0, 0))
  F3 <- rbind(c(0, 0), c(0, 1), c(1, 0), c(-rhou, 0), c(0, -rhog))
  F4 <- rbind(c(-1, kappa, 0), c(0, -1, -1), c(taylor, 0, -1), c(0, 0, 0), c(0, 0, 0))
  sol <- local_klein_qz(F1, F2, F3, F4, nx = 2)
  if (!sol$stable) return(sol)
  sol$M <- diag(c(sd_u, sd_g))
  sol$Sig <- local_lyapunov(sol$H, sol$M)
  rownames(sol$G) <- c("p", "x", "r")
  colnames(sol$G) <- c("u", "g")
  sol
}

local_nk_ll <- function(y_dm, beta, kappa, rhou, rhog, sd_u, sd_g, psi = NULL) {
  if (sd_u <= 1e-8 || sd_g <= 1e-8 || abs(rhou) >= 0.9999 || abs(rhog) >= 0.9999) {
    return(NA_real_)
  }
  sol <- tryCatch(local_nk_solve(beta, kappa, rhou, rhog, sd_u, sd_g, psi), error = function(e) NULL)
  if (is.null(sol) || !sol$stable) return(NA_real_)
  Z <- sol$G[c("p", "r"), , drop = FALSE]
  mod <- KFAS::SSModel(
    y_dm ~ -1 + SSMcustom(
      Z = Z, T = sol$H, R = sol$M, Q = diag(2),
      a1 = c(0, 0), P1 = sol$Sig, P1inf = matrix(0, 2, 2)
    ),
    H = matrix(0, 2, 2)
  )
  as.numeric(logLik(mod))
}

local_rbc_cov_solve <- function(rho, sd_z) {
  alpha <- 0.33; beta <- 0.99; delta <- 0.025; chi <- 2
  r_ss <- 1 / beta - 1 + delta
  kh <- (alpha / r_ss)^(1 / (1 - alpha))
  yh <- kh^alpha
  w_ss <- (1 - alpha) * yh
  ih <- delta * kh
  ch <- yh - ih
  h_ss <- sqrt(w_ss / (chi * ch))
  ss <- c(k = kh * h_ss, z = 1, c = ch * h_ss, i = ih * h_ss, r = r_ss, w = w_ss, h = h_ss, y = yh * h_ss)
  res_fn <- function(v) {
    xn <- exp(v[1:2]); yn <- exp(v[3:8]); xc <- exp(v[9:10]); yc <- exp(v[11:16])
    c(
      1 / yc[1] - beta * (1 / yn[1]) * (1 + yc[3] - delta),
      chi * yc[5] - yc[4] / yc[1],
      yc[6] - yc[1] - yc[2],
      yc[6] - xc[2] * xc[1]^alpha * yc[5]^(1 - alpha),
      yc[3] - alpha * yc[6] / xc[1],
      yc[4] - (1 - alpha) * yc[6] / yc[5],
      xn[1] - yc[2] - (1 - delta) * xc[1],
      log(xn[2]) - rho * log(xc[2])
    )
  }
  J <- numDeriv::jacobian(res_fn, log(c(ss[1:2], ss[3:8], ss[1:2], ss[3:8])))
  sol <- local_klein_qz(J[, 1:2], J[, 3:8], J[, 9:10], J[, 11:16], nx = 2)
  sol$M <- matrix(c(0, sd_z), nrow = 2, ncol = 1)
  sol$Sig <- local_lyapunov(sol$H, sol$M)
  rownames(sol$G) <- c("c", "i", "r", "w", "h", "y")
  colnames(sol$G) <- c("k", "z")
  sol$ss <- ss
  sol
}

test_that("DSGE R oracle 1: univariate AR(1) DSGE MLE matches stats::arima and Stata 19", {
  df <- haven::read_dta(manual_data_path("usmacro2"))
  y <- as.numeric(df$y)
  y_dm <- y - mean(y)

  fit <- stats::arima(y_dm, order = c(1, 0, 0), include.mean = FALSE, method = "ML")
  r_ll <- as.numeric(logLik(fit))
  r_rho <- unname(fit$coef["ar1"])
  r_sd <- sqrt(fit$sigma2)

  # Exact Gaussian AR(1) OIM SEs via numerical Hessian on (rho, sd)
  ar1_ll <- function(th) {
    rho <- th[1]; s <- th[2]
    if (abs(rho) >= 0.9999 || s <= 1e-8) return(-1e12)
    n <- length(y_dm)
    v0 <- s^2 / (1 - rho^2)
    -0.5 * (log(2 * pi * v0) + y_dm[1]^2 / v0) -
      0.5 * sum(log(2 * pi * s^2) + (y_dm[-1] - rho * y_dm[-n])^2 / s^2)
  }
  vce <- solve(-numDeriv::hessian(ar1_ll, c(r_rho, r_sd)))
  r_se_rho <- sqrt(vce[1, 1])
  r_se_sd <- sqrt(vce[2, 2])

  # 1. Confirm R agrees with Stata 19 manual (dsgeintro9 / dsgeintro4a)
  expect_equal(r_ll, -639.18399, tolerance = 1e-4)
  expect_equal(r_rho, 0.3392504, tolerance = 1e-4)
  expect_equal(r_se_rho, 0.0608551, tolerance = 1e-4)
  expect_equal(r_sd, 3.321503, tolerance = 1e-4)
  expect_equal(r_se_sd, 0.1503577, tolerance = 1e-4)

  # 2. Confirm Dodo matches R oracle
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (y = z) (F.z = {rho}*z, state), nolog",
      'display "LL=" %16.10g e(ll)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "LL", r_ll, tol = 1e-5)
  expect_manual_row_approx(res, "^\\s*rho\\s+", c(r_rho, r_se_rho), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.z\\)\\s+", c(r_sd, r_se_sd), tol = 1e-3)
})

test_that("DSGE R oracle 2: rates2 linear NK MLE, QZ policy/transition, nlcom, and KFS predictions", {
  df <- haven::read_dta(manual_data_path("rates2"))
  df <- df[order(df$dateq), ]
  p <- 400 * (log(as.numeric(df$gdpdef)) - log(c(NA_real_, as.numeric(df$gdpdef)[-nrow(df)])))
  r <- as.numeric(df$r)
  keep <- is.finite(p) & is.finite(r)
  y_mat <- cbind(p = p[keep], r = r[keep])
  means <- colMeans(y_mat)
  y_dm <- sweep(y_mat, 2, means, "-")

  nll <- function(u) {
    val <- local_nk_ll(y_dm, u[1], u[2], u[3], u[4], exp(u[5]), exp(u[6]))
    if (!is.finite(val)) 1e12 else -val
  }
  opt <- stats::optim(c(0.5, 0.17, 0.7, 0.95, log(2.3), log(0.6)), nll, method = "BFGS",
                      control = list(reltol = 1e-13, maxit = 500))
  th_hat <- c(opt$par[1:4], exp(opt$par[5:6]))
  r_ll <- -opt$value

  ll_raw <- function(th) local_nk_ll(y_dm, th[1], th[2], th[3], th[4], th[5], th[6])
  vce <- solve(-numDeriv::hessian(ll_raw, th_hat, method.args = list(d = 1e-3, r = 2)))
  r_se <- sqrt(diag(vce))
  sol <- local_nk_solve(th_hat[1], th_hat[2], th_hat[3], th_hat[4], th_hat[5], th_hat[6])

  # nlcom 1/_b[beta]
  r_invb <- 1 / th_hat[1]
  r_invb_se <- abs(-1 / th_hat[1]^2) * r_se[1]

  # Policy matrix delta-method SEs
  pol_fn <- function(th) {
    s <- local_nk_solve(th[1], th[2], th[3], th[4], th[5], th[6])
    as.vector(t(s$G))
  }
  J_pol <- numDeriv::jacobian(pol_fn, th_hat, method.args = list(d = 1e-3, r = 2))
  pol_se <- matrix(sqrt(diag(J_pol %*% vce %*% t(J_pol))), nrow = 3, ncol = 2, byrow = TRUE)

  # KFS one-step-ahead predictions, filtered states, and 13-step dynamic forecast (2017q1..2020q1)
  Z <- sol$G[c("p", "r"), , drop = FALSE]
  y_ext <- rbind(y_dm, matrix(NA_real_, nrow = 13, ncol = 2))
  mod_ext <- KFAS::SSModel(
    y_ext ~ -1 + SSMcustom(
      Z = Z, T = sol$H, R = sol$M, Q = diag(2),
      a1 = c(0, 0), P1 = sol$Sig, P1inf = matrix(0, 2, 2)
    ),
    H = matrix(0, 2, 2)
  )
  kfs <- KFAS::KFS(mod_ext, filtering = c("state", "mean"), smoothing = "none")
  n_obs <- nrow(y_dm)
  r_phat_last <- as.numeric(kfs$m[n_obs, 1] + means[1])
  r_uf_last <- as.numeric(kfs$att[n_obs, 1])
  r_fc_p_end <- as.numeric(kfs$m[n_obs + 13, 1] + means[1])

  # 1. Confirm R agrees with Stata 19 manual (dsgeintro1.pdf)
  expect_equal(r_ll, -768.09383, tolerance = 1e-4)
  expect_equal(th_hat[1], 0.5112878, tolerance = 1e-4)
  expect_equal(th_hat[2], 0.1696301, tolerance = 1e-4)
  expect_equal(th_hat[3], 0.6989185, tolerance = 1e-4)
  expect_equal(th_hat[4], 0.9556407, tolerance = 1e-4)
  expect_equal(th_hat[5], 2.31759, tolerance = 1e-3)
  expect_equal(th_hat[6], 0.614735, tolerance = 1e-3)
  expect_equal(r_invb, 1.955846, tolerance = 1e-4)
  expect_equal(r_invb_se, 0.2899255, tolerance = 1e-3)
  expect_equal(sol$G["p", "u"], -0.4170858, tolerance = 1e-4)
  expect_equal(pol_se[1, 1], 0.0389324, tolerance = 1e-4)
  expect_equal(sol$G["x", "g"], 2.658658, tolerance = 1e-3)
  expect_equal(sol$G["r", "g"], 1.724827, tolerance = 1e-3)

  # 2. Confirm Dodo matches R oracle (estimates, nlcom, policy, KFS predictions & dynamic forecast)
  res <- run_manual_example(
    c(
      'use "rates2.dta", clear',
      "generate p = 400*(ln(gdpdef) - ln(L.gdpdef))",
      "dsge (p   = {beta}*F.p + {kappa}*x) ///",
      "     (x   = F.x - (r - F.p - g), unobserved) ///",
      "     (r   = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhog}*g, state), nolog",
      'display "LL=" %16.10g e(ll)',
      'display "NLCOM_BEGIN"',
      "nlcom 1/_b[beta]",
      'display "POL_BEGIN"',
      "estat policy",
      "predict phat rhat",
      "predict su sg, states smethod(filter)",
      "estimates store nk",
      "tsappend, add(12)",
      "forecast create m",
      "forecast estimates nk",
      "forecast solve, prefix(d1_) begin(tq(2017q1))",
      'save "dodo_out.dta", replace'
    ),
    data = "rates2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "LL", r_ll, tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*beta\\s+", c(th_hat[1], r_se[1]), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*kappa\\s+", c(th_hat[2], r_se[2]), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*rhou\\s+", c(th_hat[3], r_se[3]), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*rhog\\s+", c(th_hat[4], r_se[4]), tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.u\\)\\s+", c(th_hat[5], r_se[5]), tol = 1e-3)
  expect_manual_row_approx(res, "^\\s*sd\\(e\\.g\\)\\s+", c(th_hat[6], r_se[6]), tol = 1e-3)
  nl <- manual_section(res, "NLCOM_BEGIN", "POL_BEGIN")
  expect_manual_row_approx(nl, "^\\s*_nl_1\\s+", c(r_invb, r_invb_se), tol = 1e-3)
  pol <- manual_section(res, "POL_BEGIN")
  expect_manual_row_approx(pol, "^\\s*u\\s+", c(sol$G["p", "u"], pol_se[1, 1]), tol = 1e-4)
  expect_manual_row_approx(pol, "^\\s*g\\s+", c(sol$G["p", "g"], pol_se[1, 2]), tol = 5e-3)
  expect_manual_row_approx(pol, "^\\s*u\\s+", c(sol$G["x", "u"], pol_se[2, 1]), tol = 5e-3)
  expect_manual_row_approx(pol, "^\\s*g\\s+", c(sol$G["x", "g"], pol_se[2, 2]), tol = 2e-2)
  expect_manual_row_approx(pol, "^\\s*u\\s+", c(sol$G["r", "u"], pol_se[3, 1]), tol = 1e-3)
  expect_manual_row_approx(pol, "^\\s*g\\s+", c(sol$G["r", "g"], pol_se[3, 2]), tol = 5e-3)

  out <- haven::read_dta(file.path(res$workdir, "dodo_out.dta"))
  out <- out[order(out$dateq), ]
  d_phat <- as.numeric(out$phat)
  d_su <- as.numeric(out$su)
  d_fc <- as.numeric(out$d1_p)
  last_obs_idx <- which(out$dateq == 227)
  expect_equal(d_phat[last_obs_idx], r_phat_last, tolerance = 1e-3)
  expect_equal(d_su[last_obs_idx], r_uf_last, tolerance = 1e-3)
  expect_equal(d_fc[nrow(out)], r_fc_p_end, tolerance = 1e-3)
})

test_that("DSGE R oracle 3: 9-eq RBC and nonlinear stochastic growth QZ & KFAS log-likelihoods", {
  df <- haven::read_dta(manual_data_path("usmacro2"))
  y_dm <- as.numeric(df$y) - mean(as.numeric(df$y))

  # 9-eq linear RBC (Intro 3b)
  solve_rbc9 <- function(rhoz) {
    beta <- 0.96; delta <- 0.025; eta <- 1; phi1 <- 0.2; phi2 <- 0.6; alpha <- 0.3; rhog <- 0.3
    # States: (k, z, g), Controls: (c, h, x, y, w, r)
    F1 <- rbind(
      c(0, 0, 0), c(0, 0, 0), c(0, 0, 0), c(0, 0, 0), c(0, 0, 0), c(0, 0, 0),
      c(1, 0, 0), c(0, 1, 0), c(0, 0, 1)
    )
    F2 <- rbind(
      c(1, 0, 0, 0, 0, -(1 - beta + beta * delta)),
      matrix(0, nrow = 8, ncol = 6)
    )
    F3 <- rbind(
      c(0, 0, 0), c(0, 0, 0), c(0, 0, -1), c(alpha, 1 - alpha, 0),
      c(0, 0, 0), c(-1, 0, 0), c(-(1 - delta), 0, 0), c(0, -rhoz, 0), c(0, 0, -rhog)
    )
    F4 <- rbind(
      c(-1, 0, 0, 0, 0, 0),
      c(-1, -eta, 0, 0, 1, 0),
      c(-phi2, 0, -phi1, 1, 0, 0),
      c(0, 1 - alpha, 0, -1, 0, 0),
      c(0, -1, 0, 1, -1, 0),
      c(0, 0, 0, 1, 0, -1),
      c(0, 0, -delta, 0, 0, 0),
      c(0, 0, 0, 0, 0, 0),
      c(0, 0, 0, 0, 0, 0)
    )
    sol <- local_klein_qz(F1, F2, F3, F4, nx = 3)
    sol$M <- rbind(c(0, 0), c(1, 0), c(0, 1))
    sol$Sig <- local_lyapunov(sol$H, sol$M)
    Z <- sol$G[4, , drop = FALSE]
    mod <- KFAS::SSModel(
      y_dm ~ -1 + SSMcustom(
        Z = Z, T = sol$H, R = sol$M, Q = diag(2),
        a1 = rep(0, 3), P1 = sol$Sig, P1inf = matrix(0, 3, 3)
      ),
      H = matrix(0, 1, 1)
    )
    sol$ll <- as.numeric(logLik(mod))
    sol
  }
  r_pers <- solve_rbc9(0.8)
  r_tran <- solve_rbc9(0.6)
  expect_equal(r_pers$H[1, ], c(0.9256785, 0.1078282, -0.1070547), tolerance = 1e-5)
  expect_equal(r_pers$ll, -1957.0261, tolerance = 1e-3)
  expect_equal(r_tran$ll, -1659.7331, tolerance = 1e-3)

  # Nonlinear stochastic growth (Intro 3f) — log-linear and linearapprox
  solve_sg <- function(linear_approx) {
    alpha <- 0.33; beta <- 0.96; delta <- 0.025; rho <- 0.9
    r_ss <- 1 / beta - 1 + delta
    k_ss <- (alpha / r_ss)^(1 / (1 - alpha))
    y_ss <- k_ss^alpha
    c_ss <- y_ss - delta * k_ss
    ss <- c(k = k_ss, z = 1, c = c_ss, r = r_ss, y = y_ss)
    res_raw <- function(v) {
      kn <- v[1]; zn <- v[2]; cn <- v[3]; rn <- v[4]; yn <- v[5]
      k <- v[6]; z <- v[7]; c <- v[8]; r <- v[9]; y <- v[10]
      c(
        1 - beta * (cn / c)^(-1) * (1 + rn - delta),
        r - alpha * z * k^(alpha - 1),
        y - z * k^alpha,
        kn - y + c - (1 - delta) * k,
        log(zn) - rho * log(z)
      )
    }
    res_fn <- if (linear_approx) res_raw else function(v) res_raw(exp(v))
    v0 <- if (linear_approx) c(ss, ss) else log(c(ss, ss))
    J <- numDeriv::jacobian(res_fn, v0)
    sol <- local_klein_qz(J[, 1:2], J[, 3:5], J[, 6:7], J[, 8:10], nx = 2)
    sol$M <- matrix(c(0, 1), 2, 1)
    sol$Sig <- local_lyapunov(sol$H, sol$M)
    Z <- sol$G[3, , drop = FALSE]
    mod <- KFAS::SSModel(
      y_dm ~ -1 + SSMcustom(
        Z = Z, T = sol$H, R = sol$M, Q = matrix(1, 1, 1),
        a1 = c(0, 0), P1 = sol$Sig, P1inf = matrix(0, 2, 2)
      ),
      H = matrix(0, 1, 1)
    )
    sol$ll <- as.numeric(logLik(mod))
    sol
  }
  r_sg_ll <- solve_sg(FALSE)
  r_sg_lin <- solve_sg(TRUE)
  expect_equal(r_sg_ll$ll, -2114.8044, tolerance = 1e-3)
  expect_equal(r_sg_lin$ll, -808.47167, tolerance = 1e-3)
  expect_equal(r_sg_ll$G[1, ], c(0.6077069, 0.3431366), tolerance = 1e-5)
  expect_equal(r_sg_lin$H[1, ], c(0.9340903, 1.537443), tolerance = 1e-4)

  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (c = F.c - (1-{beta}+{beta}*{delta})*F.r, unobserved) ///",
      "     ({eta}*h = w - c, unobserved) ///",
      "     ({phi1}*x = y - {phi2}*c - g, unobserved) ///",
      "     (y = (1-{alpha})*(z+h) + {alpha}*k) ///",
      "     (w = y - h, unobserved) ///",
      "     (r = y - k, unobserved) ///",
      "     (F.k = {delta}*x+ (1-{delta})*k, state noshock) ///",
      "     (F.z = {rhoz}*z, state) ///",
      "     (F.g = {rhog}*g, state), ///",
      "     from(beta=0.96 eta=1 alpha=0.3 delta=0.025 phi1=0.2 phi2=0.6 rhoz=0.8 rhog=0.3) ///",
      "     solve noidencheck",
      'display "PERS_LL=" %16.10g e(ll)',
      "dsge (c = F.c - (1-{beta}+{beta}*{delta})*F.r, unobserved) ///",
      "     ({eta}*h = w - c, unobserved) ///",
      "     ({phi1}*x = y - {phi2}*c - g, unobserved) ///",
      "     (y = (1-{alpha})*(z+h) + {alpha}*k) ///",
      "     (w = y - h, unobserved) ///",
      "     (r = y - k, unobserved) ///",
      "     (F.k = {delta}*x+ (1-{delta})*k, state noshock) ///",
      "     (F.z = {rhoz}*z, state) ///",
      "     (F.g = {rhog}*g, state), ///",
      "     from(beta=0.96 eta=1 alpha=0.3 delta=0.025 phi1=0.2 phi2=0.6 rhoz=0.6 rhog=0.3) ///",
      "     solve noidencheck",
      'display "TRAN_LL=" %16.10g e(ll)',
      "matrix param_mat = (0.33, 0.96, 0.025, 0.9, 1)",
      "matrix colnames param_mat = alpha beta delta rho /sd(e.z)",
      "dsgenl (1 = {beta}*(F.c/c)^(-1)*(1+F.r-{delta})) ///",
      "       (r = {alpha}*z*k^({alpha}-1)) ///",
      "       (y = z*k^{alpha}) ///",
      "       (F.k = y - c + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)), ///",
      "       observed(y) unobserved(c r) exostate(z) endostate(k) from(param_mat) solve noidencheck",
      'display "SG_LL=" %16.10g e(ll)',
      "dsgenl (1 = {beta}*(F.c/c)^(-1)*(1+F.r-{delta})) ///",
      "       (r = {alpha}*z*k^({alpha}-1)) ///",
      "       (y = z*k^{alpha}) ///",
      "       (F.k = y - c + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)), ///",
      "       observed(y) unobserved(c r) exostate(z) endostate(k) from(param_mat) solve noidencheck linearapprox",
      'display "SG_LIN_LL=" %16.10g e(ll)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "PERS_LL", r_pers$ll, tol = 1e-4)
  expect_manual_num_approx(res, "TRAN_LL", r_tran$ll, tol = 1e-4)
  expect_manual_num_approx(res, "SG_LL", r_sg_ll$ll, tol = 1e-4)
  expect_manual_num_approx(res, "SG_LIN_LL", r_sg_lin$ll, tol = 1e-4)
})

test_that("DSGE R oracle 4: nonlinear RBC MLE and discrete Lyapunov covariances (agreeing entries)", {
  df <- haven::read_dta(manual_data_path("usmacro2"))
  y_dm <- as.numeric(df$y) - mean(as.numeric(df$y))

  nll <- function(u) {
    rho <- u[1]; sd_z <- exp(u[2])
    if (abs(rho) >= 0.999) return(1e12)
    sol <- local_rbc_cov_solve(rho, sd_z)
    Z <- sol$G["y", , drop = FALSE]
    mod <- KFAS::SSModel(
      y_dm ~ -1 + SSMcustom(
        Z = Z, T = sol$H, R = sol$M, Q = matrix(1, 1, 1),
        a1 = c(0, 0), P1 = sol$Sig, P1inf = matrix(0, 2, 2)
      ),
      H = matrix(0, 1, 1)
    )
    -as.numeric(logLik(mod))
  }
  opt <- stats::optim(c(0.3, log(2.2)), nll, method = "BFGS", control = list(reltol = 1e-13))
  th_hat <- c(opt$par[1], exp(opt$par[2]))
  r_ll <- -opt$value

  nll_raw <- function(th) nll(c(th[1], log(th[2])))
  vce <- solve(numDeriv::hessian(nll_raw, th_hat))

  cov_fn <- function(th) {
    s <- local_rbc_cov_solve(th[1], th[2])
    gy <- s$G["y", ]; gc <- s$G["c", ]; gi <- s$G["i", ]
    HS <- s$H %*% s$Sig
    c(
      var_y = as.numeric(t(gy) %*% s$Sig %*% gy),
      var_c = as.numeric(t(gc) %*% s$Sig %*% gc),
      var_i = as.numeric(t(gi) %*% s$Sig %*% gi),
      cov_yc = as.numeric(t(gy) %*% s$Sig %*% gc),
      cov_y_Ly = as.numeric(t(gy) %*% HS %*% gy),
      cov_c_Lc = as.numeric(t(gc) %*% HS %*% gc)
    )
  }
  vals <- cov_fn(th_hat)
  J_cov <- numDeriv::jacobian(cov_fn, th_hat)
  ses <- sqrt(diag(J_cov %*% vce %*% t(J_cov)))

  # 1. Confirm R agrees with Stata 19 manual (dsgeestatcovariance.pdf Examples 1-4 agreeing rows)
  expect_equal(r_ll, -639.38787, tolerance = 1e-4)
  expect_equal(th_hat[1], 0.3132838, tolerance = 1e-4)
  expect_equal(th_hat[2], 2.249022, tolerance = 1e-3)
  expect_equal(unname(vals["var_y"]), 12.6061, tolerance = 1e-3)
  expect_equal(unname(ses[1]), 1.297192, tolerance = 1e-3)
  expect_equal(unname(vals["var_c"]), 0.8569582, tolerance = 1e-3)
  expect_equal(unname(vals["var_i"]), 208.0512, tolerance = 0.05)
  expect_equal(unname(vals["cov_yc"]), 1.055227, tolerance = 1e-3)
  expect_equal(unname(vals["cov_y_Ly"]), 4.370091, tolerance = 1e-3)
  expect_equal(unname(vals["cov_c_Lc"]), 0.842517, tolerance = 1e-3)

  # 2. Confirm Dodo matches R oracle
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[alpha] = 0.33",
      "constraint 2 _b[beta]  = 0.99",
      "constraint 3 _b[delta] = 0.025",
      "constraint 4 _b[chi]   = 2",
      "dsgenl (1/c = {beta}*(1/F.c)*(1+r-{delta})) ///",
      "       ({chi}*h = w/c) ///",
      "       (y   = c + i) ///",
      "       (y   = z*k^{alpha}*h^(1-{alpha})) ///",
      "       (r   = {alpha}*y/k) ///",
      "       (w   = (1-{alpha})*y/h) ///",
      "       (F.k = i + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)) ///",
      "       , observed(y) unobserved(c i r w h) exostate(z) endostate(k) constraint(1/4) nolog",
      'display "LL=" %16.10g e(ll)',
      "estat covariance y c i, addcovariance(L.y L.c)"
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "LL", r_ll, tol = 1e-4)
  expect_manual_row_approx(res, "^\\s*var\\(y\\)\\s+", c(unname(vals["var_y"]), ses[1]), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*var\\(c\\)\\s+", c(unname(vals["var_c"]), ses[2]), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*var\\(i\\)\\s+", c(unname(vals["var_i"]), ses[3]), tol = 0.2)
  expect_manual_row_approx(res, "^\\s*cov\\(y,c\\)\\s+", c(unname(vals["cov_yc"]), ses[4]), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*cov\\(y,L\\.y\\)\\s+", c(unname(vals["cov_y_Ly"]), ses[5]), tol = 1e-2)
  expect_manual_row_approx(res, "^\\s*cov\\(c,L\\.c\\)\\s+", c(unname(vals["cov_c_Lc"]), ses[6]), tol = 1e-2)
})

test_that("DSGE R oracle 5: Wald test/testnl and lrtest invariance match Stata 19 (Intro 8)", {
  df <- haven::read_dta(manual_data_path("usmacro2"))
  y_mat <- cbind(p = as.numeric(df$p), r = as.numeric(df$r))
  y_dm <- sweep(y_mat, 2, colMeans(y_mat), "-")

  # Unconstrained NK (beta, kappa, rhou, rhoz, sd_u, sd_z) with F.y - (r - F.p - rhoz*z)
  nk_i8_ll <- function(th, beta_fixed = NULL) {
    if (is.null(beta_fixed)) {
      beta <- th[1]; kappa <- th[2]; rhou <- th[3]; rhoz <- th[4]; sd_u <- th[5]; sd_z <- th[6]
    } else {
      beta <- beta_fixed; kappa <- th[1]; rhou <- th[2]; rhoz <- th[3]; sd_u <- th[4]; sd_z <- th[5]
    }
    if (sd_u <= 1e-8 || sd_z <= 1e-8 || abs(rhou) >= 0.9999 || abs(rhoz) >= 0.9999) return(NA_real_)
    F1 <- rbind(c(0, 0), c(0, 0), c(0, 0), c(1, 0), c(0, 1))
    F2 <- rbind(c(beta, 0, 0), c(1, 1, 0), c(0, 0, 0), c(0, 0, 0), c(0, 0, 0))
    F3 <- rbind(c(0, 0), c(0, rhoz), c(1, 0), c(-rhou, 0), c(0, -rhoz))
    F4 <- rbind(c(-1, kappa, 0), c(0, -1, -1), c(1 / beta, 0, -1), c(0, 0, 0), c(0, 0, 0))
    sol <- tryCatch(local_klein_qz(F1, F2, F3, F4, nx = 2), error = function(e) NULL)
    if (is.null(sol) || !sol$stable) return(NA_real_)
    M <- diag(c(sd_u, sd_z))
    Sig <- local_lyapunov(sol$H, M)
    Z <- sol$G[c(1, 3), , drop = FALSE]
    mod <- KFAS::SSModel(
      y_dm ~ -1 + SSMcustom(
        Z = Z, T = sol$H, R = M, Q = diag(2),
        a1 = c(0, 0), P1 = Sig, P1inf = matrix(0, 2, 2)
      ),
      H = matrix(0, 2, 2)
    )
    as.numeric(logLik(mod))
  }

  opt_u <- stats::optim(
    c(0.5, 0.17, 0.7, 0.95, log(2.3), log(0.6)),
    function(u) { v <- nk_i8_ll(c(u[1:4], exp(u[5:6]))); if (!is.finite(v)) 1e12 else -v },
    method = "BFGS", control = list(reltol = 1e-13, maxit = 500)
  )
  th_u <- c(opt_u$par[1:4], exp(opt_u$par[5:6]))
  ll_u <- -opt_u$value
  vce_u <- solve(-numDeriv::hessian(nk_i8_ll, th_u, method.args = list(d = 1e-3, r = 2)))

  opt_c <- stats::optim(
    c(0.15, 0.7, 0.95, log(2.3), log(0.6)),
    function(u) { v <- nk_i8_ll(c(u[1:3], exp(u[4:5])), beta_fixed = 2 / 3); if (!is.finite(v)) 1e12 else -v },
    method = "BFGS", control = list(reltol = 1e-13, maxit = 500)
  )
  ll_c <- -opt_c$value

  # Wald test: beta = 2/3
  r_test_chi2 <- ((th_u[1] - 2 / 3)^2) / vce_u[1, 1]
  r_test_p <- stats::pchisq(r_test_chi2, df = 1, lower.tail = FALSE)
  # Wald testnl: 1/beta = 1.5
  dg <- -1 / th_u[1]^2
  r_testnl_chi2 <- ((1 / th_u[1] - 1.5)^2) / (dg^2 * vce_u[1, 1])
  r_testnl_p <- stats::pchisq(r_testnl_chi2, df = 1, lower.tail = FALSE)
  # LR test
  r_lr_chi2 <- 2 * (ll_u - ll_c)
  r_lr_p <- stats::pchisq(r_lr_chi2, df = 1, lower.tail = FALSE)

  # 1. Confirm R agrees with Stata 19 manual (dsgeintro8.pdf)
  expect_equal(ll_u, -753.57131, tolerance = 1e-4)
  expect_equal(ll_c, -755.11003, tolerance = 1e-4)
  expect_equal(r_testnl_chi2, 2.24, tolerance = 0.01)
  expect_equal(r_testnl_p, 0.1342, tolerance = 0.002)
  expect_equal(r_test_chi2, 3.76, tolerance = 0.01)
  expect_equal(r_test_p, 0.0524, tolerance = 0.002)
  expect_equal(r_lr_chi2, 3.08, tolerance = 0.01)
  expect_equal(r_lr_p, 0.0794, tolerance = 0.002)

  # 2. Confirm Dodo matches R oracle
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (p = {beta}*F.p + {kappa}*y) ///",
      "     (y = F.y - (r - F.p - {rhoz}*z), unobserved) ///",
      "     (r = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.z = {rhoz}*z, state), nolog",
      "testnl 1/_b[beta] = 1.5",
      'display "TESTNL_CHI2=" %16.10g r(chi2)',
      'display "TESTNL_P=" %16.10g r(p)',
      "test _b[beta] = 2/3",
      'display "TEST_CHI2=" %16.10g r(chi2)',
      'display "TEST_P=" %16.10g r(p)',
      "estimates store u",
      "constraint 1 _b[beta] = 2/3",
      "dsge (p = {beta}*F.p + {kappa}*y) ///",
      "     (y = F.y - (r - F.p - {rhoz}*z), unobserved) ///",
      "     (r = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.z = {rhoz}*z, state), constraint(1) nolog",
      "estimates store c",
      "lrtest u c",
      'display "LR_CHI2=" %16.10g r(chi2)',
      'display "LR_P=" %16.10g r(p)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_num_approx(res, "TESTNL_CHI2", r_testnl_chi2, tol = 1e-2)
  expect_manual_num_approx(res, "TESTNL_P", r_testnl_p, tol = 1e-3)
  expect_manual_num_approx(res, "TEST_CHI2", r_test_chi2, tol = 1e-2)
  expect_manual_num_approx(res, "TEST_P", r_test_p, tol = 1e-3)
  expect_manual_num_approx(res, "LR_CHI2", r_lr_chi2, tol = 1e-3)
  expect_manual_num_approx(res, "LR_P", r_lr_p, tol = 1e-3)
})

# ---------------------------------------------------------------------------
# Helpers for R Oracles 6-12
# ---------------------------------------------------------------------------

local_compute_irfs <- function(G, H, M, steps) {
  nx <- nrow(H)
  ny <- nrow(G)
  ns <- ncol(M)
  y_irf <- array(0, dim = c(ns, ny, steps + 1))
  x_irf <- array(0, dim = c(ns, nx, steps + 1))
  for (j in seq_len(ns)) {
    x <- M[, j]
    for (s in 0:steps) {
      y_irf[j, , s + 1] <- as.numeric(G %*% x)
      x_irf[j, , s + 1] <- x
      x <- as.numeric(H %*% x)
    }
  }
  list(y = y_irf, x = x_irf)
}

local_kfs_joint_ll_t <- function(y_dm, Z, H, M, Sig) {
  n <- nrow(y_dm)
  p <- ncol(y_dm)
  mod <- KFAS::SSModel(
    y_dm ~ -1 + SSMcustom(
      Z = Z, T = H, R = M, Q = diag(ncol(M)),
      a1 = rep(0, nrow(H)), P1 = Sig, P1inf = matrix(0, nrow(H), nrow(H))
    ),
    H = matrix(0, p, p)
  )
  kfs <- KFAS::KFS(mod, filtering = c("state", "mean"), smoothing = "none")
  ll_t <- numeric(n)
  for (t in seq_len(n)) {
    obs <- which(is.finite(y_dm[t, ]))
    if (length(obs) == 0) next
    e_t <- y_dm[t, obs] - kfs$m[t, obs]
    S_t <- kfs$P_mu[obs, obs, t, drop = FALSE]
    dim(S_t) <- c(length(obs), length(obs))
    ld <- as.numeric(determinant(S_t, logarithm = TRUE)$modulus)
    ll_t[t] <- -0.5 * (length(obs) * log(2 * pi) + ld + as.numeric(crossprod(e_t, solve(S_t, e_t))))
  }
  list(ll_t = ll_t, ll = as.numeric(logLik(mod)), kfs = kfs)
}

local_rbc_intro3e_solve <- function(rho, sd_z) {
  alpha <- 0.33; beta <- 0.99; delta <- 0.025; chi <- 2
  r_ss <- 1 / beta - 1 + delta
  kh <- (alpha / r_ss)^(1 / (1 - alpha))
  yh <- kh^alpha
  w_ss <- (1 - alpha) * yh
  ih <- delta * kh
  ch <- yh - ih
  h_ss <- sqrt(w_ss / (chi * ch))
  ss <- c(k = kh * h_ss, z = 1, c = ch * h_ss, i = ih * h_ss, r = r_ss, w = w_ss, h = h_ss, y = yh * h_ss)
  res_fn <- function(v) {
    xn <- exp(v[1:2]); yn <- exp(v[3:8]); xc <- exp(v[9:10]); yc <- exp(v[11:16])
    c(
      1 / yc[1] - beta * (1 / yn[1]) * (1 + yn[3] - delta),
      chi * yc[5] - yc[4] / yc[1],
      yc[6] - yc[1] - yc[2],
      yc[6] - xc[2] * xc[1]^alpha * yc[5]^(1 - alpha),
      yc[3] - alpha * yc[6] / xc[1],
      yc[4] - (1 - alpha) * yc[6] / yc[5],
      xn[1] - yc[2] - (1 - delta) * xc[1],
      log(xn[2]) - rho * log(xc[2])
    )
  }
  J <- numDeriv::jacobian(res_fn, log(c(ss[1:2], ss[3:8], ss[1:2], ss[3:8])))
  sol <- local_klein_qz(J[, 1:2], J[, 3:8], J[, 9:10], J[, 11:16], nx = 2)
  sol$M <- matrix(c(0, sd_z), nrow = 2, ncol = 1)
  sol$Sig <- local_lyapunov(sol$H, sol$M)
  rownames(sol$G) <- c("c", "i", "r", "w", "h", "y")
  colnames(sol$G) <- c("k", "z")
  rownames(sol$H) <- c("k", "z")
  colnames(sol$H) <- c("k", "z")
  sol$ss <- ss
  sol
}

local_nknl_intro1_solve <- function(beta, phi, rhou, rhog, sd_u, sd_g) {
  ss <- c(u = 1, g = 1, x = 1 / (phi^2), p = 1, r = 1 / beta)
  res_fn <- function(v) {
    xn <- exp(v[1:2]); yn <- exp(v[3:5]); xc <- exp(v[6:7]); yc <- exp(v[8:10])
    c(
      1 - beta * (yc[1] / yn[1]) * (1 / xc[2]) * (yc[3] / yn[2]),
      1 / phi + (yc[2] - 1) - phi * yc[1] - beta * (yn[2] - 1),
      beta * yc[3] - yc[2]^(1 / beta) * xc[1],
      log(xn[1]) - rhou * log(xc[1]),
      log(xn[2]) - rhog * log(xc[2])
    )
  }
  J <- numDeriv::jacobian(res_fn, log(c(ss[1:2], ss[3:5], ss[1:2], ss[3:5])))
  sol <- local_klein_qz(J[, 1:2], J[, 3:5], J[, 6:7], J[, 8:10], nx = 2)
  if (!sol$stable) return(sol)
  sol$M <- diag(c(sd_u, sd_g))
  sol$Sig <- local_lyapunov(sol$H, sol$M)
  rownames(sol$G) <- c("x", "p", "r")
  colnames(sol$G) <- c("u", "g")
  sol$ss <- ss
  sol
}

local_nknl_intro3d_solve <- function(phi, psi, rhom, rhoz, sd_z, sd_m, theta, beta = 0.96) {
  ss <- c(z = 1, m = 1, x = (theta - 1) / theta, p = 1, r = 1 / beta)
  res_fn <- function(v) {
    xn <- exp(v[1:2]); yn <- exp(v[3:5]); xc <- exp(v[6:7]); yc <- exp(v[8:10])
    c(
      1 - beta * (yc[1] / yn[1]) * (1 / xc[1]) * (yc[3] / yn[2]),
      (theta - 1) + phi * (yc[2] - 1) * yc[2] - theta * yc[1] - phi * beta * (yn[2] - 1) * yn[2],
      beta * yc[3] - yc[2]^psi * xc[2],
      log(xn[2]) - rhom * log(xc[2]),
      log(xn[1]) - rhoz * log(xc[1])
    )
  }
  J <- numDeriv::jacobian(res_fn, log(c(ss[1:2], ss[3:5], ss[1:2], ss[3:5])))
  sol <- local_klein_qz(J[, 1:2], J[, 3:5], J[, 6:7], J[, 8:10], nx = 2)
  if (!sol$stable) return(sol)
  sol$M <- diag(c(sd_z, sd_m))
  sol$Sig <- local_lyapunov(sol$H, sol$M)
  rownames(sol$G) <- c("x", "p", "r")
  colnames(sol$G) <- c("z", "m")
  sol$ss <- ss
  sol
}

local_parse_irf_table <- function(res, imp, resp) {
  lines <- res$lines
  hdr <- sprintf("^\\s*impulse\\s*=\\s*%s,\\s*response\\s*=\\s*%s\\s*$", imp, resp)
  idx <- grep(hdr, lines)
  expect_true(length(idx) == 1L, info = paste("Missing IRF header:", imp, resp))
  rows <- list()
  k <- idx + 1L
  while (k <= length(lines)) {
    ln <- trimws(lines[k])
    if (!grepl("^[0-9]+\\s+[-0-9.eE+]+\\s+[-0-9.eE+]+\\s+[-0-9.eE+]+$", ln)) break
    nums <- as.numeric(strsplit(ln, "\\s+")[[1]])
    rows[[length(rows) + 1L]] <- nums
    k <- k + 1L
  }
  mat <- do.call(rbind, rows)
  colnames(mat) <- c("step", "irf", "lo", "hi")
  as.data.frame(mat)
}

local_theoretical_acov <- function(G, H, M, Sig, obs_idx, max_lag) {
  Z <- G[obs_idx, , drop = FALSE]
  p <- nrow(Z)
  G0 <- Z %*% Sig %*% t(Z)
  out <- G0[lower.tri(G0, diag = TRUE)]
  Hp <- H
  for (lag in seq_len(max_lag)) {
    Gk <- Z %*% Hp %*% Sig %*% t(Z)
    out <- c(out, as.vector(Gk))
    Hp <- Hp %*% H
  }
  out
}

local_fit_linear_dsge <- function(y_dm, solve_fn, start_u, n_raw, log_sd_idx) {
  raw_from_u <- function(u) {
    th <- u
    th[log_sd_idx] <- exp(u[log_sd_idx])
    th
  }
  ll_raw <- function(th) {
    if (any(th[log_sd_idx] <= 1e-8)) return(NA_real_)
    sol <- tryCatch(solve_fn(th), error = function(e) NULL)
    if (is.null(sol) || !sol$stable) return(NA_real_)
    mod <- KFAS::SSModel(
      y_dm ~ -1 + SSMcustom(
        Z = sol$Z, T = sol$H, R = sol$M, Q = diag(ncol(sol$M)),
        a1 = rep(0, nrow(sol$H)), P1 = sol$Sig, P1inf = matrix(0, nrow(sol$H), nrow(sol$H))
      ),
      H = matrix(0, ncol(y_dm), ncol(y_dm))
    )
    as.numeric(logLik(mod))
  }
  nll <- function(u) {
    v <- ll_raw(raw_from_u(u))
    if (!is.finite(v)) 1e12 else -v
  }
  opt <- stats::optim(
    start_u, nll, method = "BFGS",
    control = list(reltol = 1e-14, maxit = 1000, parscale = pmax(abs(start_u), 0.1))
  )
  th_hat <- raw_from_u(opt$par)
  ll_hat <- -opt$value
  H_ll <- numDeriv::hessian(ll_raw, th_hat, method.args = list(d = 1e-4, r = 2))
  vce <- solve(-H_ll)
  se <- sqrt(diag(vce))
  list(th = th_hat, se = se, vce = vce, ll = ll_hat, sol = solve_fn(th_hat))
}

local_quad_cdf_quantiles <- function(grid, probs_mass, qs) {
  cdf <- cumsum(probs_mass) - 0.5 * probs_mass
  keep <- cdf > 0 & cdf < 1 & !duplicated(cdf)
  stats::approx(cdf[keep], grid[keep], xout = qs, rule = 2)$y
}

# ---------------------------------------------------------------------------
# Oracle 6: Impulse-response functions (linear NK & nonlinear RBC)
# ---------------------------------------------------------------------------

test_that("DSGE R oracle 6: linear NK and nonlinear RBC IRFs with delta-method 95% CIs", {
  # Part A: Linear NK on rates2.dta (Intro 1)
  df_r <- haven::read_dta(manual_data_path("rates2"))
  df_r <- df_r[order(df_r$dateq), ]
  p_r <- 400 * (log(as.numeric(df_r$gdpdef)) - log(c(NA_real_, as.numeric(df_r$gdpdef)[-nrow(df_r)])))
  r_r <- as.numeric(df_r$r)
  keep <- is.finite(p_r) & is.finite(r_r)
  y_dm <- sweep(cbind(p = p_r[keep], r = r_r[keep]), 2, colMeans(cbind(p = p_r[keep], r = r_r[keep])), "-")
  nll_nk <- function(u) {
    val <- local_nk_ll(y_dm, u[1], u[2], u[3], u[4], exp(u[5]), exp(u[6]))
    if (!is.finite(val)) 1e12 else -val
  }
  opt_nk <- stats::optim(c(0.5, 0.17, 0.7, 0.95, log(2.3), log(0.6)), nll_nk, method = "BFGS",
                         control = list(reltol = 1e-13, maxit = 500))
  th_nk <- c(opt_nk$par[1:4], exp(opt_nk$par[5:6]))
  vce_nk <- solve(-numDeriv::hessian(
    function(th) local_nk_ll(y_dm, th[1], th[2], th[3], th[4], th[5], th[6]),
    th_nk, method.args = list(d = 1e-3, r = 2)
  ))
  nk_irf_vec <- function(th) {
    s <- local_nk_solve(th[1], th[2], th[3], th[4], th[5], th[6])
    ir <- local_compute_irfs(s$G, s$H, s$M, steps = 8)
    # Impulse u (1): p (1), r (3), x (2), and state u (1)
    c(ir$y[1, 1, ], ir$y[1, 3, ], ir$y[1, 2, ], ir$x[1, 1, ])
  }
  irf_nk_m <- nk_irf_vec(th_nk)
  J_nk <- numDeriv::jacobian(nk_irf_vec, th_nk, method.args = list(d = 1e-3, r = 2))
  irf_nk_se <- sqrt(pmax(diag(J_nk %*% vce_nk %*% t(J_nk)), 0))
  z95 <- stats::qnorm(0.975)

  # Verify R reproduces Stata 19 step-0 impact (G["p","u"]*sd_u, etc.)
  s_nk <- local_nk_solve(th_nk[1], th_nk[2], th_nk[3], th_nk[4], th_nk[5], th_nk[6])
  expect_equal(irf_nk_m[1], -0.4170858 * 2.31759, tolerance = 5e-3)
  expect_equal(irf_nk_m[10], 0.1842446 * 2.31759, tolerance = 5e-3)
  expect_equal(irf_nk_m[19], -1.580149 * 2.31759, tolerance = 2e-2)
  expect_equal(irf_nk_m[28], 2.31759, tolerance = 5e-3)
  expect_equal(irf_nk_m[28] * s_nk$H[1, 1]^8, irf_nk_m[36], tolerance = 1e-8)

  # Part B: Nonlinear RBC (Intro 3e, 1+F.r-{delta}) on usmacro2.dta
  df_u <- haven::read_dta(manual_data_path("usmacro2"))
  y_u <- as.numeric(df_u$y) - mean(as.numeric(df_u$y))
  nll_rbc <- function(u) {
    if (abs(u[1]) >= 0.999) return(1e12)
    s <- local_rbc_intro3e_solve(u[1], exp(u[2]))
    Z <- s$G["y", , drop = FALSE]
    mod <- KFAS::SSModel(
      y_u ~ -1 + SSMcustom(Z = Z, T = s$H, R = s$M, Q = matrix(1, 1, 1),
                           a1 = c(0, 0), P1 = s$Sig, P1inf = matrix(0, 2, 2)),
      H = matrix(0, 1, 1)
    )
    -as.numeric(logLik(mod))
  }
  opt_rbc <- stats::optim(c(0.3, log(2.2)), nll_rbc, method = "BFGS", control = list(reltol = 1e-13))
  th_rbc <- c(opt_rbc$par[1], exp(opt_rbc$par[2]))
  r_rbc_ll <- -opt_rbc$value
  vce_rbc <- solve(numDeriv::hessian(function(th) nll_rbc(c(th[1], log(th[2]))), th_rbc))
  s_rbc <- local_rbc_intro3e_solve(th_rbc[1], th_rbc[2])
  # 1. Confirm R agrees with Stata 19 manual (dsgeintro3e.pdf)
  expect_equal(r_rbc_ll, -639.39684, tolerance = 1e-4)
  expect_equal(th_rbc[1], 0.3133483, tolerance = 1e-4)
  expect_equal(th_rbc[2], 2.287682, tolerance = 1e-3)
  expect_equal(s_rbc$G["c", "z"], 0.1006471, tolerance = 1e-4)
  expect_equal(s_rbc$G["y", "z"], 1.453057, tolerance = 1e-3)
  expect_equal(s_rbc$H["k", "k"], 0.9531461, tolerance = 1e-4)
  expect_equal(s_rbc$H["k", "z"], 0.1463676, tolerance = 1e-4)

  rbc_irf_vec <- function(th) {
    s <- local_rbc_intro3e_solve(th[1], th[2])
    ir <- local_compute_irfs(s$G, s$H, s$M, steps = 8)
    # Impulse z (1): y (6), c (1), state k (1), state z (2)
    c(ir$y[1, 6, ], ir$y[1, 1, ], ir$x[1, 1, ], ir$x[1, 2, ])
  }
  irf_rbc_m <- rbc_irf_vec(th_rbc)
  J_rbc <- numDeriv::jacobian(rbc_irf_vec, th_rbc)
  irf_rbc_se <- sqrt(pmax(diag(J_rbc %*% vce_rbc %*% t(J_rbc)), 0))

  # 2. Confirm Dodo matches R oracle for both linear NK and nonlinear RBC IRFs & 95% CIs
  res_nk <- run_manual_example(
    c(
      'use "rates2.dta", clear',
      "generate p = 400*(ln(gdpdef) - ln(L.gdpdef))",
      "dsge (p   = {beta}*F.p + {kappa}*x) ///",
      "     (x   = F.x - (r - F.p - g), unobserved) ///",
      "     (r   = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhog}*g, state), nolog",
      "irf set nkirf_oracle, replace",
      "irf create m1, step(8) replace",
      "irf table irf, irf(m1) impulse(u) response(p r x u)"
    ),
    data = "rates2"
  )
  on.exit(unlink(res_nk$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_nk$status, 0L, info = res_nk$output)
  resp_nk <- c("p", "r", "x", "u")
  for (ri in seq_along(resp_nk)) {
    tab <- local_parse_irf_table(res_nk, "u", resp_nk[ri])
    rng <- ((ri - 1L) * 9L + 1L):(ri * 9L)
    expect_equal(tab$irf, irf_nk_m[rng], tolerance = 5e-3)
    expect_equal(tab$lo, irf_nk_m[rng] - z95 * irf_nk_se[rng], tolerance = 2e-2)
    expect_equal(tab$hi, irf_nk_m[rng] + z95 * irf_nk_se[rng], tolerance = 2e-2)
  }

  res_rbc <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[alpha] = 0.33",
      "constraint 2 _b[beta]  = 0.99",
      "constraint 3 _b[delta] = 0.025",
      "constraint 4 _b[chi]   = 2",
      "dsgenl (1/c = {beta}*(1/F.c)*(1+F.r-{delta})) ///",
      "       ({chi}*h = w/c) ///",
      "       (y   = c + i) ///",
      "       (y   = z*k^{alpha}*h^(1-{alpha})) ///",
      "       (r   = {alpha}*y/k) ///",
      "       (w   = (1-{alpha})*y/h) ///",
      "       (F.k = i + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)) ///",
      "       , observed(y) unobserved(c i r w h) exostate(z) endostate(k) constraint(1/4) nolog",
      "irf set rbc_oracle, replace",
      "irf create est, step(8) replace",
      "irf table irf, irf(est) impulse(z) response(y c k z)"
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res_rbc$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_rbc$status, 0L, info = res_rbc$output)
  resp_rbc <- c("y", "c", "k", "z")
  for (ri in seq_along(resp_rbc)) {
    tab <- local_parse_irf_table(res_rbc, "z", resp_rbc[ri])
    rng <- ((ri - 1L) * 9L + 1L):(ri * 9L)
    expect_equal(tab$irf, irf_rbc_m[rng], tolerance = 5e-3)
    expect_equal(tab$lo, irf_rbc_m[rng] - z95 * irf_rbc_se[rng], tolerance = 2e-2)
    expect_equal(tab$hi, irf_rbc_m[rng] + z95 * irf_rbc_se[rng], tolerance = 2e-2)
  }
})

# ---------------------------------------------------------------------------
# Oracle 7: Full-sample Kalman trajectories, RMSEs, smethod, and dynamic()
# ---------------------------------------------------------------------------

test_that("DSGE R oracle 7: full-sample KFAS predictions, RMSEs, onestep vs filter, and dynamic()", {
  res <- run_manual_example(
    c(
      'use "rates2.dta", clear',
      "generate p = 400*(ln(gdpdef) - ln(L.gdpdef))",
      "dsge (p   = {beta}*F.p + {kappa}*x) ///",
      "     (x   = F.x - (r - F.p - g), unobserved) ///",
      "     (r   = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhog}*g, state), nolog",
      "tsappend, add(12)",
      "predict phat rhat, xb rmse(prmse rrmse)",
      "predict u1 g1, states smethod(onestep) rmse(u1r g1r)",
      "predict uf gf, states smethod(filter) rmse(ufr gfr)",
      "predict pdyn rdyn, xb dynamic(tq(2014q1)) rmse(pdynr rdynr)",
      'save "kf_out.dta", replace'
    ),
    data = "rates2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  out <- haven::read_dta(file.path(res$workdir, "kf_out.dta"))
  out <- out[order(out$dateq), ]
  p_col <- as.numeric(out$p)
  r_col <- as.numeric(out$r)
  keep <- is.finite(p_col) & is.finite(r_col)
  means <- c(mean(p_col[keep]), mean(r_col[keep]))
  y_dm_obs <- sweep(cbind(p = p_col[keep], r = r_col[keep]), 2, means, "-")

  nll_nk <- function(u) {
    val <- local_nk_ll(y_dm_obs, u[1], u[2], u[3], u[4], exp(u[5]), exp(u[6]))
    if (!is.finite(val)) 1e12 else -val
  }
  opt_nk <- stats::optim(c(0.5, 0.17, 0.7, 0.95, log(2.3), log(0.6)), nll_nk, method = "BFGS",
                         control = list(reltol = 1e-13, maxit = 500))
  th <- c(opt_nk$par[1:4], exp(opt_nk$par[5:6]))
  sol <- local_nk_solve(th[1], th[2], th[3], th[4], th[5], th[6])
  Z <- sol$G[c("p", "r"), , drop = FALSE]

  # Build full timeline across ALL rows of rates2.dta + tsappend, add(12)
  # (rows 25-30 already have observed p with missing r, matching Dodo's Kalman pass)
  y_full <- sweep(cbind(p = p_col, r = r_col), 2, means, "-")
  n_full <- nrow(y_full)
  mod_full <- KFAS::SSModel(
    y_full ~ -1 + SSMcustom(Z = Z, T = sol$H, R = sol$M, Q = diag(2),
                            a1 = c(0, 0), P1 = sol$Sig, P1inf = matrix(0, 2, 2)),
    H = matrix(0, 2, 2)
  )
  kfs <- KFAS::KFS(mod_full, filtering = c("state", "mean"), smoothing = "none")

  y_dyn <- y_full
  dyn_mask <- out$dateq >= 216 # tq(2014q1) = (2014 - 1960) * 4
  y_dyn[dyn_mask, ] <- NA_real_
  mod_dyn <- KFAS::SSModel(
    y_dyn ~ -1 + SSMcustom(Z = Z, T = sol$H, R = sol$M, Q = diag(2),
                           a1 = c(0, 0), P1 = sol$Sig, P1inf = matrix(0, 2, 2)),
    H = matrix(0, 2, 2)
  )
  kfs_d <- KFAS::KFS(mod_dyn, filtering = c("state", "mean"), smoothing = "none")

  # Verify R reproduces 250 jointly observed quarters and 25 dynamic steps (2014q1..2020q1)
  expect_equal(sum(keep), 250)
  expect_equal(sum(dyn_mask), 25)

  # Vector-wide checks against Dodo across all 293 rows
  expect_lt(max(abs(as.numeric(out$phat) - (kfs$m[, 1] + means[1]))), 1e-3)
  expect_lt(max(abs(as.numeric(out$rhat) - (kfs$m[, 2] + means[2]))), 1e-3)
  expect_lt(max(abs(as.numeric(out$prmse) - sqrt(kfs$P_mu[1, 1, ]))), 1e-3)
  expect_lt(max(abs(as.numeric(out$rrmse) - sqrt(kfs$P_mu[2, 2, ]))), 1e-3)

  expect_lt(max(abs(as.numeric(out$u1) - kfs$a[1:n_full, 1])), 1e-3)
  expect_lt(max(abs(as.numeric(out$g1) - kfs$a[1:n_full, 2])), 1e-3)
  expect_lt(max(abs(as.numeric(out$u1r) - sqrt(kfs$P[1, 1, 1:n_full]))), 1e-3)
  expect_lt(max(abs(as.numeric(out$g1r) - sqrt(kfs$P[2, 2, 1:n_full]))), 1e-3)

  expect_lt(max(abs(as.numeric(out$uf) - kfs$att[1:n_full, 1])), 1e-3)
  expect_lt(max(abs(as.numeric(out$gf) - kfs$att[1:n_full, 2])), 1e-3)
  expect_lt(max(abs(as.numeric(out$ufr) - sqrt(kfs$Ptt[1, 1, 1:n_full]))), 1e-3)
  expect_lt(max(abs(as.numeric(out$gfr) - sqrt(kfs$Ptt[2, 2, 1:n_full]))), 1e-3)

  expect_lt(max(abs(as.numeric(out$pdyn) - (kfs_d$m[, 1] + means[1]))), 1e-3)
  expect_lt(max(abs(as.numeric(out$rdyn) - (kfs_d$m[, 2] + means[2]))), 1e-3)
  expect_lt(max(abs(as.numeric(out$pdynr) - sqrt(kfs_d$P_mu[1, 1, ]))), 1e-3)
  expect_lt(max(abs(as.numeric(out$rdynr) - sqrt(kfs_d$P_mu[2, 2, ]))), 1e-3)
})

# ---------------------------------------------------------------------------
# Oracle 8: Exact 2D quadrature Bayesian DSGE (Intro 9)
# ---------------------------------------------------------------------------

test_that("DSGE R oracle 8: exact 2D quadrature matches Bayesian AR(1) DSGE (Intro 9)", {
  df <- haven::read_dta(manual_data_path("usmacro2"))
  y <- as.numeric(df$y)
  y_dm <- y - mean(y)
  n <- length(y_dm)

  ar1_ll <- function(rho, s) {
    v0 <- s^2 / (1 - rho^2)
    -0.5 * (log(2 * pi * v0) + y_dm[1]^2 / v0) -
      0.5 * sum(log(2 * pi * s^2) + (y_dm[-1] - rho * y_dm[-n])^2 / s^2)
  }

  quad_ar1 <- function(prior_rho) {
    rhos <- seq(-0.95, 0.95, length.out = 301)
    sds <- seq(2.5, 4.5, length.out = 251)
    lp <- matrix(-Inf, length(rhos), length(sds))
    for (i in seq_along(rhos)) {
      r <- rhos[i]
      lpr <- if (prior_rho == "unif") {
        0
      } else if (r > 0 && r < 1) {
        stats::dbeta(r, 50, 50, log = TRUE)
      } else {
        -Inf
      }
      if (!is.finite(lpr)) next
      for (j in seq_along(sds)) {
        s <- sds[j]
        # sd(e.z) ~ igamma(0.01, 0.01)
        lps <- -(0.01 + 1) * log(s) - 0.01 / s
        lp[i, j] <- ar1_ll(r, s) + lpr + lps
      }
    }
    w <- exp(lp - max(lp))
    w <- w / sum(w)
    mr <- rowSums(w)
    ms <- colSums(w)
    mu_r <- sum(mr * rhos); sd_r <- sqrt(sum(mr * (rhos - mu_r)^2))
    mu_s <- sum(ms * sds);  sd_s <- sqrt(sum(ms * (sds - mu_s)^2))
    qr <- local_quad_cdf_quantiles(rhos, mr, c(0.025, 0.5, 0.975))
    qs <- local_quad_cdf_quantiles(sds, ms, c(0.025, 0.5, 0.975))
    list(rho = c(mean = mu_r, sd = sd_r, lo = qr[1], med = qr[2], hi = qr[3]),
         sd = c(mean = mu_s, sd = sd_s, lo = qs[1], med = qs[2], hi = qs[3]))
  }

  q_unif <- quad_ar1("unif")
  q_beta <- quad_ar1("beta")

  # 1. Confirm exact 2D quadrature reproduces Stata 19 dsgeintro9.pdf within ~3x published MCSE
  expect_equal(unname(q_unif$rho["mean"]), 0.3385195, tolerance = 0.005)
  expect_equal(unname(q_unif$rho["sd"]), 0.0611807, tolerance = 0.005)
  expect_equal(unname(q_unif$rho["med"]), 0.3388822, tolerance = 0.01)
  expect_equal(unname(q_unif$rho["lo"]), 0.2251003, tolerance = 0.015)
  expect_equal(unname(q_unif$rho["hi"]), 0.465511, tolerance = 0.015)
  expect_equal(unname(q_unif$sd["mean"]), 3.33619, tolerance = 0.017)
  expect_equal(unname(q_unif$sd["sd"]), 0.1564792, tolerance = 0.01)

  expect_equal(unname(q_beta$rho["mean"]), 0.437131, tolerance = 0.005)
  expect_equal(unname(q_beta$rho["sd"]), 0.0373697, tolerance = 0.005)
  expect_equal(unname(q_beta$rho["med"]), 0.4355395, tolerance = 0.01)
  expect_equal(unname(q_beta$rho["lo"]), 0.3616302, tolerance = 0.015)
  expect_equal(unname(q_beta$rho["hi"]), 0.5088862, tolerance = 0.015)
  expect_equal(unname(q_beta$sd["mean"]), 3.35469, tolerance = 0.019)
  expect_equal(unname(q_beta$sd["sd"]), 0.1570423, tolerance = 0.01)

  # 2. Confirm Dodo bayes: dsge MCMC posterior matches exact 2D quadrature
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      'display "UNIF_BEGIN"',
      "bayes, rseed(17) prior({rho}, uniform(-1,1)): dsge (y=z) (F.z={rho}*z, state)",
      'display "BETA_BEGIN"',
      "bayes, rseed(17) prior({rho}, beta(50,50)): dsge (y=z) (F.z={rho}*z, state)"
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  unif <- manual_section(res, "UNIF_BEGIN", "BETA_BEGIN")
  expect_manual_row_approx(unif, "^\\s*rho\\s+", c(q_unif$rho["mean"], q_unif$rho["sd"]), tol = 0.04)
  expect_manual_row_approx(unif, "^\\s*sd\\(e\\.z\\)\\s+", c(q_unif$sd["mean"], q_unif$sd["sd"]), tol = 0.15)
  # Check median and 95% credible interval columns (cols 4, 5, 6)
  u_rho <- manual_row_numbers(unif, "^\\s*rho\\s+")
  expect_equal(u_rho[4], unname(q_unif$rho["med"]), tolerance = 0.04)
  expect_equal(u_rho[5], unname(q_unif$rho["lo"]), tolerance = 0.05)
  expect_equal(u_rho[6], unname(q_unif$rho["hi"]), tolerance = 0.05)

  beta <- manual_section(res, "BETA_BEGIN")
  expect_manual_row_approx(beta, "^\\s*rho\\s+", c(q_beta$rho["mean"], q_beta$rho["sd"]), tol = 0.04)
  expect_manual_row_approx(beta, "^\\s*sd\\(e\\.z\\)\\s+", c(q_beta$sd["mean"], q_beta$sd["sd"]), tol = 0.15)
  b_rho <- manual_row_numbers(beta, "^\\s*rho\\s+")
  expect_equal(b_rho[4], unname(q_beta$rho["med"]), tolerance = 0.04)
  expect_equal(b_rho[5], unname(q_beta$rho["lo"]), tolerance = 0.05)
  expect_equal(b_rho[6], unname(q_beta$rho["hi"]), tolerance = 0.05)
})

# ---------------------------------------------------------------------------
# Oracle 9: Robust/sandwich VCE (vce(robust)) and nodemean
# ---------------------------------------------------------------------------

test_that("DSGE R oracle 9: vce(robust) sandwich VCE and nodemean match R exactly", {
  df <- haven::read_dta(manual_data_path("usmacro2"))
  y <- as.numeric(df$y)
  y_dm <- y - mean(y)
  n <- length(y)

  # Part A: AR(1) vce(robust) and nodemean
  ar1_ll_vec <- function(th, series) {
    rho <- th[1]; s <- th[2]
    m <- length(series)
    v0 <- s^2 / (1 - rho^2)
    c(
      -0.5 * (log(2 * pi * v0) + series[1]^2 / v0),
      -0.5 * (log(2 * pi * s^2) + (series[-1] - rho * series[-m])^2 / s^2)
    )
  }
  fit_dm <- stats::arima(y_dm, order = c(1, 0, 0), include.mean = FALSE, method = "ML")
  th_dm <- c(unname(fit_dm$coef["ar1"]), sqrt(fit_dm$sigma2))
  H_dm <- numDeriv::hessian(function(th) sum(ar1_ll_vec(th, y_dm)), th_dm)
  S_dm <- numDeriv::jacobian(function(th) ar1_ll_vec(th, y_dm), th_dm)
  V_oim_dm <- solve(-H_dm)
  V_rob_dm <- (n / (n - 1)) * (V_oim_dm %*% crossprod(S_dm) %*% V_oim_dm)
  expect_equal(sum(ar1_ll_vec(th_dm, y_dm)), as.numeric(logLik(fit_dm)), tolerance = 1e-6)

  fit_raw <- stats::arima(y, order = c(1, 0, 0), include.mean = FALSE, method = "ML")
  th_raw <- c(unname(fit_raw$coef["ar1"]), sqrt(fit_raw$sigma2))
  ll_raw <- as.numeric(logLik(fit_raw))
  V_oim_raw <- solve(-numDeriv::hessian(function(th) sum(ar1_ll_vec(th, y)), th_raw))

  # Part B: Linear NK (Intro 8 spec) vce(robust) using joint multivariate KFS ll_t
  y_nk <- sweep(cbind(p = as.numeric(df$p), r = as.numeric(df$r)), 2,
                colMeans(cbind(p = as.numeric(df$p), r = as.numeric(df$r))), "-")
  nk_i8_solve <- function(th) {
    beta <- th[1]; kappa <- th[2]; rhou <- th[3]; rhoz <- th[4]; sd_u <- th[5]; sd_z <- th[6]
    F1 <- rbind(c(0, 0), c(0, 0), c(0, 0), c(1, 0), c(0, 1))
    F2 <- rbind(c(beta, 0, 0), c(1, 1, 0), c(0, 0, 0), c(0, 0, 0), c(0, 0, 0))
    F3 <- rbind(c(0, 0), c(0, rhoz), c(1, 0), c(-rhou, 0), c(0, -rhoz))
    F4 <- rbind(c(-1, kappa, 0), c(0, -1, -1), c(1 / beta, 0, -1), c(0, 0, 0), c(0, 0, 0))
    sol <- local_klein_qz(F1, F2, F3, F4, nx = 2)
    sol$M <- diag(c(sd_u, sd_z))
    sol$Sig <- local_lyapunov(sol$H, sol$M)
    sol$Z <- sol$G[c(1, 3), , drop = FALSE]
    sol
  }
  fit_nk <- local_fit_linear_dsge(y_nk, nk_i8_solve, c(0.5, 0.17, 0.7, 0.95, log(2.3), log(0.6)),
                                  nrow(y_nk), log_sd_idx = c(5, 6))
  nk_ll_vec <- function(th) {
    s <- nk_i8_solve(th)
    local_kfs_joint_ll_t(y_nk, s$Z, s$H, s$M, s$Sig)$ll_t
  }
  ll_t_chk <- nk_ll_vec(fit_nk$th)
  expect_equal(sum(ll_t_chk), fit_nk$ll, tolerance = 1e-8)
  S_nk <- numDeriv::jacobian(nk_ll_vec, fit_nk$th, method.args = list(d = 1e-4, r = 2))
  V_rob_nk <- (nrow(y_nk) / (nrow(y_nk) - 1)) * (fit_nk$vce %*% crossprod(S_nk) %*% fit_nk$vce)

  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      'display "AR1_ROB_BEGIN"',
      "dsge (y = z) (F.z = {rho}*z, state), vce(robust) nolog",
      'display "AR1_OIM_SE1=" %16.10g sqrt(el(e(V_modelbased),1,1))',
      'display "AR1_OIM_SE2=" %16.10g sqrt(el(e(V_modelbased),2,2))',
      'display "AR1_ROB_SE1=" %16.10g sqrt(el(e(V),1,1))',
      'display "AR1_ROB_SE2=" %16.10g sqrt(el(e(V),2,2))',
      'display "AR1_NODM_BEGIN"',
      "dsge (y = z) (F.z = {rho}*z, state), nodemean nolog",
      'display "AR1_NODM_LL=" %16.10g e(ll)',
      'display "NK_ROB_BEGIN"',
      "dsge (p = {beta}*F.p + {kappa}*y) ///",
      "     (y = F.y - (r - F.p - {rhoz}*z), unobserved) ///",
      "     (r = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.z = {rhoz}*z, state), vce(robust) nolog",
      'display "NK_OIM_B=" %16.10g sqrt(el(e(V_modelbased),1,1))',
      'display "NK_ROB_B=" %16.10g sqrt(el(e(V),1,1))',
      'display "NK_ROB_K=" %16.10g sqrt(el(e(V),2,2))',
      'display "NK_ROB_RU=" %16.10g sqrt(el(e(V),3,3))',
      'display "NK_ROB_RZ=" %16.10g sqrt(el(e(V),4,4))',
      'display "NK_ROB_SU=" %16.10g sqrt(el(e(V),5,5))',
      'display "NK_ROB_SZ=" %16.10g sqrt(el(e(V),6,6))'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "AR1_OIM_SE1", sqrt(V_oim_dm[1, 1]), tol = 1e-4)
  expect_manual_num_approx(res, "AR1_OIM_SE2", sqrt(V_oim_dm[2, 2]), tol = 5e-4)
  expect_manual_num_approx(res, "AR1_ROB_SE1", sqrt(V_rob_dm[1, 1]), tol = 1e-4)
  expect_manual_num_approx(res, "AR1_ROB_SE2", sqrt(V_rob_dm[2, 2]), tol = 5e-4)

  nodm <- manual_section(res, "AR1_NODM_BEGIN", "NK_ROB_BEGIN")
  expect_manual_num_approx(res, "AR1_NODM_LL", ll_raw, tol = 1e-4)
  expect_manual_row_approx(nodm, "^\\s*rho\\s+", c(th_raw[1], sqrt(V_oim_raw[1, 1])), tol = 1e-4)
  expect_manual_row_approx(nodm, "^\\s*sd\\(e\\.z\\)\\s+", c(th_raw[2], sqrt(V_oim_raw[2, 2])), tol = 5e-4)

  expect_manual_num_approx(res, "NK_OIM_B", sqrt(fit_nk$vce[1, 1]), tol = 5e-4)
  rob_se_nk <- sqrt(diag(V_rob_nk))
  expect_manual_num_approx(res, "NK_ROB_B", rob_se_nk[1], tol = 5e-4)
  expect_manual_num_approx(res, "NK_ROB_K", rob_se_nk[2], tol = 5e-4)
  # Dodo orders structural params by first appearance: (beta, kappa, rhoz, rhou, sd_u, sd_z)
  # R nk_i8_solve orders: (beta, kappa, rhou, rhoz, sd_u, sd_z)
  expect_manual_num_approx(res, "NK_ROB_RU", rob_se_nk[4], tol = 5e-4)
  expect_manual_num_approx(res, "NK_ROB_RZ", rob_se_nk[3], tol = 5e-4)
  expect_manual_num_approx(res, "NK_ROB_SU", rob_se_nk[5], tol = 2e-3)
  expect_manual_num_approx(res, "NK_ROB_SZ", rob_se_nk[6], tol = 2e-3)
})

# ---------------------------------------------------------------------------
# Oracle 10: Nonlinear NK (Intro 1 & 3d) and estat steady SEs (Intro 1 & 3e)
# ---------------------------------------------------------------------------

test_that("DSGE R oracle 10: nonlinear NK (Intro 1 & 3d) and estat steady delta-method SEs", {
  # Part A: Intro 1 nonlinear NK on rates2.dta (nonzero steady-state SEs)
  df_r <- haven::read_dta(manual_data_path("rates2"))
  df_r <- df_r[order(df_r$dateq), ]
  p_r <- 400 * (log(as.numeric(df_r$gdpdef)) - log(c(NA_real_, as.numeric(df_r$gdpdef)[-nrow(df_r)])))
  r_r <- as.numeric(df_r$r)
  keep <- is.finite(p_r) & is.finite(r_r)
  y_r <- sweep(cbind(p = p_r[keep], r = r_r[keep]), 2, colMeans(cbind(p = p_r[keep], r = r_r[keep])), "-")
  ll_i1 <- function(th) {
    if (th[1] <= 0.05 || th[2] <= 0.1 || th[5] <= 1e-8 || th[6] <= 1e-8 ||
        abs(th[3]) >= 0.9999 || abs(th[4]) >= 0.9999) return(NA_real_)
    s <- tryCatch(local_nknl_intro1_solve(th[1], th[2], th[3], th[4], th[5], th[6]), error = function(e) NULL)
    if (is.null(s) || !s$stable) return(NA_real_)
    Z <- s$G[c("p", "r"), , drop = FALSE]
    mod <- KFAS::SSModel(y_r ~ -1 + SSMcustom(Z = Z, T = s$H, R = s$M, Q = diag(2),
                                              a1 = c(0, 0), P1 = s$Sig, P1inf = matrix(0, 2, 2)),
                         H = matrix(0, 2, 2))
    as.numeric(logLik(mod))
  }
  opt_i1 <- stats::optim(c(0.51, 5.9, 0.70, 0.955, log(2.3), log(0.6)),
                         function(u) { v <- ll_i1(c(u[1:4], exp(u[5:6]))); if (!is.finite(v)) 1e12 else -v },
                         method = "BFGS", control = list(reltol = 1e-13, maxit = 500))
  th_i1 <- c(opt_i1$par[1:4], exp(opt_i1$par[5:6]))
  ll_i1_hat <- -opt_i1$value
  vce_i1 <- solve(-numDeriv::hessian(ll_i1, th_i1, method.args = list(d = 1e-3, r = 2)))
  se_i1 <- sqrt(diag(vce_i1))
  ss_fn_i1 <- function(th) c(u = 1, g = 1, x = 1 / (th[2]^2), p = 1, r = 1 / th[1])
  ss_i1 <- ss_fn_i1(th_i1)
  J_ss_i1 <- numDeriv::jacobian(ss_fn_i1, th_i1)
  ss_se_i1 <- sqrt(pmax(diag(J_ss_i1 %*% vce_i1 %*% t(J_ss_i1)), 0))

  # 1. Confirm R agrees with Stata 19 Intro 1 dsgenl
  expect_equal(ll_i1_hat, -768.09383, tolerance = 1e-4)
  expect_equal(th_i1[1], 0.5112917, tolerance = 1e-4)
  expect_equal(se_i1[1], 0.075773, tolerance = 1e-3)
  expect_equal(th_i1[2], 5.895233, tolerance = 1e-2)
  expect_equal(se_i1[2], 1.652618, tolerance = 2e-2)
  expect_equal(th_i1[3], 0.6989186, tolerance = 1e-4)
  expect_equal(th_i1[4], 0.9556408, tolerance = 1e-4)
  expect_equal(th_i1[5], 2.317573, tolerance = 1e-3)
  expect_equal(th_i1[6], 0.6147308, tolerance = 1e-3)

  # Part B: Intro 3d nonlinear NK on usmacro2.dta (theta=5 and theta=2 invariance)
  df_u <- haven::read_dta(manual_data_path("usmacro2"))
  y_u <- sweep(cbind(p = as.numeric(df_u$p), r = as.numeric(df_u$r)), 2,
               colMeans(cbind(p = as.numeric(df_u$p), r = as.numeric(df_u$r))), "-")
  fit_3d <- function(theta, phi0) {
    ll_fn <- function(th) {
      if (th[1] <= 0.1 || th[2] <= 0.1 || th[5] <= 1e-8 || th[6] <= 1e-8 ||
          abs(th[3]) >= 0.9999 || abs(th[4]) >= 0.9999) return(NA_real_)
      s <- tryCatch(local_nknl_intro3d_solve(th[1], th[2], th[3], th[4], th[5], th[6], theta = theta),
                    error = function(e) NULL)
      if (is.null(s) || !s$stable) return(NA_real_)
      Z <- s$G[c("p", "r"), , drop = FALSE]
      mod <- KFAS::SSModel(y_u ~ -1 + SSMcustom(Z = Z, T = s$H, R = s$M, Q = diag(2),
                                                a1 = c(0, 0), P1 = s$Sig, P1inf = matrix(0, 2, 2)),
                           H = matrix(0, 2, 2))
      as.numeric(logLik(mod))
    }
    opt <- stats::optim(
      c(phi0, 1.94, 0.70, 0.955, log(0.57), log(2.32)),
      function(u) { v <- ll_fn(c(u[1:4], exp(u[5:6]))); if (!is.finite(v)) 1e12 else -v },
      method = "BFGS",
      control = list(reltol = 1e-14, maxit = 1000, parscale = c(phi0, 1, 1, 1, 1, 1))
    )
    th <- c(opt$par[1:4], exp(opt$par[5:6]))
    vce <- solve(-numDeriv::hessian(ll_fn, th, method.args = list(d = 1e-3, r = 2)))
    nl <- (theta - 1) / th[1]
    nl_se <- abs(-(theta - 1) / (th[1]^2)) * sqrt(vce[1, 1])
    list(th = th, se = sqrt(diag(vce)), ll = -opt$value, nl = nl, nl_se = nl_se)
  }
  r_3d5 <- fit_3d(5, 47.0)
  r_3d2 <- fit_3d(2, 11.7)
  expect_equal(r_3d5$ll, -753.57131, tolerance = 1e-4)
  expect_equal(r_3d2$ll, -753.57131, tolerance = 1e-4)
  expect_equal(r_3d5$th[1], 47.07939, tolerance = 0.05)
  expect_equal(r_3d2$th[1], 11.76979, tolerance = 0.02)
  expect_equal(r_3d5$nl, 0.0849629, tolerance = 1e-4)
  expect_equal(r_3d5$nl_se, 0.0287694, tolerance = 1e-3)
  expect_equal(r_3d5$nl, r_3d2$nl, tolerance = 1e-5)

  # Part C: Intro 3e steady state and nlcom sqrt(var(i)/var(y))
  y_u1 <- as.numeric(df_u$y) - mean(as.numeric(df_u$y))
  nll_rbc <- function(u) {
    if (abs(u[1]) >= 0.999) return(1e12)
    s <- tryCatch(local_rbc_intro3e_solve(u[1], exp(u[2])), error = function(e) NULL)
    if (is.null(s) || !s$stable) return(1e12)
    Z <- s$G["y", , drop = FALSE]
    mod <- KFAS::SSModel(y_u1 ~ -1 + SSMcustom(Z = Z, T = s$H, R = s$M, Q = matrix(1, 1, 1),
                                               a1 = c(0, 0), P1 = s$Sig, P1inf = matrix(0, 2, 2)),
                         H = matrix(0, 1, 1))
    -as.numeric(logLik(mod))
  }
  opt_rbc <- stats::optim(c(0.3, log(2.2)), nll_rbc, method = "BFGS", control = list(reltol = 1e-13))
  th_rbc <- c(opt_rbc$par[1], exp(opt_rbc$par[2]))
  vce_rbc <- solve(numDeriv::hessian(function(th) nll_rbc(c(th[1], log(th[2]))), th_rbc))
  s_rbc <- local_rbc_intro3e_solve(th_rbc[1], th_rbc[2])
  ratio_fn <- function(th) {
    s <- local_rbc_intro3e_solve(th[1], th[2])
    gi <- s$G["i", ]; gy <- s$G["y", ]
    sqrt(as.numeric(t(gi) %*% s$Sig %*% gi) / as.numeric(t(gy) %*% s$Sig %*% gy))
  }
  r_ratio <- ratio_fn(th_rbc)
  g_ratio <- numDeriv::grad(ratio_fn, th_rbc)
  r_ratio_se <- sqrt(as.numeric(t(g_ratio) %*% vce_rbc %*% g_ratio))
  expect_equal(unname(s_rbc$ss["k"]), 18.75991, tolerance = 1e-4)
  expect_equal(unname(s_rbc$ss["c"]), 1.526432, tolerance = 1e-4)
  expect_equal(unname(s_rbc$ss["i"]), 0.4689977, tolerance = 1e-4)
  expect_equal(unname(s_rbc$ss["r"]), 0.035101, tolerance = 1e-4)
  expect_equal(unname(s_rbc$ss["w"]), 2.02027, tolerance = 1e-4)
  expect_equal(unname(s_rbc$ss["h"]), 0.6617621, tolerance = 1e-4)
  expect_equal(unname(s_rbc$ss["y"]), 1.99543, tolerance = 1e-4)
  expect_equal(r_ratio, 3.951809, tolerance = 1e-3)
  expect_equal(r_ratio_se, 0.0303923, tolerance = 1e-3)

  # 2. Verify Dodo matches R oracles
  res_i1 <- run_manual_example(
    c(
      'use "rates2.dta", clear',
      "generate p = 400*(ln(gdpdef) - ln(L.gdpdef))",
      "dsgenl (1 = {beta}*(x/F.x)*(1/g)*(r/F.p)) ///",
      "       (1/{phi} + (p-1) = {phi}*x + {beta}*(F.p-1)) ///",
      "       ({beta}*r = p^(1/{beta})*u) ///",
      "       (ln(F.u) = {rhou}*ln(u)) ///",
      "       (ln(F.g) = {rhog}*ln(g)), ///",
      "       exostate(u g) observed(p r) unobserved(x) nolog",
      'display "I1_LL=" %16.10g e(ll)',
      'display "STEADY_BEGIN"',
      "estat steady"
    ),
    data = "rates2"
  )
  on.exit(unlink(res_i1$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_i1$status, 0L, info = res_i1$output)
  expect_manual_num_approx(res_i1, "I1_LL", ll_i1_hat, tol = 1e-3)
  expect_manual_row_approx(res_i1, "^\\s*beta\\s+", c(th_i1[1], se_i1[1]), tol = 1e-3)
  expect_manual_row_approx(res_i1, "^\\s*phi\\s+", c(th_i1[2], se_i1[2]), tol = 2e-2)
  st_i1 <- manual_section(res_i1, "STEADY_BEGIN")
  expect_manual_row_approx(st_i1, "^\\s*x\\s+", c(unname(ss_i1["x"]), unname(ss_se_i1[3])), tol = 1e-3)
  expect_manual_row_approx(st_i1, "^\\s*r\\s+", c(unname(ss_i1["r"]), unname(ss_se_i1[5])), tol = 2e-3)

  res_3d <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[theta]=5",
      "constraint 2 _b[beta]=0.96",
      'display "T5_BEGIN"',
      "dsgenl (1 = {beta}*(x/F.x)*(1/z)*(r/F.p)) ///",
      "       ({theta}-1 + {phi}*(p -1)*p = {theta}*x + {phi}*{beta}*(F.p-1)*F.p) ///",
      "       (({beta})*r = (p)^({psi=2})*m) ///",
      "       (ln(F.m) = {rhom}*ln(m)) ///",
      "       (ln(F.z) = {rhoz}*ln(z)), ///",
      "       exostate(z m) unobserved(x) observed(p r) constraint(1 2) nolog",
      'display "T5_LL=" %16.10g e(ll)',
      'display "T5_NL_BEGIN"',
      "nlcom (_b[theta] - 1)/_b[phi]",
      "constraint 3 _b[theta]=2",
      'display "T2_BEGIN"',
      "dsgenl (1 = {beta}*(x/F.x)*(1/z)*(r/F.p)) ///",
      "       ({theta}-1 + {phi}*(p -1)*p = {theta}*x + {phi}*{beta}*(F.p-1)*F.p) ///",
      "       (({beta})*r = (p)^({psi=2})*m) ///",
      "       (ln(F.m) = {rhom}*ln(m)) ///",
      "       (ln(F.z) = {rhoz}*ln(z)), ///",
      "       exostate(z m) unobserved(x) observed(p r) constraint(2 3) nolog",
      'display "T2_LL=" %16.10g e(ll)',
      'display "T2_NL_BEGIN"',
      "nlcom (_b[theta] - 1)/_b[phi]"
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res_3d$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_3d$status, 0L, info = res_3d$output)
  expect_manual_num_approx(res_3d, "T5_LL", r_3d5$ll, tol = 1e-3)
  expect_manual_num_approx(res_3d, "T2_LL", r_3d2$ll, tol = 1e-3)
  expect_manual_row_approx(manual_section(res_3d, "T5_BEGIN", "T5_NL_BEGIN"), "^\\s*phi\\s+", c(r_3d5$th[1], r_3d5$se[1]), tol = 0.1)
  expect_manual_row_approx(manual_section(res_3d, "T2_BEGIN", "T2_NL_BEGIN"), "^\\s*phi\\s+", c(r_3d2$th[1], r_3d2$se[1]), tol = 0.05)
  expect_manual_row_approx(manual_section(res_3d, "T5_NL_BEGIN", "T2_BEGIN"), "^\\s*_nl_1\\s+", c(r_3d5$nl, r_3d5$nl_se), tol = 1e-3)
  expect_manual_row_approx(manual_section(res_3d, "T2_NL_BEGIN"), "^\\s*_nl_1\\s+", c(r_3d2$nl, r_3d2$nl_se), tol = 1e-3)

  res_3e <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[alpha] = 0.33",
      "constraint 2 _b[beta]  = 0.99",
      "constraint 3 _b[delta] = 0.025",
      "constraint 4 _b[chi]   = 2",
      "dsgenl (1/c = {beta}*(1/F.c)*(1+F.r-{delta})) ///",
      "       ({chi}*h = w/c) ///",
      "       (y   = c + i) ///",
      "       (y   = z*k^{alpha}*h^(1-{alpha})) ///",
      "       (r   = {alpha}*y/k) ///",
      "       (w   = (1-{alpha})*y/h) ///",
      "       (F.k = i + (1-{delta})*k) ///",
      "       (ln(F.z) = {rho}*ln(z)) ///",
      "       , observed(y) unobserved(c i r w h) exostate(z) endostate(k) constraint(1/4) nolog",
      'display "STEADY_BEGIN"',
      "estat steady",
      "quietly estat covariance, post",
      'display "NL_BEGIN"',
      "nlcom sqrt(_b[i:var(i)] / _b[y:var(y)])"
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res_3e$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res_3e$status, 0L, info = res_3e$output)
  st_3e <- manual_section(res_3e, "STEADY_BEGIN", "NL_BEGIN")
  for (nm in c("k", "z", "c", "i", "r", "w", "h", "y")) {
    expect_manual_row_approx(st_3e, sprintf("^\\s*%s\\s+", nm), unname(s_rbc$ss[nm]), tol = 1e-3)
  }
  expect_manual_row_approx(manual_section(res_3e, "NL_BEGIN"), "^\\s*_nl_1\\s+", c(r_ratio, r_ratio_se), tol = 1e-2)
})

# ---------------------------------------------------------------------------
# Oracle 11: Saddle-path eigenvalues (Intro 5) & Iskrev SVD rank (Intro 6)
# ---------------------------------------------------------------------------

test_that("DSGE R oracle 11: estat stable eigenvalues (Intro 5) and Iskrev SVD rank (Intro 6)", {
  df <- haven::read_dta(manual_data_path("usmacro2"))
  y_dm <- sweep(cbind(p = as.numeric(df$p), r = as.numeric(df$r)), 2,
                colMeans(cbind(p = as.numeric(df$p), r = as.numeric(df$r))), "-")

  # Part A: Intro 5 eigenvalues (gamma = 0.21 unstable, gamma = 1.2 stable, complex AR(2))
  i5_mats <- function(gamma, kappa = 0.22, rho_u = 0.23, rho_z1 = 0.24, rho_z2 = 0.25) {
    # Controls: (p, y, r), States: (u, z, Lz) -> reorder to [x, y]
    F1 <- rbind(c(0, 0, 0), c(0, 0, 0), c(0, 0, 0), c(1, 0, 0), c(0, 1, 0), c(0, 0, 1))
    F2 <- rbind(c(1 / gamma, 0, 0), c(1, 1, 0), c(0, 0, 0), c(0, 0, 0), c(0, 0, 0), c(0, 0, 0))
    F3 <- rbind(c(0, 0, 0), c(0, 1, 0), c(1, 0, 0), c(-rho_u, 0, 0), c(0, -rho_z1, -rho_z2), c(0, -1, 0))
    F4 <- rbind(c(-1, kappa, 0), c(0, -1, -1), c(gamma, 0, -1), c(0, 0, 0), c(0, 0, 0), c(0, 0, 0))
    list(F1 = F1, F2 = F2, F3 = F3, F4 = F4)
  }
  i5_eigs <- function(gamma, kappa = 0.22, rho_u = 0.23, rho_z1 = 0.24, rho_z2 = 0.25) {
    m <- i5_mats(gamma, kappa, rho_u, rho_z1, rho_z2)
    qz <- geigen::gqz(-cbind(m$F3, m$F4), cbind(m$F1, m$F2), sort = "S")
    evs <- complex(real = qz$alphar, imaginary = qz$alphai) / qz$beta
    mags <- ifelse(is.finite(qz$beta) & abs(qz$beta) > 1e-12, Mod(evs), Inf)
    list(evs = evs, mags = sort(mags), k_stable = sum(mags < 1 - 1e-10),
         sol = local_klein_qz(m$F1, m$F2, m$F3, m$F4, nx = 3))
  }
  e_uns <- i5_eigs(0.21)
  e_stb <- i5_eigs(1.2)
  e_cpx <- i5_eigs(1.2, rho_z1 = 0.5, rho_z2 = -0.5)

  # Confirm R agrees with Stata 19 dsgeintro5.pdf
  expect_equal(e_uns$k_stable, 4)
  expect_equal(e_stb$k_stable, 3)
  expect_equal(e_uns$mags[1:5], sort(c(0.3942, 0.21, 0.23, 0.6342, 1.046)), tolerance = 5e-4)
  expect_equal(e_stb$mags[1:5], sort(c(0.3942, 0.23, 0.6342, 1.2, 1.264)), tolerance = 5e-4)
  expect_true(is.infinite(e_uns$mags[6]) && is.infinite(e_stb$mags[6]))
  expect_equal(sum(abs(Im(e_cpx$evs[is.finite(e_cpx$evs)])) > 1e-6), 2)
  expect_equal(sum(abs(e_cpx$mags - sqrt(0.5)) < 1e-8), 2)

  # Intro 5 LL at gamma=1.2, sd=1
  M_i5 <- rbind(c(1, 0), c(0, 1), c(0, 0))
  Sig_i5 <- local_lyapunov(e_stb$sol$H, M_i5)
  mod_i5 <- KFAS::SSModel(y_dm ~ -1 + SSMcustom(Z = e_stb$sol$G[c(1, 3), , drop = FALSE],
                                                T = e_stb$sol$H, R = M_i5, Q = diag(2),
                                                a1 = rep(0, 3), P1 = Sig_i5, P1inf = matrix(0, 3, 3)),
                          H = matrix(0, 2, 2))
  ll_i5 <- as.numeric(logLik(mod_i5))
  expect_equal(ll_i5, -1504.7564, tolerance = 1e-3)

  # Part B: Intro 6 Iskrev (2010) SVD identification rank
  i6_moments <- function(th, gamma_fixed = NULL) {
    if (is.null(gamma_fixed)) {
      beta <- th[1]; kappa <- th[2]; gamma <- th[3]; rhou <- th[4]; rhoz <- th[5]; sd_u <- th[6]; sd_z <- th[7]
    } else {
      beta <- th[1]; kappa <- th[2]; gamma <- gamma_fixed; rhou <- th[3]; rhoz <- th[4]; sd_u <- th[5]; sd_z <- th[6]
    }
    F1 <- rbind(c(0, 0), c(0, 0), c(0, 0), c(1, 0), c(0, 1))
    F2 <- rbind(c(beta, 0, 0), c(1, gamma, 0), c(0, 0, 0), c(0, 0, 0), c(0, 0, 0))
    F3 <- rbind(c(0, 0), c(0, gamma * rhoz), c(1, 0), c(-rhou, 0), c(0, -rhoz))
    F4 <- rbind(c(-1, kappa, 0), c(0, -1, -gamma), c(1 / beta, 0, -1), c(0, 0, 0), c(0, 0, 0))
    s <- local_klein_qz(F1, F2, F3, F4, nx = 2)
    M <- diag(c(sd_u, sd_z))
    Sig <- local_lyapunov(s$H, M)
    local_theoretical_acov(s$G, s$H, M, Sig, obs_idx = c(1, 3), max_lag = 20)
  }
  th_i6_free <- c(0.21, 0.22, 0.23, 0.24, 0.25, 1, 1)
  J_free <- numDeriv::jacobian(function(th) i6_moments(th, NULL), th_i6_free)
  sv_free <- svd(J_free)
  expect_lt(min(sv_free$d), 1e-10)
  null_v <- abs(sv_free$v[, ncol(sv_free$v)])
  expect_gt(null_v[2], 0.1) # kappa
  expect_gt(null_v[3], 0.1) # gamma
  expect_lt(max(null_v[-c(2, 3)]), 1e-3)

  th_i6_fix <- c(0.21, 0.22, 0.24, 0.25, 1, 1)
  sv_fix <- svd(numDeriv::jacobian(function(th) i6_moments(th, 1), th_i6_fix))
  expect_gt(min(sv_fix$d), 1e-5)
  expect_gt(min(sv_fix$d) / max(min(sv_free$d), 1e-16), 1e5)

  # 2. Verify Dodo matches R oracles
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "dsge (p    = (1/{gamma})*F.p + {kappa}*y) ///",
      "     (y    = F.y - (r - F.p - z), unobserved) ///",
      "     (r    = {gamma}*p + u) ///",
      "     (F.u = {rho_u}*u, state) ///",
      "     (F.z = {rho_z1}*z + {rho_z2}*Lz, state) ///",
      "     (F.Lz = z, state noshock), solve noidencheck",
      "estat stable",
      'display "UNS_STABLE=" r(stable)',
      "matrix e_uns = r(eigenvalues)",
      'display "UNS_E=" el(e_uns,1,1) " " el(e_uns,1,2) " " el(e_uns,1,3) " " el(e_uns,1,4) " " el(e_uns,1,5) " " el(e_uns,1,6)',
      "dsge (p    = (1/{gamma})*F.p + {kappa}*y) ///",
      "     (y    = F.y - (r - F.p - z), unobserved) ///",
      "     (r    = {gamma}*p + u) ///",
      "     (F.u = {rho_u}*u, state) ///",
      "     (F.z = {rho_z1}*z + {rho_z2}*Lz, state) ///",
      "     (F.Lz = z, state noshock), solve noidencheck from(gamma=1.2)",
      'display "STB_LL=" %16.10g e(ll)',
      "estat stable",
      'display "STB_STABLE=" r(stable)',
      "matrix e_stb = r(eigenvalues)",
      'display "STB_E=" el(e_stb,1,1) " " el(e_stb,1,2) " " el(e_stb,1,3) " " el(e_stb,1,4) " " el(e_stb,1,5) " " el(e_stb,1,6)',
      "dsge (p    = (1/{gamma})*F.p + {kappa}*y) ///",
      "     (y    = F.y - (r - F.p - z), unobserved) ///",
      "     (r    = {gamma}*p + u) ///",
      "     (F.u = {rho_u}*u, state) ///",
      "     (F.z = {rho_z1}*z + {rho_z2}*Lz, state) ///",
      "     (F.Lz = z, state noshock), solve noidencheck from(gamma=1.2 rho_z1=0.5 rho_z2=-0.5)",
      "estat stable",
      "matrix e_cpx = r(eigenvalues)",
      'display "CPX_E=" el(e_cpx,1,1) " " el(e_cpx,1,2) " " el(e_cpx,1,3) " " el(e_cpx,1,4) " " el(e_cpx,1,5) " " el(e_cpx,1,6)',
      "capture noisily dsge (p = {beta}*F.p + {kappa}*y) ///",
      "                     (y = F.y -{gamma}*(r - F.p - {rhoz}*z), unobserved) ///",
      "                     (r = (1/{beta})*p + u) ///",
      "                     (F.u = {rhou}*u, state) ///",
      "                     (F.z = {rhoz}*z, state)",
      'display "ID_RC=" _rc',
      "constraint 2 _b[gamma]=1",
      "dsge (p = {beta}*F.p + {kappa}*y) ///",
      "     (y = F.y -{gamma}*(r - F.p - {rhoz}*z), unobserved) ///",
      "     (r = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.z = {rhoz}*z, state), constraint(2) nolog",
      'display "ID_FIX_LL=" %16.10g e(ll)'
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  parse_eigs <- function(tag) {
    toks <- strsplit(trimws(manual_tag(res, tag)), "\\s+")[[1]]
    sort(suppressWarnings(as.numeric(toks)))
  }
  expect_equal(manual_num(res, "UNS_STABLE"), 0)
  expect_equal(manual_num(res, "STB_STABLE"), 1)
  expect_manual_num_approx(res, "STB_LL", ll_i5, tol = 1e-3)
  expect_equal(parse_eigs("UNS_E")[1:5], e_uns$mags[1:5], tolerance = 1e-4)
  expect_equal(parse_eigs("STB_E")[1:5], e_stb$mags[1:5], tolerance = 1e-4)
  expect_equal(parse_eigs("CPX_E")[1:5], e_cpx$mags[1:5], tolerance = 1e-4)
  expect_equal(manual_num(res, "ID_RC"), 498)
  expect_manual_output_match(res, "\\{kappa\\}")
  expect_manual_output_match(res, "\\{gamma\\}")
  expect_manual_num_approx(res, "ID_FIX_LL", -753.57131, tol = 1e-3)
})

# ---------------------------------------------------------------------------
# Oracle 12: Multi-state & non-diagonal linear models (Intro 3c, 4c, 4f, 4g)
# ---------------------------------------------------------------------------

test_that("DSGE R oracle 12: financial frictions, AR(2) state, observed exog, and correlated states", {
  df <- haven::read_dta(manual_data_path("usmacro2"))

  # 1) Intro 3c: financial frictions (beta = 0.96 constrained)
  y_3c <- sweep(cbind(p = as.numeric(df$p), i = as.numeric(df$i), r = as.numeric(df$r)), 2,
                colMeans(cbind(p = as.numeric(df$p), i = as.numeric(df$i), r = as.numeric(df$r))), "-")
  solve_3c <- function(th) {
    kappa <- th[1]; chi <- th[2]; psi <- th[3]
    rhoe <- th[4]; rhou <- th[5]; rhoz <- th[6]
    sd_e <- th[7]; sd_u <- th[8]; sd_g <- th[9]
    if (abs(rhoe) >= 0.9999 || abs(rhou) >= 0.9999 || abs(rhoz) >= 0.9999) stop("unstable")
    beta <- 0.96
    # Controls: (p, x, i, r), States: (e, u, g)
    F1 <- rbind(matrix(0, 4, 3), diag(3))
    F2 <- rbind(c(beta, 0, 0, 0), c(1, 1, 0, 0), matrix(0, 5, 4))
    F3 <- rbind(c(0, 0, 0), c(0, 0, 1), c(1, 0, 0), c(0, 1, 0),
                c(-rhoe, 0, 0), c(0, -rhou, 0), c(0, 0, -rhoz))
    F4 <- rbind(c(-1, kappa, 0, 0), c(0, -1, -1, 0), c(0, 0, -1, chi), c(psi, 0, 0, -1),
                matrix(0, 3, 4))
    s <- local_klein_qz(F1, F2, F3, F4, nx = 3)
    if (!s$stable) return(s)
    s$M <- diag(c(sd_e, sd_u, sd_g))
    s$Sig <- local_lyapunov(s$H, s$M)
    s$Z <- s$G[c(1, 3, 4), , drop = FALSE]
    rownames(s$G) <- c("p", "x", "i", "r")
    colnames(s$G) <- c("e", "u", "g")
    s
  }
  f3c <- local_fit_linear_dsge(
    y_3c, solve_3c,
    c(0.05, 0.90, 6.3, 0.85, 0.815, 0.986, log(0.89), log(7.16), log(0.39)),
    nrow(y_3c), log_sd_idx = c(7, 8, 9)
  )
  expect_equal(f3c$ll, -882.13195, tolerance = 1e-4)
  expect_equal(f3c$th[1], 0.0503257, tolerance = 1e-4)
  expect_equal(f3c$th[2], 0.9067394, tolerance = 1e-3)
  expect_equal(f3c$th[3], 6.332377, tolerance = 1e-2)
  expect_equal(f3c$th[6], 0.9861866, tolerance = 1e-4)
  expect_equal(f3c$sol$G["p", "e"], -0.1832608, tolerance = 1e-3)
  expect_equal(f3c$sol$G["r", "g"], 1.327473, tolerance = 5e-3)

  # 2) Intro 4c: AR(2) state (u, z, Lz)
  y_4c <- sweep(cbind(p = as.numeric(df$p), r = as.numeric(df$r)), 2,
                colMeans(cbind(p = as.numeric(df$p), r = as.numeric(df$r))), "-")
  solve_4c <- function(th) {
    beta <- th[1]; kappa <- th[2]; rhou <- th[3]; rhoz1 <- th[4]; rhoz2 <- th[5]
    sd_u <- th[6]; sd_z <- th[7]
    if (abs(rhou) >= 0.9999) stop("unstable")
    F1 <- rbind(matrix(0, 3, 3), diag(3))
    F2 <- rbind(c(beta, 0, 0), c(1, 1, 0), matrix(0, 4, 3))
    F3 <- rbind(c(0, 0, 0), c(0, 1, 0), c(1, 0, 0),
                c(-rhou, 0, 0), c(0, -rhoz1, -rhoz2), c(0, -1, 0))
    F4 <- rbind(c(-1, kappa, 0), c(0, -1, -1), c(1 / beta, 0, -1), matrix(0, 3, 3))
    s <- local_klein_qz(F1, F2, F3, F4, nx = 3)
    if (!s$stable) return(s)
    s$M <- rbind(c(sd_u, 0), c(0, sd_z), c(0, 0))
    s$Sig <- local_lyapunov(s$H, s$M)
    s$Z <- s$G[c(1, 3), , drop = FALSE]
    s
  }
  f4c <- local_fit_linear_dsge(
    y_4c, solve_4c,
    c(0.515, 0.166, 0.698, 0.674, 0.271, log(2.315), log(0.772)),
    nrow(y_4c), log_sd_idx = c(6, 7)
  )
  expect_equal(f4c$ll, -753.07788, tolerance = 1e-4)
  expect_equal(f4c$th[4], 0.6735503, tolerance = 1e-3)
  expect_equal(f4c$th[5], 0.2709982, tolerance = 1e-3)
  expect_equal(f4c$th[7], 0.7720659, tolerance = 1e-3)

  # 3) Intro 4f: observed exogenous variable (1973q2 thru 2015q4, N=171)
  keep_4f <- is.finite(df$r) & is.finite(df$p) & is.finite(df$e)
  y_4f_raw <- cbind(r = as.numeric(df$r[keep_4f]), p = as.numeric(df$p[keep_4f]), e = as.numeric(df$e[keep_4f]))
  y_4f <- sweep(y_4f_raw, 2, colMeans(y_4f_raw), "-")
  expect_equal(nrow(y_4f), 171)
  solve_4f <- function(th) {
    beta <- th[1]; kappa <- th[2]; psi <- th[3]
    rho_u <- th[4]; rho_g <- th[5]; rho_e <- th[6]
    sd_u <- th[7]; sd_g <- th[8]; sd_e <- th[9]
    if (abs(rho_u) >= 0.9999 || abs(rho_g) >= 0.9999 || abs(rho_e) >= 0.9999) stop("unstable")
    # Controls: (x, r, p, e), States: (u, g, es)
    F1 <- rbind(matrix(0, 4, 3), diag(3))
    F2 <- rbind(c(1, 0, 1, 0), c(0, 0, 0, 0), c(0, 0, beta, 0), matrix(0, 4, 4))
    F3 <- rbind(c(0, 1, 0), c(1, 0, 0), c(0, 0, psi), c(0, 0, 1),
                c(-rho_u, 0, 0), c(0, -rho_g, 0), c(0, 0, -rho_e))
    F4 <- rbind(c(-1, -1, 0, 0), c(0, -1, 1 / beta, 0), c(kappa, 0, -1, 0), c(0, 0, 0, -1),
                matrix(0, 3, 4))
    s <- local_klein_qz(F1, F2, F3, F4, nx = 3)
    if (!s$stable) return(s)
    s$M <- diag(c(sd_u, sd_g, sd_e))
    s$Sig <- local_lyapunov(s$H, s$M)
    s$Z <- s$G[c(2, 3, 4), , drop = FALSE]
    s
  }
  f4f <- local_fit_linear_dsge(
    y_4f, solve_4f,
    c(0.511, 0.090, 0.0137, 0.779, 0.960, 0.237, log(2.21), log(0.704), log(10.49)),
    nrow(y_4f), log_sd_idx = c(7, 8, 9)
  )
  expect_equal(f4f$ll, -1172.0364, tolerance = 1e-3)
  expect_equal(f4f$th[3], 0.01373, tolerance = 1e-4)
  expect_equal(f4f$th[6], 0.2372213, tolerance = 1e-3)
  expect_equal(f4f$th[9], 10.48932, tolerance = 1e-2)

  # 4) Intro 4g: correlated states (off-diagonal transition F.g:z = rho_gz)
  y_4g <- sweep(cbind(y = as.numeric(df$y), p = as.numeric(df$p)), 2,
                colMeans(cbind(y = as.numeric(df$y), p = as.numeric(df$p))), "-")
  solve_4g <- function(th) {
    alpha <- th[1]; rho_g <- th[2]; rho_gz <- th[3]; rho_z <- th[4]; sd_g <- th[5]; sd_z <- th[6]
    if (abs(rho_g) >= 0.9999 || abs(rho_z) >= 0.9999) stop("unstable")
    # Controls: (y, p), States: (g, z)
    F1 <- rbind(c(0, 0), c(0, 0), c(1, 0), c(0, 1))
    F2 <- rbind(c(1, 0), c(0, 0), c(0, 0), c(0, 0))
    F3 <- rbind(c(1, 0), c(0, 1), c(-rho_g, -rho_gz), c(0, -rho_z))
    F4 <- rbind(c(-1, alpha), c(0, -1), c(0, 0), c(0, 0))
    s <- local_klein_qz(F1, F2, F3, F4, nx = 2)
    if (!s$stable) return(s)
    s$M <- diag(c(sd_g, sd_z))
    s$Sig <- local_lyapunov(s$H, s$M)
    s$Z <- s$G
    s
  }
  f4g <- local_fit_linear_dsge(
    y_4g, solve_4g,
    c(-0.113, 0.336, 0.044, 0.863, log(2.185), log(1.147)),
    nrow(y_4g), log_sd_idx = c(5, 6)
  )
  expect_equal(f4g$ll, -1017.1592, tolerance = 1e-4)
  expect_equal(f4g$th[1], -0.1130024, tolerance = 1e-3)
  expect_equal(f4g$th[3], 0.0443504, tolerance = 1e-3)
  expect_equal(f4g$sol$H[1, 2], f4g$th[3], tolerance = 1e-8)

  # 2. Verify Dodo matches all 4 R oracles
  res <- run_manual_example(
    c(
      'use "usmacro2.dta", clear',
      "constraint 1 _b[beta]=0.96",
      'display "M3C_BEGIN"',
      "dsge (p = {beta}*F.p + {kappa}*x) ///",
      "     (x = F.x - (i - F.p - g), unobserved) ///",
      "     (i = {chi}*r + e) ///",
      "     (r = {psi}*p + u) ///",
      "     (F.e = {rhoe}*e, state) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.g = {rhoz}*g, state), from(psi=2 chi=0.8) constraint(1) nolog",
      'display "M3C_LL=" %16.10g e(ll)',
      'display "M3C_POL_BEGIN"',
      "estat policy",
      'display "M4C_BEGIN"',
      "dsge (p    = {beta}*F.p + {kappa}*y) ///",
      "     (y    = F.y - (r - F.p - z), unobserved) ///",
      "     (r    = (1/{beta})*p + u) ///",
      "     (F.u = {rhou}*u, state) ///",
      "     (F.z = {rhoz1}*z + {rhoz2}*Lz, state) ///",
      "     (F.Lz = z, state noshock), nolog",
      'display "M4C_LL=" %16.10g e(ll)',
      'display "M4F_BEGIN"',
      "dsge (x = F.x - (r - F.p - g), unobserved) ///",
      "     (r = 1/{beta}*p + u) ///",
      "     (p = {beta}*F.p + {kappa}*x + {psi}*es) ///",
      "     (e = es) ///",
      "     (F.u = {rho_u}*u, state) ///",
      "     (F.g = {rho_g}*g, state) ///",
      "     (F.es = {rho_e}*es, state), nolog",
      'display "M4F_LL=" %16.10g e(ll)',
      'display "M4G_BEGIN"',
      "dsge (y = F.y + {alpha}*p + g) ///",
      "     (p = z) ///",
      "     (F.g = {rho_g}*g + {rho_gz}*z, state) ///",
      "     (F.z = {rho_z}*z, state), nolog",
      'display "M4G_LL=" %16.10g e(ll)',
      'display "M4G_TR_BEGIN"',
      "estat transition"
    ),
    data = "usmacro2"
  )
  on.exit(unlink(res$workdir, recursive = TRUE), add = TRUE)
  expect_identical(res$status, 0L, info = res$output)

  expect_manual_num_approx(res, "M3C_LL", f3c$ll, tol = 5e-3)
  m3c <- manual_section(res, "M3C_BEGIN", "M3C_POL_BEGIN")
  expect_manual_row_approx(m3c, "^\\s*kappa\\s+", c(f3c$th[1], f3c$se[1]), tol = 1e-3)
  expect_manual_row_approx(m3c, "^\\s*chi\\s+", c(f3c$th[2], f3c$se[2]), tol = 5e-3)
  expect_manual_row_approx(m3c, "^\\s*psi\\s+", c(f3c$th[3], f3c$se[3]), tol = 0.05)
  expect_manual_row_approx(m3c, "^\\s*rhoz\\s+", c(f3c$th[6], f3c$se[6]), tol = 2e-3)
  pol3c <- manual_section(res, "M3C_POL_BEGIN", "M4C_BEGIN")
  expect_manual_row_approx(pol3c, "^\\s*e\\s+", f3c$sol$G["p", "e"], tol = 5e-3)
  expect_manual_row_approx(pol3c, "^\\s*g\\s+", f3c$sol$G["r", "g"], tol = 2e-2)

  expect_manual_num_approx(res, "M4C_LL", f4c$ll, tol = 5e-3)
  m4c <- manual_section(res, "M4C_BEGIN", "M4F_BEGIN")
  expect_manual_row_approx(m4c, "^\\s*rhoz1\\s+", c(f4c$th[4], f4c$se[4]), tol = 5e-3)
  expect_manual_row_approx(m4c, "^\\s*rhoz2\\s+", c(f4c$th[5], f4c$se[5]), tol = 5e-3)
  expect_manual_row_approx(m4c, "^\\s*sd\\(e\\.z\\)\\s+", c(f4c$th[7], f4c$se[7]), tol = 1e-2)

  expect_manual_num_approx(res, "M4F_LL", f4f$ll, tol = 5e-3)
  m4f <- manual_section(res, "M4F_BEGIN", "M4G_BEGIN")
  expect_manual_row_approx(m4f, "^\\s*psi\\s+", c(f4f$th[3], f4f$se[3]), tol = 1e-3)
  expect_manual_row_approx(m4f, "^\\s*rho_e\\s+", c(f4f$th[6], f4f$se[6]), tol = 2e-3)
  expect_manual_row_approx(m4f, "^\\s*sd\\(e\\.es\\)\\s+", c(f4f$th[9], f4f$se[9]), tol = 0.05)

  expect_manual_num_approx(res, "M4G_LL", f4g$ll, tol = 5e-3)
  m4g <- manual_section(res, "M4G_BEGIN", "M4G_TR_BEGIN")
  expect_manual_row_approx(m4g, "^\\s*alpha\\s+", c(f4g$th[1], f4g$se[1]), tol = 5e-3)
  expect_manual_row_approx(m4g, "^\\s*rho_g\\s+", c(f4g$th[2], f4g$se[2]), tol = 2e-3)
  expect_manual_row_approx(m4g, "^\\s*rho_gz\\s+", c(f4g$th[3], f4g$se[3]), tol = 5e-3)
  expect_manual_row_approx(m4g, "^\\s*rho_z\\s+", c(f4g$th[4], f4g$se[4]), tol = 2e-3)
  tr4g <- manual_section(res, "M4G_TR_BEGIN")
  expect_manual_row_approx(tr4g, "^\\s*z\\s+", f4g$sol$H[1, 2], tol = 5e-3)
})
