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
