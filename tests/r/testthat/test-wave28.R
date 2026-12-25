test_that("xtabond2-droodman one-step difference GMM matches exact R Arellano-Bond oracle", {
  root <- repo_root()
  xt_dir <- file.path(root, "corpus", "projects", "xtabond2-droodman", "files")
  skip_if_not(dir.exists(xt_dir) && file.exists(file.path(xt_dir, "xtabond2.ado")))

  set.seed(2026)
  N <- 40
  T_per <- 5
  id <- rep(seq_len(N), each = T_per)
  t_var <- rep(seq_len(T_per), times = N)
  alpha <- rep(rnorm(N, sd = 0.8), each = T_per)
  x <- rnorm(N * T_per)
  e <- rnorm(N * T_per)
  y <- numeric(N * T_per)
  for (i in seq_len(N)) {
    idx <- ((i - 1) * T_per + 1):(i * T_per)
    y[idx[1]] <- alpha[idx[1]] + x[idx[1]] + e[idx[1]]
    for (tt in 2:T_per) {
      y[idx[tt]] <- 0.5 * y[idx[tt - 1]] + 1.2 * x[idx[tt]] + alpha[idx[tt]] + e[idx[tt]]
    }
  }
  df <- data.frame(id = id, t = t_var, x = x, y = y)

  # Exact R one-step Arellano-Bond Difference GMM oracle:
  # Equation in first differences for t = 3, 4, 5 (3 rows per group):
  #   dy_t = rho * d(L.y)_t + beta * dx_t + de_t
  # Instruments per group: standard D.x (col 1) and GMM-type L(2/4).y (i.e. L(1/4).L.y,
  #   for t=3: y1; for t=4: y1, y2; for t=5: y1, y2, y3 -> 6 cols) -> 7 total instruments.
  T_eff <- 3
  H <- matrix(c(
     2, -1,  0,
    -1,  2, -1,
     0, -1,  2
  ), nrow = T_eff, byrow = TRUE)
  k <- 2
  m <- 1 + 1 + 2 + 3 # D.x + (1 + 2 + 3) GMM lags
  ZX <- matrix(0, m, k)
  ZY <- matrix(0, m, 1)
  ZHZ <- matrix(0, m, m)
  dy_all <- numeric(0)
  dX_all <- matrix(0, 0, k)
  Z_all <- matrix(0, 0, m)
  for (i in seq_len(N)) {
    idx <- ((i - 1) * T_per + 1):(i * T_per)
    yi <- y[idx]
    xi <- x[idx]
    dyi <- c(yi[3] - yi[2], yi[4] - yi[3], yi[5] - yi[4])
    dLy <- c(yi[2] - yi[1], yi[3] - yi[2], yi[4] - yi[3])
    dxi <- c(xi[3] - xi[2], xi[4] - xi[3], xi[5] - xi[4])
    Xi <- cbind(dLy, dxi)
    Zi <- matrix(0, T_eff, m)
    Zi[, 1] <- dxi
    Zi[1, 2] <- yi[1]
    Zi[2, 3:4] <- yi[1:2]
    Zi[3, 5:7] <- yi[1:3]
    ZX <- ZX + t(Zi) %*% Xi
    ZY <- ZY + t(Zi) %*% dyi
    ZHZ <- ZHZ + t(Zi) %*% H %*% Zi
    dy_all <- c(dy_all, dyi)
    dX_all <- rbind(dX_all, Xi)
    Z_all <- rbind(Z_all, Zi)
  }
  W <- solve(ZHZ)
  bread <- solve(t(ZX) %*% W %*% ZX)
  b_hat <- as.numeric(bread %*% t(ZX) %*% W %*% ZY)
  ehat <- dy_all - as.numeric(dX_all %*% b_hat)
  sigma2 <- sum(ehat^2) / (length(ehat) - k)
  # Match xtabond2 one-step non-robust variance & Sargan scaling (no `small`):
  # sigma_e^2 = e'e / (2 * N_obs), with H diagonal = 2.
  s2_e <- sum(ehat^2) / (2 * length(ehat))
  V_hat <- s2_e * bread
  se_hat <- unname(sqrt(diag(V_hat)))
  Ze <- t(Z_all) %*% ehat
  sargan <- as.numeric(t(Ze) %*% W %*% Ze) / s2_e

  tmp <- tempfile("dodo-xtabond2-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  dta <- file.path(tmp, "panel.dta")
  haven::write_dta(df, dta)

  do_path <- file.path(tmp, "test_xtabond2.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', xt_dir),
    sprintf('do "%s"', file.path(xt_dir, "xtabond2.mata")),
    sprintf('use "%s", clear', dta),
    "xtset id t",
    "xtabond2 y L.y x, gmm(L.y) iv(x) nolevel",
    "display \"XT_N=\" e(N)",
    "display \"XT_J=\" e(j)",
    "display \"XT_LY=\" %16.8f _b[L.y]",
    "display \"XT_X=\" %16.8f _b[x]",
    "display \"XT_SE_LY=\" %16.8f _se[L.y]",
    "display \"XT_SE_X=\" %16.8f _se[x]",
    "display \"XT_SARG=\" %16.8f e(sargan)"
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  out <- res$output
  grab <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out))
    expect_gt(length(m), 0, label = paste("missing key", key))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  expect_equal(grab("XT_N"), N * T_eff)
  expect_equal(grab("XT_J"), m)
  expect_equal(grab("XT_LY"), b_hat[1], tolerance = 1e-6)
  expect_equal(grab("XT_X"), b_hat[2], tolerance = 1e-6)
  expect_equal(grab("XT_SE_LY"), se_hat[1], tolerance = 1e-6)
  expect_equal(grab("XT_SE_X"), se_hat[2], tolerance = 1e-6)
  expect_equal(grab("XT_SARG"), sargan, tolerance = 1e-6)
})

test_that("saudiwin-ordbetareg-stata matches exact R ordered beta MLE via ml model lf", {
  root <- repo_root()
  ob_dir <- file.path(root, "corpus", "projects", "saudiwin-ordbetareg-stata", "files")
  skip_if_not(dir.exists(ob_dir) && file.exists(file.path(ob_dir, "ordbetareg.ado")))

  set.seed(12345)
  N <- 400
  X <- rnorm(N)
  eta <- 0.5 + 1.0 * X
  mu <- plogis(eta)
  u <- runif(N)
  p0 <- 1 - plogis(qlogis(mu) - (-1))
  p1 <- plogis(qlogis(mu) - 1)
  outcome <- ifelse(u < p0, 0, ifelse(u > 1 - p1, 1, rbeta(N, mu * 2.0, (1 - mu) * 2.0)))
  df <- data.frame(X = X, outcome = outcome)

  # R exact ordered beta negative log-likelihood oracle
  nll <- function(par) {
    b1 <- par[1]
    b0 <- par[2]
    phi <- exp(par[3])
    c1 <- par[4]
    c2 <- c1 + exp(par[5])
    xb <- b0 + b1 * X
    m <- plogis(xb)
    ll0 <- log1p(-plogis(xb - c1))
    ll1 <- plogis(xb - c2, log.p = TRUE)
    llm <- log(plogis(xb - c1) - plogis(xb - c2)) +
      dbeta(pmin(pmax(outcome, 1e-12), 1 - 1e-12), m * phi, (1 - m) * phi, log = TRUE)
    -sum(ifelse(outcome == 0, ll0, ifelse(outcome == 1, ll1, llm)))
  }
  fit <- optim(c(1, 0.5, log(2), -1, log(2)), nll, method = "BFGS", control = list(reltol = 1e-13))
  r_ll <- -fit$value
  r_b1 <- fit$par[1]
  r_b0 <- fit$par[2]
  r_lnphi <- fit$par[3]
  r_c1 <- fit$par[4]
  r_c2 <- fit$par[4] + exp(fit$par[5])

  tmp <- tempfile("dodo-ordbeta-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  dta <- file.path(tmp, "ob.dta")
  haven::write_dta(df, dta)

  do_path <- file.path(tmp, "test_ob.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', ob_dir),
    sprintf('use "%s", clear', dta),
    "ordbetareg outcome X",
    "display \"OB_LL=\" %16.8f e(ll)",
    "display \"OB_B1=\" %16.8f _b[xb:X]",
    "display \"OB_B0=\" %16.8f _b[xb:_cons]",
    "display \"OB_PHI=\" %16.8f _b[phi:_cons]",
    "display \"OB_C1=\" %16.8f _b[cut1:_cons]",
    "display \"OB_C2=\" %16.8f _b[cut2:_cons]"
  ), do_path)

  res <- run_dodo(do_path, workdir = tmp, quiet = FALSE)
  out <- res$output
  grab <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*[-0-9.eE+]+"), out))
    expect_gt(length(m), 0, label = paste("missing key", key))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  expect_equal(grab("OB_LL"), r_ll, tolerance = 1e-3)
  expect_equal(grab("OB_B1"), r_b1, tolerance = 1e-3)
  expect_equal(grab("OB_B0"), r_b0, tolerance = 1e-3)
  expect_equal(grab("OB_PHI"), r_lnphi, tolerance = 1e-3)
  # Note: ord_beta_ll.ado line 11 parameterizes upper cutpoint as exp(cut1) + cut2.
  expect_equal(grab("OB_C1"), r_c1, tolerance = 1e-3)
  expect_equal(exp(grab("OB_C1")) + grab("OB_C2"), r_c2, tolerance = 1e-3)
})
