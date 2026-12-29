# Independent R oracle cross-checks for Stata 19 Extended Regression Models (ERM)
#
# Every test in this file independently computes expected estimates, SEs,
# log-likelihoods, and/or treatment effects in R and explicitly verifies BOTH:
#   (a) R agrees with the Stata 19 [ERM] manual's printed values (where applicable), and
#   (b) Dodo agrees with R's computed oracle values.
#
# Packages used: stats (lm, glm, optim), mvtnorm (Miwa exact bivariate normal CDF),
# sandwich (vcovHC), sampleSelection (Heckman ML), haven (via manual_data_path).

suppressPackageStartupMessages({
  library(mvtnorm)
  library(sandwich)
  library(sampleSelection)
})

# Exact Gauss-Legendre nodes/weights on [-1, 1] (computed via Newton on P_n).
gl_rule <- function(n = 24L) {
  m <- (n + 1L) %/% 2L
  nodes <- numeric(n)
  weights <- numeric(n)
  for (i in seq_len(m)) {
    z <- cos(pi * (i - 0.25) / (n + 0.5))
    for (iter in seq_len(20L)) {
      p1 <- 1.0
      p2 <- 0.0
      for (j in seq_len(n)) {
        p3 <- p2
        p2 <- p1
        p1 <- ((2 * j - 1) * z * p2 - (j - 1) * p3) / j
      }
      pp <- n * (z * p1 - p2) / (z * z - 1)
      dz <- p1 / pp
      z <- z - dz
      if (abs(dz) < 1e-15) break
    }
    nodes[i] <- -z
    nodes[n + 1L - i] <- z
    w <- 2.0 / ((1.0 - z * z) * pp * pp)
    weights[i] <- w
    weights[n + 1L - i] <- w
  }
  list(nodes = nodes, weights = weights)
}

# Vectorized exact bivariate normal CDF Phi2(a, b, rho) via smooth sin(theta)
# Plackett integral (singularity-free on [0, asin(rho)]).
.gl32 <- gl_rule(32L)
pbinorm_vec <- function(a, b, rho) {
  n <- length(a)
  base <- pnorm(a) * pnorm(b)
  if (abs(rho) < 1e-15) return(base)
  rho <- max(min(rho, 1 - 1e-12), -1 + 1e-12)
  th_max <- asin(rho)
  half <- 0.5 * th_max
  th <- half * (.gl32$nodes + 1.0)
  wt <- half * .gl32$weights
  sth <- sin(th)
  cth2 <- cos(th)^2
  acc <- numeric(n)
  for (q in seq_along(th)) {
    s <- sth[q]
    c2 <- cth2[q]
    z <- -(a * a - 2 * s * a * b + b * b) / (2 * c2)
    acc <- acc + wt[q] * exp(pmax(z, -745))
  }
  pmin(pmax(base + acc / (2 * pi), 0.0), 1.0)
}

# Numerical central-difference gradient of a scalar log-likelihood `fn(theta)`.
num_grad <- function(fn, theta, eps = 1e-6) {
  p <- length(theta)
  g <- numeric(p)
  for (j in seq_len(p)) {
    h <- eps * max(abs(theta[j]), 1.0)
    tp <- theta; tp[j] <- tp[j] + h
    tm <- theta; tm[j] <- tm[j] - h
    g[j] <- (fn(tp) - fn(tm)) / (2 * h)
  }
  g
}

# Numerical per-observation score matrix (N x p) for robust sandwich VCE.
num_scores <- function(fn_obs, theta, eps = 1e-6) {
  n <- length(fn_obs(theta))
  p <- length(theta)
  S <- matrix(0.0, nrow = n, ncol = p)
  for (j in seq_len(p)) {
    h <- eps * max(abs(theta[j]), 1.0)
    tp <- theta; tp[j] <- tp[j] + h
    tm <- theta; tm[j] <- tm[j] - h
    S[, j] <- (fn_obs(tp) - fn_obs(tm)) / (2 * h)
  }
  S
}

# Numerical negative Hessian via symmetric 2nd-order central differences.
num_neg_hess <- function(fn, theta, eps = 1e-4) {
  p <- length(theta)
  f0 <- fn(theta)
  hs <- eps * pmax(abs(theta), 1.0)
  nh <- matrix(0.0, nrow = p, ncol = p)
  for (i in seq_len(p)) {
    hi <- hs[i]
    tp <- theta; tp[i] <- tp[i] + hi
    tm <- theta; tm[i] <- tm[i] - hi
    nh[i, i] <- -(fn(tp) - 2 * f0 + fn(tm)) / (hi * hi)
    if (i < p) {
      for (j in (i + 1L):p) {
        hj <- hs[j]
        tpp <- theta; tpp[i] <- tpp[i] + hi; tpp[j] <- tpp[j] + hj
        tpm <- theta; tpm[i] <- tpm[i] + hi; tpm[j] <- tpm[j] - hj
        tmp <- theta; tmp[i] <- tmp[i] - hi; tmp[j] <- tmp[j] + hj
        tmm <- theta; tmm[i] <- tmm[i] - hi; tmm[j] <- tmm[j] - hj
        val <- -(fn(tpp) - fn(tpm) - fn(tmp) + fn(tmm)) / (4 * hi * hj)
        nh[i, j] <- val
        nh[j, i] <- val
      }
    }
  }
  nh
}

# Robust sandwich covariance (Stata ml convention: N/(N-1) finite-sample factor).
robust_vcov <- function(fn_ll, fn_obs, theta) {
  nh <- num_neg_hess(fn_ll, theta)
  bread <- solve(nh)
  S <- num_scores(fn_obs, theta)
  n <- nrow(S)
  meat <- crossprod(S)
  (n / (n - 1)) * bread %*% meat %*% bread
}

test_that("ERM R oracle helper: pbinorm_vec matches mvtnorm::pmvnorm(Miwa)", {
  grid <- expand.grid(
    a = c(-2.5, -0.7, 0.0, 1.3, 2.8),
    b = c(-1.9, -0.3, 0.4, 2.1),
    rho = c(-0.85, -0.35, 0.0, 0.42, 0.90)
  )
  for (r in unique(grid$rho)) {
    sub <- grid[grid$rho == r, ]
    got <- pbinorm_vec(sub$a, sub$b, r)
    exp_v <- vapply(seq_len(nrow(sub)), function(k) {
      as.numeric(mvtnorm::pmvnorm(
        lower = c(-Inf, -Inf),
        upper = c(sub$a[k], sub$b[k]),
        corr = matrix(c(1, r, r, 1), 2, 2),
        algorithm = mvtnorm::Miwa(steps = 128)
      ))
    }, numeric(1))
    expect_equal(got, exp_v, tolerance = 1e-8)
  }
})

test_that("ERM R oracle 1: Intro 7 (ermexample) eregress & eprobit via lm()/glm()", {
  df <- haven::read_dta(manual_data_path("ermexample"))
  df$y <- as.numeric(df$y)
  df$y_p <- as.numeric(df$y_p)
  df$x1 <- as.numeric(df$x1)
  df$x2 <- as.numeric(df$x2)
  df$group <- as.numeric(df$group)
  n <- nrow(df)

  # Linear model: eregress uses MLE variance (RSS/N) -> OIM vcov scales OLS vcov by df_r / N
  fit_lm <- lm(y ~ x1 + x2 + I(x1 * x2), data = df)
  v_mle <- vcov(fit_lm) * (df.residual(fit_lm) / n)
  cf_lin <- coef(fit_lm)
  lin_contrast <- function(idx) {
    c_vec <- c(0, 1, 0, mean(df$x2[idx]))
    est <- sum(c_vec * cf_lin)
    se <- sqrt(as.numeric(t(c_vec) %*% v_mle %*% c_vec))
    c(est = est, se = se, lo = est - qnorm(0.975) * se, hi = est + qnorm(0.975) * se)
  }
  r_lin_all <- lin_contrast(seq_len(n))
  r_lin_g0 <- lin_contrast(df$group == 0)
  r_lin_g1 <- lin_contrast(df$group == 1)
  r_lin_g2 <- lin_contrast(df$group == 2)

  # (a) Verify R agrees with Stata 19 [ERM] Intro 7 manual numbers
  expect_equal(unname(r_lin_all), c(1.109641, 0.1750625, 0.7665246, 1.452757), tolerance = 1e-5)
  expect_equal(unname(r_lin_g0), c(0.5561469, 0.1960937, 0.1718102, 0.9404835), tolerance = 1e-5)
  expect_equal(unname(r_lin_g1), c(1.123401, 0.1754062, 0.7796108, 1.46719), tolerance = 1e-5)
  expect_equal(unname(r_lin_g2), c(1.641114, 0.2153742, 1.218988, 2.063239), tolerance = 1e-5)

  # Probit model: glm(family=binomial("probit")) + observed information (OIM) to match eprobit VCE
  fit_pr <- glm(y_p ~ x1, data = df, family = binomial(link = "probit"))
  cf_pr <- unname(coef(fit_pr))
  ll_pr <- function(th) {
    eta <- th[1] + th[2] * df$x1
    sum(ifelse(df$y_p == 1, pnorm(eta, log.p = TRUE), pnorm(-eta, log.p = TRUE)))
  }
  v_pr <- solve(num_neg_hess(ll_pr, cf_pr))
  pr_contrast <- function(idx) {
    x <- df$x1[idx]
    eta1 <- cf_pr[1] + cf_pr[2] * x
    eta2 <- cf_pr[1] + cf_pr[2] * (x + 1)
    est <- mean(pnorm(eta2) - pnorm(eta1))
    d1 <- dnorm(eta1); d2 <- dnorm(eta2)
    grad <- c(mean(d2 - d1), mean(d2 * (x + 1) - d1 * x))
    se <- sqrt(as.numeric(t(grad) %*% v_pr %*% grad))
    c(est = est, se = se, lo = est - qnorm(0.975) * se, hi = est + qnorm(0.975) * se)
  }
  r_pr_all <- pr_contrast(seq_len(n))
  r_pr_g0 <- pr_contrast(df$group == 0)
  r_pr_g1 <- pr_contrast(df$group == 1)
  r_pr_g2 <- pr_contrast(df$group == 2)

  # (a) Verify R agrees with Stata 19 [ERM] Intro 7 manual numbers
  expect_equal(unname(r_pr_all), c(0.2961685, 0.0287644, 0.2397912, 0.3525458), tolerance = 1e-5)
  expect_equal(unname(r_pr_g0), c(0.3857775, 0.051078, 0.2856664, 0.4858885), tolerance = 1e-5)
  expect_equal(unname(r_pr_g1), c(0.2944176, 0.0294406, 0.2367152, 0.3521201), tolerance = 1e-5)
  expect_equal(unname(r_pr_g2), c(0.2096478, 0.0202614, 0.1699363, 0.2493594), tolerance = 1e-5)

  # (b) Verify Dodo agrees with R oracle values
  res <- run_manual_example(
    c(
      'use "ermexample.dta", clear',
      "eregress y x1 x2 c.x1#c.x2",
      'display "M1_BEGIN"',
      "margins, at(x1=generate(x1)) at(x1=generate(x1+1)) contrast(at(r) nowald)",
      'display "M2_BEGIN"',
      "margins, at(x1=generate(x1)) at(x1=generate(x1+1)) contrast(at(r) nowald) over(group)",
      "eprobit y_p x1",
      'display "M3_BEGIN"',
      "margins, at(x1=generate(x1)) at(x1=generate(x1+1)) contrast(at(r) nowald)",
      'display "M4_BEGIN"',
      "margins, at(x1=generate(x1)) at(x1=generate(x1+1)) contrast(at(r) nowald) over(group)"
    ),
    data = "ermexample"
  )
  expect_identical(res$status, 0L, info = res$output)

  m1 <- manual_section(res, "M1_BEGIN", "M2_BEGIN")
  m2 <- manual_section(res, "M2_BEGIN", "M3_BEGIN")
  m3 <- manual_section(res, "M3_BEGIN", "M4_BEGIN")
  m4 <- manual_section(res, "M4_BEGIN")
  expect_manual_row_approx(m1, "\\(2 vs 1\\)", unname(r_lin_all), tol = 1e-4, label = "Dodo vs R intro7 lin all")
  expect_manual_row_approx(m2, "\\(2 vs 1\\)\\s+0\\b", unname(r_lin_g0), tol = 1e-4, label = "Dodo vs R intro7 lin g0")
  expect_manual_row_approx(m2, "\\(2 vs 1\\)\\s+1\\b", unname(r_lin_g1), tol = 1e-4, label = "Dodo vs R intro7 lin g1")
  expect_manual_row_approx(m2, "\\(2 vs 1\\)\\s+2\\b", unname(r_lin_g2), tol = 1e-4, label = "Dodo vs R intro7 lin g2")
  expect_manual_row_approx(m3, "\\(2 vs 1\\)", unname(r_pr_all), tol = 1e-4, label = "Dodo vs R intro7 pr all")
  expect_manual_row_approx(m4, "\\(2 vs 1\\)\\s+0\\b", unname(r_pr_g0), tol = 1e-4, label = "Dodo vs R intro7 pr g0")
  expect_manual_row_approx(m4, "\\(2 vs 1\\)\\s+1\\b", unname(r_pr_g1), tol = 1e-4, label = "Dodo vs R intro7 pr g1")
  expect_manual_row_approx(m4, "\\(2 vs 1\\)\\s+2\\b", unname(r_pr_g2), tol = 1e-4, label = "Dodo vs R intro7 pr g2")
})

test_that("ERM R oracle 2: Example 2b (wageed) extreat via lm() + sandwich::vcovHC()", {
  df <- haven::read_dta(manual_data_path("wageed"))
  df$wage <- as.numeric(df$wage)
  df$age <- as.numeric(df$age)
  df$tenure <- as.numeric(df$tenure)
  df$college <- factor(as.numeric(df$college), levels = c(0, 1))
  n <- nrow(df)

  fit <- lm(wage ~ 0 + college + college:age + college:I(age^2) + college:tenure, data = df)
  cf <- coef(fit)
  res_vec <- residuals(fit)
  sig2 <- sum(res_vec^2) / n
  ll_r <- -0.5 * n * (log(2 * pi * sig2) + 1)
  # Stata ml robust uses N/(N-1) scaling on score meat with OIM bread (here HC0 * N/(N-1)).
  v_rob <- sandwich::vcovHC(fit, type = "HC0") * (n / (n - 1))
  se_rob <- sqrt(diag(v_rob))

  # ATET among college == 1 (unconditional SE combines parameter + subpop sampling variance)
  treated <- df$college == "1"
  X <- model.matrix(fit)
  X1 <- X; X1[, "college0"] <- 0; X1[, "college1"] <- 1
  X1[, "college0:age"] <- 0; X1[, "college1:age"] <- df$age
  X1[, "college0:I(age^2)"] <- 0; X1[, "college1:I(age^2)"] <- df$age^2
  X1[, "college0:tenure"] <- 0; X1[, "college1:tenure"] <- df$tenure
  X0 <- X; X0[, "college0"] <- 1; X0[, "college1"] <- 0
  X0[, "college0:age"] <- df$age; X0[, "college1:age"] <- 0
  X0[, "college0:I(age^2)"] <- df$age^2; X0[, "college1:I(age^2)"] <- 0
  X0[, "college0:tenure"] <- df$tenure; X0[, "college1:tenure"] <- 0
  diff_i <- as.numeric((X1 - X0) %*% cf)
  t_ind <- as.numeric(treated)
  atet <- sum(t_ind * diff_i) / sum(t_ind)
  # Linearized influence function for ATET with estimated beta and stochastic subpop indicator
  p_t <- mean(t_ind)
  g_beta <- colMeans((X1 - X0)[treated, , drop = FALSE])
  bread_ols <- solve(crossprod(X))
  psi_beta <- (X * res_vec) %*% (n * bread_ols %*% g_beta)
  psi_i <- (t_ind * (diff_i - atet)) / p_t + psi_beta
  se_atet <- sqrt(sum(psi_i^2) / (n * (n - 1)))

  # (a) Verify R agrees with Stata 19 [ERM] Example 2b manual values
  expect_equal(ll_r, -13989.586, tolerance = 1e-3)
  expect_equal(sig2, 6.20477, tolerance = 1e-4)
  expect_equal(unname(c(cf["college0:age"], se_rob["college0:age"])), c(0.2454534, 0.0180052), tolerance = 1e-5)
  expect_equal(unname(c(cf["college1:age"], se_rob["college1:age"])), c(0.7042756, 0.0225386), tolerance = 1e-5)
  expect_equal(c(atet, se_atet), c(7.62719, 0.0863465), tolerance = 1e-4)

  # (b) Verify Dodo agrees with R oracle values
  res <- run_manual_example(
    c(
      'use "wageed.dta", clear',
      "eregress wage c.age##c.age tenure, extreat(college) vce(robust)",
      'display "ATET_BEGIN"',
      "estat teffects, atet"
    ),
    data = "wageed"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Log pseudolikelihood\\s*=", ll_r, tol = 1e-2, label = "Dodo vs R ex2b ll")
  expect_manual_row_approx(res, "^\\s*No\\s+", unname(c(cf["college0:age"], se_rob["college0:age"])), tol = 1e-4, occurrence = 1L, label = "Dodo vs R ex2b age No")
  expect_manual_row_approx(res, "^\\s*Yes\\s+", unname(c(cf["college1:age"], se_rob["college1:age"])), tol = 1e-4, occurrence = 1L, label = "Dodo vs R ex2b age Yes")
  expect_manual_row_approx(res, "var\\(e\\.wage\\)", sig2, tol = 1e-3, label = "Dodo vs R ex2b var")
  atet_sec <- manual_section(res, "ATET_BEGIN")
  expect_manual_row_approx(atet_sec, "\\(Yes vs No\\)", c(atet, se_atet), tol = 1e-3, label = "Dodo vs R ex2b ATET")
})

test_that("ERM R oracle 3: Example 1a (class10) eregress endogenous FIML", {
  df <- haven::read_dta(manual_data_path("class10"))
  d <- df[!is.na(df$gpa) & !is.na(df$hsgpa) & !is.na(df$income) & !is.na(df$hscomp), ]
  gpa <- as.numeric(d$gpa)
  hsgpa <- as.numeric(d$hsgpa)
  inc <- as.numeric(d$income)
  hsc <- as.numeric(d$hscomp)
  hc2 <- as.numeric(hsc == 2)
  hc3 <- as.numeric(hsc == 3)

  X_g <- cbind(inc, hsgpa, 1)
  X_h <- cbind(inc, hc2, hc3, 1)

  # Exact bivariate normal FIML: theta = (b_g[1:3], b_h[1:4], ln_sig_g, ln_sig_h, atanh_rho)
  ll_fn <- function(th) {
    mu_g <- as.numeric(X_g %*% th[1:3])
    mu_h <- as.numeric(X_h %*% th[4:7])
    sg <- exp(th[8])
    sh <- exp(th[9])
    rho <- tanh(th[10])
    e_h <- hsgpa - mu_h
    mu_c <- mu_g + rho * (sg / sh) * e_h
    sc <- sg * sqrt(1 - rho * rho)
    sum(dnorm(hsgpa, mu_h, sh, log = TRUE) + dnorm(gpa, mu_c, sc, log = TRUE))
  }
  ols_g <- coef(lm(gpa ~ inc + hsgpa))
  ols_h <- coef(lm(hsgpa ~ inc + hc2 + hc3))
  init <- unname(c(ols_g[2], ols_g[3], ols_g[1], ols_h[2], ols_h[3], ols_h[4], ols_h[1], log(0.4), log(0.25), 0.1))
  opt <- optim(init, ll_fn, method = "BFGS", control = list(fnscale = -1, reltol = 1e-13, maxit = 500))
  th <- unname(opt$par)
  V_th <- solve(num_neg_hess(ll_fn, th))
  se_th <- sqrt(diag(V_th))
  var_g <- exp(2 * th[8]); se_var_g <- 2 * var_g * se_th[8]
  var_h <- exp(2 * th[9]); se_var_h <- 2 * var_h * se_th[9]
  rho <- tanh(th[10]); se_rho <- (1 - rho^2) * se_th[10]

  # (a) Verify R agrees with Stata 19 [ERM] Example 1a manual values
  expect_equal(opt$value, -638.58194, tolerance = 1e-4)
  expect_equal(unname(c(th[1], se_th[1])), c(0.0575145, 0.0055174), tolerance = 1e-5)
  expect_equal(unname(c(th[2], se_th[2])), c(1.235868, 0.133686), tolerance = 1e-4)
  expect_equal(unname(c(th[3], se_th[3])), c(-1.217141, 0.3828614), tolerance = 1e-4)
  expect_equal(unname(c(var_g, se_var_g)), c(0.1436991, 0.0083339), tolerance = 1e-5)
  expect_equal(unname(c(var_h, se_var_h)), c(0.0591597, 0.0021403), tolerance = 1e-5)
  expect_equal(unname(c(rho, se_rho)), c(0.2642138, 0.0832669), tolerance = 1e-4)

  # (b) Verify Dodo agrees with R oracle values
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eregress gpa income, endogenous(hsgpa = income i.hscomp)"
    ),
    data = "class10"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Log likelihood\\s*=", opt$value, tol = 1e-3, label = "Dodo vs R ex1a ll")
  expect_manual_row_approx(res, "^\\s*income\\s+", c(th[1], se_th[1]), tol = 1e-4, occurrence = 1L, label = "Dodo vs R ex1a income")
  expect_manual_row_approx(res, "^\\s*hsgpa\\s+", c(th[2], se_th[2]), tol = 5e-4, label = "Dodo vs R ex1a hsgpa")
  expect_manual_row_approx(res, "var\\(e\\.gpa\\)", c(var_g, se_var_g), tol = 2e-4, label = "Dodo vs R ex1a var gpa")
  expect_manual_row_approx(res, "var\\(e\\.hsgpa\\)", c(var_h, se_var_h), tol = 1e-4, label = "Dodo vs R ex1a var hsgpa")
  expect_manual_row_approx(res, "e\\.gpa\\)", c(rho, se_rho), tol = 5e-4, label = "Dodo vs R ex1a corr")
})

test_that("ERM R oracle 4: Example 1b (class10) eintreg endogenous interval MLE", {
  df <- haven::read_dta(manual_data_path("class10"))
  d <- df[!(is.na(df$gpal) & is.na(df$gpau)) & !is.na(df$hsgpa) & !is.na(df$income) & !is.na(df$hscomp), ]
  gpal <- as.numeric(d$gpal)
  gpau <- as.numeric(d$gpau)
  hsgpa <- as.numeric(d$hsgpa)
  inc <- as.numeric(d$income)
  hsc <- as.numeric(d$hscomp)
  hc2 <- as.numeric(hsc == 2)
  hc3 <- as.numeric(hsc == 3)
  is_left <- is.na(gpal) & !is.na(gpau)
  is_int <- !is.na(gpal) & !is.na(gpau)

  X_g <- cbind(inc, hsgpa, 1)
  X_h <- cbind(inc, hc2, hc3, 1)

  ll_fn <- function(th) {
    mu_g <- as.numeric(X_g %*% th[1:3])
    mu_h <- as.numeric(X_h %*% th[4:7])
    sg <- exp(th[8])
    sh <- exp(th[9])
    rho <- tanh(th[10])
    e_h <- hsgpa - mu_h
    mu_c <- mu_g + rho * (sg / sh) * e_h
    sc <- sg * sqrt(1 - rho * rho)
    ll <- dnorm(hsgpa, mu_h, sh, log = TRUE)
    ll[is_left] <- ll[is_left] + pnorm((gpau[is_left] - mu_c[is_left]) / sc, log.p = TRUE)
    p_hi <- pnorm((gpau[is_int] - mu_c[is_int]) / sc)
    p_lo <- pnorm((gpal[is_int] - mu_c[is_int]) / sc)
    ll[is_int] <- ll[is_int] + log(pmax(p_hi - p_lo, 1e-300))
    sum(ll)
  }
  init <- unname(c(0.05, 1.1, -0.8, 0.035, -0.13, -0.23, 2.95, log(0.37), log(0.24), 0.25))
  opt <- optim(init, ll_fn, method = "BFGS", control = list(fnscale = -1, reltol = 1e-13, maxit = 500))
  th <- opt$par
  se_th <- sqrt(diag(solve(num_neg_hess(ll_fn, th))))
  var_g <- exp(2 * th[8]); se_var_g <- 2 * var_g * se_th[8]
  rho <- tanh(th[10]); se_rho <- (1 - rho^2) * se_th[10]

  # (a) Verify R agrees with Stata 19 [ERM] Example 1b manual values
  expect_equal(opt$value, -1716.9968, tolerance = 1e-3)
  expect_equal(c(th[1], se_th[1]), c(0.0551638, 0.0057859), tolerance = 1e-5)
  expect_equal(c(th[2], se_th[2]), c(1.111672, 0.1407083), tolerance = 1e-4)
  expect_equal(c(var_g, se_var_g), c(0.1354248, 0.0090267), tolerance = 1e-5)
  expect_equal(c(rho, se_rho), c(0.2700108, 0.0897936), tolerance = 1e-4)

  # (b) Verify Dodo agrees with R oracle values
  res <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eintreg gpal gpau income, endogenous(hsgpa = income i.hscomp)"
    ),
    data = "class10"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Log likelihood\\s*=", opt$value, tol = 1e-2, label = "Dodo vs R ex1b ll")
  expect_manual_row_approx(res, "^\\s*income\\s+", c(th[1], se_th[1]), tol = 2e-4, occurrence = 1L, label = "Dodo vs R ex1b income")
  expect_manual_row_approx(res, "^\\s*hsgpa\\s+", c(th[2], se_th[2]), tol = 5e-4, label = "Dodo vs R ex1b hsgpa")
  expect_manual_row_approx(res, "var\\(e\\.gpal\\)", c(var_g, se_var_g), tol = 3e-4, label = "Dodo vs R ex1b var gpal")
  expect_manual_row_approx(res, "e\\.gpal\\)", c(rho, se_rho), tol = 5e-4, label = "Dodo vs R ex1b corr")
})

test_that("ERM R oracle 5: Example 4a (heartsm) Heckman probit & sampleSelection::selection() linear Heckman", {
  # Part A: Example 4a eprobit with endogenous sample selection
  df <- haven::read_dta(manual_data_path("heartsm"))
  age <- as.numeric(df$age)
  bmi <- as.numeric(df$bmi)
  exer <- as.numeric(df$exercise)
  chk <- as.numeric(df$checkup)
  sel <- as.numeric(df$full) == 1
  att <- as.numeric(df$attack)
  X_m <- cbind(age, bmi, exer, 1)
  X_s <- cbind(age, bmi, chk, 1)

  obs_ll_hp <- function(th) {
    zm <- as.numeric(X_m %*% th[1:4])
    zs <- as.numeric(X_s %*% th[5:8])
    rho <- tanh(th[9])
    ll <- numeric(length(sel))
    ll[!sel] <- pnorm(-zs[!sel], log.p = TRUE)
    s1 <- sel & (att == 1)
    s0 <- sel & (att == 0)
    ll[s1] <- log(pmax(pbinorm_vec(zm[s1], zs[s1], rho), 1e-300))
    ll[s0] <- log(pmax(pbinorm_vec(-zm[s0], zs[s0], -rho), 1e-300))
    ll
  }
  ll_hp <- function(th) sum(obs_ll_hp(th))
  init_hp <- c(0.1, 0.1, -1.4, -5.0, 0.05, 0.05, 0.8, -1.0, -0.4)
  opt_hp <- optim(
    init_hp,
    ll_hp,
    gr = function(th) num_grad(ll_hp, th),
    method = "BFGS",
    control = list(fnscale = -1, reltol = 1e-14, maxit = 500, parscale = c(0.02, 0.04, 1, 1, 0.02, 0.04, 1, 1, 1))
  )
  th_hp <- opt_hp$par
  V_hp <- robust_vcov(ll_hp, obs_ll_hp, th_hp)
  se_hp <- sqrt(diag(V_hp))
  rho_hp <- tanh(th_hp[9]); se_rho_hp <- (1 - rho_hp^2) * se_hp[9]

  # (a) Verify R agrees with Stata 19 [ERM] Example 4a manual values
  expect_equal(opt_hp$value, -408.78452, tolerance = 1e-3)
  expect_equal(c(th_hp[3], se_hp[3]), c(-1.438937, 0.1515198), tolerance = 1e-4)
  expect_equal(c(rho_hp, se_rho_hp), c(-0.4537026, 0.1636665), tolerance = 2e-4)

  # Part B: Continuous Heckman eregress ... select() vs sampleSelection::selection(..., method="ml")
  cls <- haven::read_dta(manual_data_path("class10"))
  cls$gpa_num <- as.numeric(cls$gpa)
  cls$inc_num <- as.numeric(cls$income)
  cls$rm_num <- as.numeric(cls$roommate)
  cls$grad_num <- as.numeric(cls$graduate)
  sel_fit <- sampleSelection::selection(
    grad_num ~ inc_num + rm_num,
    gpa_num ~ inc_num,
    data = cls,
    method = "ml"
  )
  ss_ll <- as.numeric(logLik(sel_fit))
  ss_coef <- coef(sel_fit)
  ss_se <- sqrt(diag(vcov(sel_fit)))
  ss_b_inc <- unname(ss_coef[names(ss_coef) == "inc_num"][[2]])
  ss_se_inc <- unname(ss_se[names(ss_se) == "inc_num"][[2]])
  ss_sig2 <- unname(ss_coef["sigma"])^2
  ss_rho <- unname(ss_coef["rho"])

  # (b) Verify Dodo agrees with both R oracle models
  res_hp <- run_manual_example(
    c(
      'use "heartsm.dta", clear',
      "eprobit attack age bmi i.exercise, select(full = age bmi i.checkup) vce(robust)"
    ),
    data = "heartsm"
  )
  expect_identical(res_hp$status, 0L, info = res_hp$output)
  expect_manual_row_approx(res_hp, "Log pseudolikelihood\\s*=", opt_hp$value, tol = 1e-2, label = "Dodo vs R ex4a ll")
  expect_manual_row_approx(res_hp, "^\\s*Yes\\s+", c(th_hp[3], se_hp[3]), tol = 5e-4, occurrence = 1L, label = "Dodo vs R ex4a exercise")
  expect_manual_row_approx(res_hp, "e\\.attack\\)", c(rho_hp, se_rho_hp), tol = 1e-3, label = "Dodo vs R ex4a corr")

  res_hk <- run_manual_example(
    c(
      'use "class10.dta", clear',
      "eregress gpa income, select(graduate = income i.roommate)"
    ),
    data = "class10"
  )
  expect_identical(res_hk$status, 0L, info = res_hk$output)
  expect_manual_row_approx(res_hk, "Log likelihood\\s*=", ss_ll, tol = 1e-2, label = "Dodo vs sampleSelection ll")
  expect_manual_row_approx(res_hk, "^\\s*income\\s+", c(ss_b_inc, ss_se_inc), tol = 5e-4, occurrence = 1L, label = "Dodo vs sampleSelection income")
  expect_manual_row_approx(res_hk, "var\\(e\\.gpa\\)", ss_sig2, tol = 1e-3, label = "Dodo vs sampleSelection var")
  expect_manual_row_approx(res_hk, "e\\.gpa\\)", ss_rho, tol = 1e-3, label = "Dodo vs sampleSelection rho")
})

test_that("ERM R oracle 6: Example 6a (womenhlth) eoprobit with entreat bivariate-normal MLE", {
  df <- haven::read_dta(manual_data_path("womenhlth"))
  health <- as.integer(as.numeric(df$health)) # 1..5
  exer <- as.numeric(df$exercise)
  grade <- as.numeric(df$grade)
  ins <- as.numeric(df$insured)
  ws <- as.numeric(df$workschool)
  is_t1 <- ins == 1
  is_t0 <- ins == 0

  # theta = (b_ex0, b_ex1, b_gr0, b_gr1, b_ig, b_iw, b_ic, c0_1, d0_2..4, c1_1, d1_2..4, atanh_rho)
  unpack_cuts <- function(c1, d) c(-Inf, c1, c1 + cumsum(exp(d)), Inf)
  obs_ll_eo <- function(th) {
    eta_m <- ifelse(is_t1, th[2] * exer + th[4] * grade, th[1] * exer + th[3] * grade)
    eta_t <- th[5] * grade + th[6] * ws + th[7]
    cuts0 <- unpack_cuts(th[8], th[9:11])
    cuts1 <- unpack_cuts(th[12], th[13:15])
    rho <- tanh(th[16])
    ll <- numeric(length(health))
    for (k in 1:5) {
      i0 <- is_t0 & (health == k)
      if (any(i0)) {
        hi <- if (k == 5) pnorm(-eta_t[i0]) else pbinorm_vec(cuts0[k + 1] - eta_m[i0], -eta_t[i0], rho)
        lo <- if (k == 1) rep(0, sum(i0)) else pbinorm_vec(cuts0[k] - eta_m[i0], -eta_t[i0], rho)
        ll[i0] <- log(pmax(hi - lo, 1e-300))
      }
      i1 <- is_t1 & (health == k)
      if (any(i1)) {
        hi <- if (k == 5) pnorm(eta_t[i1]) else pbinorm_vec(cuts1[k + 1] - eta_m[i1], eta_t[i1], -rho)
        lo <- if (k == 1) rep(0, sum(i1)) else pbinorm_vec(cuts1[k] - eta_m[i1], eta_t[i1], -rho)
        ll[i1] <- log(pmax(hi - lo, 1e-300))
      }
    }
    ll
  }
  ll_eo <- function(th) sum(obs_ll_eo(th))
  init_eo <- c(0.5, 0.5, 0.1, 0.13, 0.3, 0.7, -3.5, 0.6, log(1.0), log(1.0), log(1.0), -0.7, log(1.0), log(1.0), log(1.0), 0.3)
  opt_eo <- optim(
    init_eo,
    ll_eo,
    gr = function(th) num_grad(ll_eo, th),
    method = "BFGS",
    control = list(fnscale = -1, reltol = 1e-14, maxit = 500, parscale = c(1, 1, 0.1, 0.1, 0.1, 1, 1, rep(1, 9)))
  )
  th_eo <- opt_eo$par
  V_eo <- robust_vcov(ll_eo, obs_ll_eo, th_eo)
  se_eo <- sqrt(diag(V_eo))
  rho_eo <- tanh(th_eo[16]); se_rho_eo <- (1 - rho_eo^2) * se_eo[16]

  # (a) Verify R agrees with Stata 19 [ERM] Example 6a manual values
  expect_equal(opt_eo$value, -9105.4376, tolerance = 1e-3)
  expect_equal(c(th_eo[1], se_eo[1]), c(0.5296149, 0.0619049), tolerance = 1e-4)
  expect_equal(c(th_eo[2], se_eo[2]), c(0.5190249, 0.033872), tolerance = 1e-4)
  expect_equal(c(th_eo[3], se_eo[3]), c(0.1079014, 0.0250326), tolerance = 1e-4)
  expect_equal(c(th_eo[4], se_eo[4]), c(0.1296456, 0.0107428), tolerance = 1e-4)
  expect_equal(c(rho_eo, se_rho_eo), c(0.3414241, 0.0940374), tolerance = 2e-4)

  # (b) Verify Dodo agrees with R oracle values
  res <- run_manual_example(
    c(
      'use "womenhlth.dta", clear',
      "eoprobit health i.exercise grade, entreat(insured = grade i.workschool) vce(robust)"
    ),
    data = "womenhlth"
  )
  expect_identical(res$status, 0L, info = res$output)
  expect_manual_row_approx(res, "Log pseudolikelihood\\s*=", opt_eo$value, tol = 2e-2, label = "Dodo vs R ex6a ll")
  expect_manual_row_approx(res, "^\\s*Yes#No\\s+", c(th_eo[1], se_eo[1]), tol = 5e-4, label = "Dodo vs R ex6a Yes#No")
  expect_manual_row_approx(res, "^\\s*Yes#Yes\\s+", c(th_eo[2], se_eo[2]), tol = 5e-4, label = "Dodo vs R ex6a Yes#Yes")
  expect_manual_row_approx(res, "^\\s*No\\s+", c(th_eo[3], se_eo[3]), tol = 5e-4, occurrence = 1L, label = "Dodo vs R ex6a grade No")
  expect_manual_row_approx(res, "^\\s*Yes\\s+", c(th_eo[4], se_eo[4]), tol = 5e-4, occurrence = 1L, label = "Dodo vs R ex6a grade Yes")
  expect_manual_row_approx(res, "e\\.health\\)", c(rho_eo, se_rho_eo), tol = 1e-3, label = "Dodo vs R ex6a corr")
})
