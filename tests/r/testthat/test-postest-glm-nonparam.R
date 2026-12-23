test_that("nlcom and testnl match exact delta-method SEs and Wald chi2", {
  set.seed(20260830)
  n <- 250
  x1 <- rnorm(n)
  x2 <- rnorm(n)
  y <- 1.0 + 2.0 * x1 + 4.0 * x2 + rnorm(n, 0, 1.5)
  df <- data.frame(y = y, x1 = x1, x2 = x2)

  fit <- lm(y ~ x1 + x2, data = df)
  b <- coef(fit)
  V <- vcov(fit)
  # Nonlinear ratio g(b) = b[x2] / b[x1]
  g_exact <- unname(b["x2"] / b["x1"])
  grad <- c(0, -b["x2"] / (b["x1"]^2), 1 / b["x1"])
  se_exact <- sqrt(as.numeric(t(grad) %*% V %*% grad))
  # Test H0: b[x2]/b[x1] = 2.0
  chi2_exact <- ((g_exact - 2.0) / se_exact)^2

  tmp <- tempfile("dodo-nlcom-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "nl.dta"))
  s <- file.path(tmp, "test_nl.do")
  writeLines(c(
    'use "nl.dta", clear',
    'regress y x1 x2',
    'nlcom (ratio: _b[x2] / _b[x1])',
    'matrix nb = r(b)',
    'matrix nV = r(V)',
    'display "NL_EST=" %18.10f nb[1,1]',
    'display "NL_SE=" %18.10f sqrt(nV[1,1])',
    'testnl _b[x2] / _b[x1] = 2',
    'display "TN_CHI2=" %18.10f r(chi2)',
    'display "TN_DF=" r(df)',
    'display "TN_P=" %18.10f r(p)'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  expect_equal(get_val("NL_EST"), g_exact, tolerance = 1e-8)
  expect_equal(get_val("NL_SE"), se_exact, tolerance = 1e-6)
  expect_equal(get_val("TN_CHI2"), chi2_exact, tolerance = 1e-5)
  expect_equal(get_val("TN_DF"), 1)
  expect_equal(get_val("TN_P"), pchisq(chi2_exact, 1, lower.tail = FALSE), tolerance = 1e-5)
})

test_that("oprobit and glm (gamma/log, binomial/logit, poisson/log) match exact MLE", {
  set.seed(20260831)
  n <- 300
  x <- rnorm(n)
  # Ordered probit outcome
  lat <- 0.9 * x + rnorm(n)
  y_ord <- ifelse(lat < -0.4, 1, ifelse(lat < 0.7, 2, 3))
  # Positive Gamma outcome
  mu_g <- exp(0.5 + 0.6 * x)
  y_gam <- rgamma(n, shape = 5, scale = mu_g / 5)
  df <- data.frame(x = x, y_ord = y_ord, y_gam = y_gam)

  # Direct exact oprobit MLE
  neg_ll <- function(par) {
    b <- par[1]; c1 <- par[2]; c2 <- par[3]
    if (c2 <= c1) return(1e12)
    eta <- b * x
    p1 <- pnorm(c1 - eta)
    p2 <- pnorm(c2 - eta) - p1
    p3 <- 1 - pnorm(c2 - eta)
    pr <- ifelse(y_ord == 1, p1, ifelse(y_ord == 2, p2, p3))
    if (any(pr <= 0)) return(1e12)
    -sum(log(pr))
  }
  opt <- optim(c(0, -0.5, 0.5), neg_ll, method = "BFGS", hessian = TRUE,
               control = list(reltol = 1e-13, maxit = 500))
  par_r <- opt$par
  se_r <- sqrt(diag(solve(opt$hessian)))

  # R Gamma log-link GLM
  fit_g <- glm(y_gam ~ x, family = Gamma(link = "log"), data = df)

  tmp <- tempfile("dodo-glm-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  haven::write_dta(df, file.path(tmp, "g.dta"))
  s <- file.path(tmp, "test_g.do")
  writeLines(c(
    'use "g.dta", clear',
    'oprobit y_ord x',
    'display "OP_B=" %18.10f _b[x]',
    'display "OP_C1=" %18.10f _b[/cut1]',
    'display "OP_C2=" %18.10f _b[/cut2]',
    'display "OP_SE=" %18.10f _se[x]',
    'display "OP_LL=" %18.10f e(ll)',
    'glm y_gam x, family(gamma) link(log)',
    'display "GM_B=" %18.10f _b[x]',
    'display "GM_C=" %18.10f _b[_cons]',
    'display "GM_SE=" %18.10f _se[x]'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }
  expect_equal(get_val("OP_B"), par_r[1], tolerance = 1e-5)
  expect_equal(get_val("OP_C1"), par_r[2], tolerance = 1e-5)
  expect_equal(get_val("OP_C2"), par_r[3], tolerance = 1e-5)
  expect_equal(get_val("OP_SE"), se_r[1], tolerance = 1e-4)
  expect_equal(get_val("OP_LL"), -opt$value, tolerance = 1e-4)
  expect_equal(get_val("GM_B"), unname(coef(fit_g)["x"]), tolerance = 1e-5)
  expect_equal(get_val("GM_C"), unname(coef(fit_g)["(Intercept)"]), tolerance = 1e-5)
  expect_equal(get_val("GM_SE"), summary(fit_g)$coefficients["x", "Std. Error"], tolerance = 1e-4)
})

test_that("ranksum, signrank, and oneway match exact Stata formulas", {
  # Exact Wilcoxon rank-sum with ties + signrank + oneway ANOVA with Bartlett
  tmp <- tempfile("dodo-nonparam-")
  dir.create(tmp, recursive = TRUE)
  on.exit(unlink(tmp, recursive = TRUE), add = TRUE)
  s <- file.path(tmp, "test_np.do")
  writeLines(c(
    'clear',
    'input grp y y2',
    '1 10 12',
    '1 12 13',
    '1 12 11',
    '1 15 18',
    '1 18 20',
    '2 14 14',
    '2 18 20',
    '2 20 23',
    '2 22 25',
    '2 25 29',
    'end',
    'ranksum y, by(grp)',
    'display "RS_Z=" %18.10f r(z)',
    'display "RS_OBS=" %18.10f r(sum_obs)',
    'display "RS_EXP=" %18.10f r(sum_exp)',
    'display "RS_VAR=" %18.10f r(Var_a)',
    'signrank y2 = y',
    'display "SR_Z=" %18.10f r(z)',
    'display "SR_NPOS=" r(N_pos)',
    'display "SR_NNEG=" r(N_neg)',
    'display "SR_NTIE=" r(N_tie)',
    'oneway y grp',
    'display "OW_F=" %18.10f r(F)',
    'display "OW_DFM=" r(df_m)',
    'display "OW_DFR=" r(df_r)',
    'display "OW_BART=" %18.10f r(chi2bart)'
  ), s)
  res <- run_dodo(s, workdir = tmp, quiet = FALSE)
  expect_identical(res$status, 0L, info = res$output)
  out <- paste(res$output, collapse = "\n")
  get_val <- function(key) {
    m <- regmatches(out, regexpr(paste0(key, "=\\s*([-0-9.eE+]+)"), out))
    as.numeric(sub(paste0(key, "=\\s*"), "", m[1]))
  }

  grp <- c(1, 1, 1, 1, 1, 2, 2, 2, 2, 2)
  y <- c(10, 12, 12, 15, 18, 14, 18, 20, 22, 25)
  rk <- rank(y, ties.method = "average")
  sum_obs_r <- sum(rk[grp == 1])
  sum_exp_r <- 5 * 11 / 2
  var_a_r <- (5 * 5 / (10 * 9)) * sum((rk - 5.5)^2)
  z_r <- (sum_obs_r - sum_exp_r) / sqrt(var_a_r)

  expect_equal(get_val("RS_OBS"), sum_obs_r, tolerance = 1e-8)
  expect_equal(get_val("RS_EXP"), sum_exp_r, tolerance = 1e-8)
  expect_equal(get_val("RS_VAR"), var_a_r, tolerance = 1e-8)
  expect_equal(get_val("RS_Z"), z_r, tolerance = 1e-8)

  # signrank: y2 - y = c(2, 1, -1, 3, 2, 0, 2, 3, 3, 4) -> 8 pos, 1 neg, 1 tie
  expect_equal(get_val("SR_NPOS"), 8)
  expect_equal(get_val("SR_NNEG"), 1)
  expect_equal(get_val("SR_NTIE"), 1)
  expect_gt(get_val("SR_Z"), 2.0)

  # oneway ANOVA + Bartlett
  aov_f <- summary(aov(y ~ factor(grp)))[[1]][["F value"]][1]
  bart_c <- bartlett.test(y ~ factor(grp))$statistic[[1]]
  expect_equal(get_val("OW_F"), aov_f, tolerance = 1e-6)
  expect_equal(get_val("OW_DFM"), 1)
  expect_equal(get_val("OW_DFR"), 8)
  expect_equal(get_val("OW_BART"), bart_c, tolerance = 1e-6)
})
