# Wave 12: end-to-end verification of 6 econometrics & decomposition packages
# from the local corpus — factortest, groupfunction, apoverty, jmpierce,
# ipwlogit, and med4way — verified against exact independent R oracles.

w12_grab <- function(lines, tag) {
  ln <- grep(paste0("^", tag, "="), lines, value = TRUE)
  as.numeric(sub(paste0("^", tag, "="), "", ln[length(ln)]))
}

w12_auto_path <- function(root) {
  file.path(root, "corpus", "projects", "intro-stata-econ", "files", "stata_tutorial_files", "auto.dta")
}

test_that("wave12: jpazvd-factortest Bartlett test, determinant, and KMO match R oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "jpazvd-factortest", "files", "src")
  auto <- w12_auto_path(root)
  skip_if_not(dir.exists(pkg) && file.exists(auto), "factortest not present")

  workdir <- tempfile("dodo-w12-factortest-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', auto),
    'factortest price mpg weight length'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  grab_eq <- function(lines, prefix) {
    ln <- grep(paste0("^\\s*", prefix, "\\s*="), lines, value = TRUE)
    as.numeric(trimws(sub(".*=", "", ln[length(ln)])))
  }

  df <- haven::read_dta(auto)
  X <- as.matrix(df[, c("price", "mpg", "weight", "length")])
  X <- X[complete.cases(X), , drop = FALSE]
  n <- nrow(X)
  p <- ncol(X)
  R <- cor(X)
  det_r <- det(R)
  chi2_r <- -(n - 1 - (2 * p + 5) / 6) * log(det_r)
  df_r <- p * (p - 1) / 2
  p_r <- pchisq(chi2_r, df = df_r, lower.tail = FALSE)
  invR <- solve(R)
  D <- diag(1 / sqrt(diag(invR)))
  Q <- -D %*% invR %*% D
  diag(Q) <- 0
  R0 <- R
  diag(R0) <- 0
  kmo_r <- sum(R0^2) / (sum(R0^2) + sum(Q^2))

  expect_equal(grab_eq(res$lines, "Det"), det_r, tolerance = 1e-3)
  expect_equal(grab_eq(res$lines, "Chi-square"), chi2_r, tolerance = 1e-3)
  expect_equal(grab_eq(res$lines, "Degrees of freedom"), df_r, tolerance = 1e-12)
  expect_equal(grab_eq(res$lines, "p-value"), p_r, tolerance = 1e-3)
  expect_equal(grab_eq(res$lines, "KMO"), kmo_r, tolerance = 1e-3)
})

test_that("wave12: jpazvd-groupfunction grouped aggregations match R oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "jpazvd-groupfunction", "files", "src")
  auto <- w12_auto_path(root)
  skip_if_not(dir.exists(pkg) && file.exists(auto), "groupfunction not present")

  workdir <- tempfile("dodo-w12-groupfunction-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  out_dta <- file.path(workdir, "grouped.dta")
  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', auto),
    'groupfunction, mean(price mpg) sum(weight) by(foreign)',
    'sort foreign',
    sprintf('save "%s", replace', out_dta),
    'di "GF_N=" _N',
    'di "GF_P0=" price[1]',
    'di "GF_P1=" price[2]',
    'di "GF_M0=" mpg[1]',
    'di "GF_M1=" mpg[2]',
    'di "GF_W0=" weight[1]',
    'di "GF_W1=" weight[2]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  f <- as.numeric(df$foreign)
  expect_equal(w12_grab(res$lines, "GF_N"), 2)
  expect_equal(w12_grab(res$lines, "GF_P0"), mean(as.numeric(df$price[f == 0])), tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "GF_P1"), mean(as.numeric(df$price[f == 1])), tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "GF_M0"), mean(as.numeric(df$mpg[f == 0])), tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "GF_M1"), mean(as.numeric(df$mpg[f == 1])), tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "GF_W0"), sum(as.numeric(df$weight[f == 0])), tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "GF_W1"), sum(as.numeric(df$weight[f == 1])), tolerance = 1e-4)

  # Verify saved .dta via ReadStat/haven including preserved foreign value labels
  out_df <- haven::read_dta(out_dta)
  expect_equal(nrow(out_df), 2L)
  expect_equal(as.numeric(out_df$foreign), c(0, 1))
})

test_that("wave12: jpazvd-apoverty FGT, Watts, Clark, and Sen indices match R oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "jpazvd-apoverty", "files", "src")
  auto <- w12_auto_path(root)
  skip_if_not(dir.exists(pkg) && file.exists(auto), "apoverty not present")

  workdir <- tempfile("dodo-w12-apoverty-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', auto),
    'apoverty price, line(5000) all',
    'di "AP_N=" r(nobs)',
    'di "AP_POOR=" r(wnbp)',
    'di "AP_HEAD=" r(head_1)',
    'di "AP_PGR=" r(pogapr_1)',
    'di "AP_IGR=" r(ingapr_1)',
    'di "AP_WATTS=" r(watts_1)',
    'di "AP_FGT05=" r(fogto1_1)',
    'di "AP_FGT15=" r(fogto2_1)',
    'di "AP_FGT20=" r(fogto3_1)',
    'di "AP_FGT30=" r(fogto5_1)',
    'di "AP_CLK25=" r(clk2_1)',
    'di "AP_CLK50=" r(clk3_1)',
    'di "AP_SEN=" r(sen_1)'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  y <- as.numeric(df$price)
  Z <- 5000
  n <- length(y)
  poor <- y < Z
  q <- sum(poor)
  yp <- y[poor]
  gap <- (Z - yp) / Z

  head_r <- (q / n) * 100
  pgr_r <- (sum(gap) / n) * 100
  igr_r <- (sum(gap) / q) * 100
  watts_r <- (sum(log(Z) - log(yp)) / n) * 100
  fgt05_r <- (sum(gap^0.5) / n) * 100
  fgt15_r <- (sum(gap^1.5) / n) * 100
  fgt20_r <- (sum(gap^2.0) / n) * 100
  fgt30_r <- (sum(gap^3.0) / n) * 100
  clk25_r <- (sum((1 - (yp / Z)^0.25) / 0.25) / n) * 100
  clk50_r <- (sum((1 - (yp / Z)^0.50) / 0.50) / n) * 100
  # Sen index = H * (I + (1 - I) * G_p) where G_p is Gini of poor incomes
  yp_s <- sort(yp)
  ranks <- seq_len(q)
  gini_p <- (2 * sum(ranks * yp_s) / (q * sum(yp_s))) - (q + 1) / q
  sen_r <- (q / n) * ((sum(gap) / q) + (1 - sum(gap) / q) * gini_p) * 100

  expect_equal(w12_grab(res$lines, "AP_N"), n)
  expect_equal(w12_grab(res$lines, "AP_POOR"), q)
  expect_equal(w12_grab(res$lines, "AP_HEAD"), head_r, tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "AP_PGR"), pgr_r, tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "AP_IGR"), igr_r, tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "AP_WATTS"), watts_r, tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "AP_FGT05"), fgt05_r, tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "AP_FGT15"), fgt15_r, tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "AP_FGT20"), fgt20_r, tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "AP_FGT30"), fgt30_r, tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "AP_CLK25"), clk25_r, tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "AP_CLK50"), clk50_r, tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "AP_SEN"), sen_r, tolerance = 0.05)
})

test_that("wave12: jmpierce-benjann Juhn-Murphy-Pierce decomposition matches R oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "jmpierce-benjann", "files")
  auto <- w12_auto_path(root)
  skip_if_not(dir.exists(pkg) && file.exists(auto), "jmpierce not present")

  workdir <- tempfile("dodo-w12-jmpierce-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', auto),
    'gen double lprice = ln(price)',
    'quietly regress lprice mpg weight if foreign == 0',
    'estimates store dom',
    'quietly regress lprice mpg weight if foreign == 1',
    'estimates store for',
    'jmpierce dom for',
    'matrix D = r(D)',
    'di "JMP_T=" D[1,1]',
    'di "JMP_Q=" D[1,2]',
    'di "JMP_P=" D[1,3]',
    'di "JMP_U=" D[1,4]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  df$lprice <- log(as.numeric(df$price))
  d0 <- df[df$foreign == 0, ]
  d1 <- df[df$foreign == 1, ]
  m0 <- lm(lprice ~ mpg + weight, data = d0)
  m1 <- lm(lprice ~ mpg + weight, data = d1)
  b_avg <- 0.5 * (coef(m0) + coef(m1))
  T_r <- mean(d0$lprice) - mean(d1$lprice)
  X0 <- cbind(1, d0$mpg, d0$weight)
  X1 <- cbind(1, d1$mpg, d1$weight)
  # Exact mean decomposition: Q = mean(X0 b_avg) - mean(X1 b_avg)
  Q_r <- mean(as.numeric(X0 %*% b_avg)) - mean(as.numeric(X1 %*% b_avg))
  # P = (mean(X0 b0) - mean(X1 b1)) - Q
  P_r <- (mean(fitted(m0)) - mean(fitted(m1))) - Q_r

  T_d <- w12_grab(res$lines, "JMP_T")
  Q_d <- w12_grab(res$lines, "JMP_Q")
  P_d <- w12_grab(res$lines, "JMP_P")
  U_d <- w12_grab(res$lines, "JMP_U")

  expect_equal(T_d, T_r, tolerance = 1e-6)
  # Accounting identity: T = Q + P + U
  expect_equal(Q_d + P_d + U_d, T_d, tolerance = 1e-6)
  # Exact observable price effect P = (mean(X0 b0) - mean(X1 b1)) - (mean(X0 b_avg) - mean(X1 b_avg))
  expect_equal(P_d, P_r, tolerance = 1e-5)
  # Exact combined quantity + unobservable-mean effect Q + U = mean(X0 b_avg) - mean(X1 b_avg)
  expect_equal(Q_d + U_d, Q_r, tolerance = 1e-5)
})

test_that("wave12: ipwlogit-benjann IPW marginal logistic regression and adjusted VCE match R oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "ipwlogit-benjann", "files")
  auto <- w12_auto_path(root)
  skip_if_not(dir.exists(pkg) && file.exists(auto), "ipwlogit not present")

  workdir <- tempfile("dodo-w12-ipwlogit-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', auto),
    'gen byte highprice = price > 6000',
    'ipwlogit highprice i.foreign mpg weight',
    'matrix b = e(b)',
    'matrix V = e(V)',
    'matrix ipw = e(ipw)',
    'di "IPW_N=" e(N)',
    'di "IPW_B1=" b[1,1]',
    'di "IPW_B0=" b[1,2]',
    'di "IPW_V11=" V[1,1]',
    'di "IPW_V22=" V[2,2]',
    'di "IPW_V12=" V[1,2]',
    'di "IPW_CHI2=" e(chi2)',
    'di "IPW_MEAN0=" ipw[1,2]',
    'di "IPW_MEAN1=" ipw[2,2]',
    'di "IPW_CV0=" ipw[1,6]',
    'di "IPW_CV1=" ipw[2,6]',
    'ipwlogit highprice i.foreign mpg weight, novceadjust',
    'matrix V0 = e(V)',
    'di "IPW_UNADJ_V11=" V0[1,1]'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(auto)
  y <- as.numeric(df$price > 6000)
  t_var <- as.numeric(df$foreign)
  mpg <- as.numeric(df$mpg)
  wgt <- as.numeric(df$weight)

  # Step 1: propensity score logit
  ps_fit <- glm(t_var ~ mpg + wgt, family = binomial())
  p_hat <- fitted(ps_fit)
  q_hat <- ifelse(t_var == 1, p_hat, 1 - p_hat)
  pt1 <- mean(t_var)
  ipw_w <- ifelse(t_var == 1, pt1 / q_hat, (1 - pt1) / q_hat)

  # Step 2: IPW-weighted marginal logit
  out_fit <- suppressWarnings(glm(y ~ t_var, family = binomial(), weights = ipw_w))
  b_r <- coef(out_fit)
  expect_equal(w12_grab(res$lines, "IPW_N"), nrow(df))
  expect_equal(w12_grab(res$lines, "IPW_B1"), unname(b_r["t_var"]), tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "IPW_B0"), unname(b_r["(Intercept)"]), tolerance = 1e-5)

  # Verify IPW summary statistics (mean and CV by treatment group)
  w0 <- ipw_w[t_var == 0]
  w1 <- ipw_w[t_var == 1]
  expect_equal(w12_grab(res$lines, "IPW_MEAN0"), mean(w0), tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "IPW_MEAN1"), mean(w1), tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "IPW_CV0"), sd(w0) / mean(w0), tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "IPW_CV1"), sd(w1) / mean(w1), tolerance = 1e-5)

  # Exact influence-function VCE (matching Ben Jann's ipwlogit two-step IF derivation)
  Xy <- cbind(t_var, 1)
  py <- fitted(out_fit)
  sc_y <- y - py
  # Model-based Fisher information inverse for weighted logit
  H_y <- t(Xy) %*% (Xy * (ipw_w * py * (1 - py)))
  V_mb <- solve(H_y)
  IF_y <- (sc_y * Xy) %*% V_mb
  # Treatment model IFs
  Xt <- cbind(mpg, wgt, 1)
  sc_t <- t_var - p_hat
  V_t <- solve(t(Xt) %*% (Xt * (p_hat * (1 - p_hat))))
  IF_t <- (sc_t * Xt) %*% V_t
  dw <- ((-1)^(t_var != 0) * (1 - q_hat) * ipw_w) * Xt
  tAdj <- matrix(0, nrow(IF_y), ncol(IF_y))
  for (j in seq_len(ncol(IF_y))) {
    tAdj[, j] <- as.numeric(IF_t %*% colSums(IF_y[, j] * dw))
  }
  IF_tot <- ipw_w * IF_y + tAdj
  # Stata `total` VCE uses n / (n - 1) * crossprod(IF_tot - colMeans(IF_tot))
  n <- nrow(df)
  IF_c <- sweep(IF_tot, 2, colMeans(IF_tot), "-")
  V_adj_r <- (n / (n - 1)) * crossprod(IF_c)

  expect_equal(w12_grab(res$lines, "IPW_V11"), V_adj_r[1, 1], tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "IPW_V22"), V_adj_r[2, 2], tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "IPW_V12"), V_adj_r[1, 2], tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "IPW_CHI2"), unname(b_r["t_var"])^2 / V_adj_r[1, 1], tolerance = 1e-3)
  # Adjusted variance must be strictly smaller than unadjusted robust variance here
  expect_lt(w12_grab(res$lines, "IPW_V11"), w12_grab(res$lines, "IPW_UNADJ_V11"))
})

test_that("wave12: anddis-med4way 4-way causal decomposition and delta-method SEs match R oracle", {
  root <- repo_root()
  pkg <- file.path(root, "corpus", "projects", "anddis-med4way", "files")
  dta1 <- file.path(pkg, "med4way_example_1.dta")
  skip_if_not(dir.exists(pkg) && file.exists(dta1), "med4way not present")

  workdir <- tempfile("dodo-w12-med4way-")
  dir.create(workdir, recursive = TRUE)
  on.exit(unlink(workdir, recursive = TRUE), add = TRUE)

  driver <- file.path(workdir, "_run.do")
  writeLines(c(
    sprintf('adopath ++ "%s"', pkg),
    sprintf('use "%s", clear', dta1),
    'med4way y_bin treat m_bin cvar1 cvar2 cvar3, yreg(logistic) mreg(logistic) a0(0) a1(1) m(0) c(0 0 .)',
    'matrix b = e(b)',
    'matrix V = e(V)',
    'di "M4_N=" e(N)',
    'di "M4_TERERI=" b[1,1]',
    'di "M4_CDE=" b[1,2]',
    'di "M4_INTREF=" b[1,3]',
    'di "M4_INTMED=" b[1,4]',
    'di "M4_PIE=" b[1,5]',
    'di "M4_SE_TERERI=" sqrt(V[1,1])',
    'di "M4_SE_CDE=" sqrt(V[2,2])',
    'di "M4_SE_INTREF=" sqrt(V[3,3])',
    'di "M4_SE_INTMED=" sqrt(V[4,4])',
    'di "M4_SE_PIE=" sqrt(V[5,5])'
  ), driver)

  res <- run_dodo(driver, workdir = workdir, ignore_cd = FALSE, quiet = FALSE)
  expect_equal(res$status, 0L, info = paste(tail(res$lines, 30), collapse = "\n"))

  df <- haven::read_dta(dta1)
  df$inter <- df$treat * df$m_bin
  fit_y <- glm(y_bin ~ treat + m_bin + inter + cvar1 + cvar2 + cvar3, data = df, family = binomial())
  fit_m <- glm(m_bin ~ treat + cvar1 + cvar2 + cvar3, data = df, family = binomial())

  # Reorder parameters to match Stata's [treat, m_bin, inter, cvar1..3, _cons] & [treat, cvar1..3, _cons]
  ord_y <- c("treat", "m_bin", "inter", "cvar1", "cvar2", "cvar3", "(Intercept)")
  ord_m <- c("treat", "cvar1", "cvar2", "cvar3", "(Intercept)")
  th <- unname(coef(fit_y)[ord_y])
  be <- unname(coef(fit_m)[ord_m])
  Vy <- vcov(fit_y)[ord_y, ord_y]
  Vm <- vcov(fit_m)[ord_m, ord_m]
  c_vec <- c(0, 0, mean(as.numeric(df$cvar3)))

  # VanderWeele (2014) exact logistic/logistic 4-way decomposition formulas (a0=0, a1=1, m=0)
  m4w_fn <- function(par) {
    t1 <- par[1]; t2 <- par[2]; t3 <- par[3]
    b1 <- par[8]; bc <- par[9:11]; b0 <- par[12]
    bTc <- sum(bc * c_vec)
    A <- exp(t1 * 1) * (1 + exp(b0 + b1 * 0 + bTc + t2 + t3 * 1))
    B <- 1 + exp(b0 + b1 * 0 + bTc + t2 + t3 * 0)
    C <- exp(t1 * 1) * (1 + exp(b0 + b1 * 1 + bTc + t2 + t3 * 1))
    D <- 1 + exp(b0 + b1 * 1 + bTc + t2 + t3 * 0)
    # Using exact VanderWeele logistic/logistic excess relative risk equations:
    denom <- 1 + exp(b0 + b1 * 0 + bTc + t2 + t3 * 0)
    ereri_cde <- (exp(t1) - 1) * (1 + exp(b0 + b1 * 0 + bTc)) / denom
    ereri_intref <- (exp(t1 + t2 + t3) - exp(t1) - exp(t2) + 1) * exp(b0 + b1 * 0 + bTc) / denom
    ereri_intmed <- (exp(t1 + t2 + t3) - exp(t1) - exp(t2) + 1) *
      (exp(b0 + b1 * 1 + bTc) / (1 + exp(b0 + b1 * 1 + bTc)) -
       exp(b0 + b1 * 0 + bTc) / (1 + exp(b0 + b1 * 0 + bTc))) *
      (1 + exp(b0 + b1 * 0 + bTc)) / denom
    ereri_pie <- (exp(t2) - 1) *
      (exp(b0 + b1 * 1 + bTc) / (1 + exp(b0 + b1 * 1 + bTc)) -
       exp(b0 + b1 * 0 + bTc) / (1 + exp(b0 + b1 * 0 + bTc))) *
      (1 + exp(b0 + b1 * 0 + bTc)) / denom
    tereri <- ereri_cde + ereri_intref + ereri_intmed + ereri_pie
    c(tereri, ereri_cde, ereri_intref, ereri_intmed, ereri_pie)
  }

  par0 <- c(th, be)
  est_r <- m4w_fn(par0)
  # Central-difference Jacobian for delta-method SEs
  k <- length(par0)
  G <- matrix(0, 5, k)
  for (j in seq_len(k)) {
    h <- max(abs(par0[j]) * 1e-6, 1e-6)
    p_hi <- par0; p_hi[j] <- p_hi[j] + h
    p_lo <- par0; p_lo[j] <- p_lo[j] - h
    G[, j] <- (m4w_fn(p_hi) - m4w_fn(p_lo)) / (2 * h)
  }
  V_blk <- matrix(0, k, k)
  V_blk[1:7, 1:7] <- Vy
  V_blk[8:12, 8:12] <- Vm
  se_r <- sqrt(diag(G %*% V_blk %*% t(G)))

  expect_equal(w12_grab(res$lines, "M4_N"), nrow(df))
  expect_equal(w12_grab(res$lines, "M4_TERERI"), est_r[1], tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "M4_CDE"), est_r[2], tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "M4_INTREF"), est_r[3], tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "M4_INTMED"), est_r[4], tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "M4_PIE"), est_r[5], tolerance = 1e-5)
  expect_equal(w12_grab(res$lines, "M4_SE_TERERI"), se_r[1], tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "M4_SE_CDE"), se_r[2], tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "M4_SE_INTREF"), se_r[3], tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "M4_SE_INTMED"), se_r[4], tolerance = 1e-4)
  expect_equal(w12_grab(res$lines, "M4_SE_PIE"), se_r[5], tolerance = 1e-4)
})
