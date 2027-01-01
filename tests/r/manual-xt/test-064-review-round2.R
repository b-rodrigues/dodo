# Round-2 PR review regression tests and pure-R numerical oracles for [XT].

# Helper: dump a Stata matrix at full %21.15g precision via KV: lines.
r2_dump_mat <- function(mat_expr, tag) {
  sprintf(
    '
matrix __R2M = %s
local __r2nr = rowsof(__R2M)
local __r2nc = colsof(__R2M)
display "KV:%s_nrow=" %%21.15g `__r2nr\'
display "KV:%s_ncol=" %%21.15g `__r2nc\'
forvalues __r2i = 1/`__r2nr\' {
  forvalues __r2j = 1/`__r2nc\' {
    display "KV:%s_`__r2i\'_`__r2j\'=" %%21.15g __R2M[`__r2i\', `__r2j\']
  }
}
',
    mat_expr, tag, tag, tag
  )
}

r2_parse_mat <- function(kv, tag) {
  nr <- as.integer(kv[[paste0(tag, "_nrow")]])
  nc <- as.integer(kv[[paste0(tag, "_ncol")]])
  m <- matrix(NA_real_, nrow = nr, ncol = nc)
  for (i in seq_len(nr)) {
    for (j in seq_len(nc)) {
      m[i, j] <- suppressWarnings(as.numeric(kv[[sprintf("%s_%d_%d", tag, i, j)]]))
    }
  }
  m
}

r2_run_kv <- function(stata_code, df = NULL, data = character()) {
  preamble <- ""
  tmp_csv <- NULL
  if (!is.null(df)) {
    tmp_csv <- tempfile(fileext = ".csv")
    on.exit(unlink(tmp_csv), add = TRUE)
    write.csv(df, tmp_csv, row.names = FALSE, na = "")
    preamble <- sprintf(
      'import delimited using "%s", clear\n',
      normalizePath(tmp_csv, winslash = "/", mustWork = TRUE)
    )
  }
  res <- run_manual_example(paste0(preamble, stata_code), data = data)
  expect_identical(res$status, 0L, info = paste("Dodo exited non-zero:\n", res$output))
  kv_lines <- grep("^KV:[^=]+=", res$lines, value = TRUE)
  kv <- list()
  for (ln in kv_lines) {
    body <- sub("^KV:", "", ln)
    eq <- regexpr("=", body, fixed = TRUE)
    k <- substr(body, 1L, eq - 1L)
    v <- trimws(substr(body, eq + 1L, nchar(body)))
    kv[[k]] <- v
  }
  list(kv = kv, output = res$output, lines = res$lines, workdir = res$workdir)
}

r2_expect_rc <- function(stata_code, df = NULL, data = character(), expected_rc = 198L) {
  wrapped <- sprintf('capture noisily {\n%s\n}\ndisplay "KV:rc=" _rc\n', stata_code)
  res <- r2_run_kv(wrapped, df = df, data = data)
  expect_equal(as.integer(res$kv$rc), as.integer(expected_rc), info = res$output)
}

# Pure-R Gauss-Hermite (probabilists' normal) quadrature & delta-method helpers
r2_gh_prob_quad <- function(Q = 12L) {
  off <- sqrt(seq_len(Q - 1L))
  J <- matrix(0, nrow = Q, ncol = Q)
  J[cbind(seq_len(Q - 1L), seq_len(Q - 1L) + 1L)] <- off
  J[cbind(seq_len(Q - 1L) + 1L, seq_len(Q - 1L))] <- off
  eig <- eigen(J, symmetric = TRUE)
  ord <- order(eig$values)
  list(z = eig$values[ord], w = (eig$vectors[1L, ord])^2)
}

r2_num_jacobian <- function(fn, theta, eps = 1e-6) {
  f0 <- fn(theta)
  J <- matrix(0, nrow = length(f0), ncol = length(theta))
  for (k in seq_along(theta)) {
    h <- eps * max(1, abs(theta[k]))
    tp <- theta
    tm <- theta
    tp[k] <- theta[k] + h
    tm[k] <- theta[k] - h
    J[, k] <- (fn(tp) - fn(tm)) / (2 * h)
  }
  J
}

r2_delta_se <- function(fn, b, V) {
  J <- r2_num_jacobian(fn, b)
  sqrt(diag(J %*% V %*% t(J)))
}

# ===========================================================================
# 1. P0: PanelKey::Num unsigned IEEE-754 order key (negative / zero / positive)
# ===========================================================================
test_that("round2 P0: PanelKey::Num orders negative, zero, and positive values monotonically", {
  ids <- c(-10L, -2L, 0L, 3L, 12L)
  grid <- expand.grid(t = 1:5, id = ids)
  cats <- c(-2, -1, 0, 1, 2)
  grid$state <- cats[((seq_len(nrow(grid)) - 1L) %% length(cats)) + 1L]

  res <- r2_run_kv(
    '
replace state = -0.0 * abs(state) if state == 0
xtset id t
display "KV:imin=" %21.15g r(imin)
display "KV:imax=" %21.15g r(imax)
xtdescribe
xttab state
display "XTTAB_END"
xttrans state
',
    df = grid
  )

  expect_equal(as.numeric(res$kv$imin), -10)
  expect_equal(as.numeric(res$kv$imax), 12)
  expect_manual_output_match(res, "-10,\\s*-2,\\s*\\.\\.\\.,\\s*12")

  tab_start <- grep("Overall", res$lines)[1]
  tab_end <- grep("^XTTAB_END$", res$lines)[1] - 1L
  tab_slice <- res$lines[seq(tab_start, tab_end)]
  cat_matches <- regmatches(tab_slice, regexpr("^\\s*(-?[0-9]+)\\s*\\|", tab_slice))
  printed_cats <- as.integer(gsub("[^0-9-]", "", cat_matches))
  expect_equal(printed_cats, c(-2L, -1L, 0L, 1L, 2L))
})

# ===========================================================================
# 2. P0: xtdpd ..., fodeviation 1-step & 2-step Windmeijer R GMM oracle
# ===========================================================================
r2_fod_vec <- function(v) {
  M <- length(v)
  if (M < 2L) return(numeric(0))
  out <- numeric(M - 1L)
  for (a in seq_len(M - 1L)) {
    m <- M - a
    out[a] <- sqrt(m / (m + 1)) * (v[a] - mean(v[(a + 1L):M]))
  }
  out
}

r2_fod_gmm_oracle <- function(df, lag_min = 2L, lag_max = 4L) {
  df <- df[order(df$id, df$t), ]
  uids <- unique(df$id)
  p_rows <- list()
  for (uid in uids) {
    sub <- df[df$id == uid, ]
    Ly <- c(NA_real_, ifelse(diff(sub$t) == 1L, head(sub$y, -1L), NA_real_))
    valid <- which(is.finite(sub$y) & is.finite(Ly) & is.finite(sub$x))
    if (length(valid) < 2L) next
    y_fod <- r2_fod_vec(sub$y[valid])
    Ly_fod <- r2_fod_vec(Ly[valid])
    x_fod <- r2_fod_vec(sub$x[valid])
    tau <- sub$t[valid][seq_len(length(valid) - 1L)] + 1L
    p_rows[[as.character(uid)]] <- list(
      id = uid, tau = tau, y = y_fod, X = cbind(Ly_fod, x_fod),
      raw_t = sub$t, raw_y = sub$y
    )
  }
  all_tau <- sort(unique(unlist(lapply(p_rows, `[[`, "tau"))))
  col_specs <- list()
  for (tau in all_tau) {
    for (L in seq(lag_min, lag_max)) {
      has_any <- any(vapply(p_rows, function(pr) {
        (tau %in% pr$tau) && ((tau - L) %in% pr$raw_t)
      }, logical(1)))
      if (has_any) col_specs[[length(col_specs) + 1L]] <- c(tau = tau, L = L)
    }
  }
  n_dgmm <- length(col_specs)
  y_list <- list(); X_list <- list(); Z_list <- list(); pid_list <- list()
  for (pr in p_rows) {
    mi <- length(pr$y)
    Zi <- matrix(0, nrow = mi, ncol = n_dgmm + 1L)
    for (r in seq_len(mi)) {
      tau_r <- pr$tau[r]
      for (c_idx in seq_len(n_dgmm)) {
        cs <- col_specs[[c_idx]]
        if (cs[["tau"]] == tau_r) {
          hit <- which(pr$raw_t == (tau_r - cs[["L"]]))
          if (length(hit) == 1L && is.finite(pr$raw_y[hit])) {
            Zi[r, c_idx] <- pr$raw_y[hit]
          }
        }
      }
    }
    Zi[, n_dgmm + 1L] <- pr$X[, 2L]
    y_list[[length(y_list) + 1L]] <- pr$y
    X_list[[length(X_list) + 1L]] <- pr$X
    Z_list[[length(Z_list) + 1L]] <- Zi
    pid_list[[length(pid_list) + 1L]] <- rep(pr$id, mi)
  }
  y_star <- unlist(y_list)
  X_star <- do.call(rbind, X_list)
  Z <- do.call(rbind, Z_list)
  pids <- unlist(pid_list)
  K <- ncol(X_star)

  A1 <- solve(crossprod(Z))
  XZ <- crossprod(X_star, Z)
  M1 <- solve(XZ %*% A1 %*% t(XZ))
  b1 <- as.numeric(M1 %*% XZ %*% (A1 %*% crossprod(Z, y_star)))
  e1 <- as.numeric(y_star - X_star %*% b1)
  sig2_1 <- sum(e1^2) / (length(y_star) - K)
  V1_gmm <- sig2_1 * M1

  Omega1 <- matrix(0, nrow = ncol(Z), ncol = ncol(Z))
  for (uid in unique(pids)) {
    idx <- which(pids == uid)
    ze <- crossprod(Z[idx, , drop = FALSE], e1[idx])
    Omega1 <- Omega1 + tcrossprod(ze)
  }
  V1_rob <- M1 %*% (XZ %*% A1 %*% Omega1 %*% A1 %*% t(XZ)) %*% M1

  A2 <- solve(Omega1)
  M2 <- solve(XZ %*% A2 %*% t(XZ))
  b2 <- as.numeric(M2 %*% XZ %*% (A2 %*% crossprod(Z, y_star)))
  e2 <- as.numeric(y_star - X_star %*% b2)
  D_mat <- matrix(0, nrow = K, ncol = K)
  w_e2 <- A2 %*% crossprod(Z, e2)
  for (j in seq_len(K)) {
    dOmega_neg <- matrix(0, nrow = ncol(Z), ncol = ncol(Z))
    for (uid in unique(pids)) {
      idx <- which(pids == uid)
      Zi <- Z[idx, , drop = FALSE]
      ze <- as.numeric(crossprod(Zi, e1[idx]))
      zx <- as.numeric(crossprod(Zi, X_star[idx, j]))
      dOmega_neg <- dOmega_neg + tcrossprod(zx, ze) + tcrossprod(ze, zx)
    }
    D_mat[, j] <- as.numeric(M2 %*% XZ %*% (A2 %*% (dOmega_neg %*% w_e2)))
  }
  V2_wc <- M2 + D_mat %*% M2 + M2 %*% t(D_mat) + D_mat %*% V1_rob %*% t(D_mat)
  list(b1 = b1, sig2_1 = sig2_1, V1_gmm = V1_gmm, V1_rob = V1_rob, b2 = b2, V2_wc = V2_wc)
}

test_that("round2 P0: xtdpd ..., fodeviation matches Arellano-Bover FOD GMM oracle and guards", {
  set.seed(20261229)
  N <- 45L
  T_max <- 6L
  rows <- list()
  for (i in seq_len(N)) {
    Ti <- if (i <= 10L) 5L else T_max
    alpha_i <- rnorm(1, 0, 0.8)
    x_it <- rnorm(Ti, 0, 1)
    y_it <- numeric(Ti)
    y_it[1L] <- alpha_i / (1 - 0.5) + 0.8 * x_it[1L] + rnorm(1, 0, 0.5)
    for (t in 2:Ti) {
      y_it[t] <- 0.5 * y_it[t - 1L] + 0.8 * x_it[t] + alpha_i + rnorm(1, 0, 0.5)
    }
    rows[[i]] <- data.frame(id = i, t = seq_len(Ti), y = y_it, x = x_it)
  }
  df <- do.call(rbind, rows)
  ref <- r2_fod_gmm_oracle(df, lag_min = 2L, lag_max = 4L)

  script <- paste0(
    '
xtset id t
xtdpd y L.y x, dgmmiv(y, lagrange(2 4)) div(x) noconstant fodeviation
display "KV:transform=" e(transform)
display "KV:sig2_1=" %21.15g e(sig2)
',
    r2_dump_mat("e(b)", "b1"),
    r2_dump_mat("e(V)", "V1g"),
    '
xtdpd y L.y x, dgmmiv(y, lagrange(2 4)) div(x) noconstant fodeviation vce(robust)
',
    r2_dump_mat("e(V)", "V1r"),
    '
xtdpd y L.y x, dgmmiv(y, lagrange(2 4)) div(x) noconstant fodeviation twostep vce(robust)
',
    r2_dump_mat("e(b)", "b2"),
    r2_dump_mat("e(V)", "V2wc")
  )
  res <- r2_run_kv(script, df = df)
  expect_equal(res$kv$transform, "fodeviation")
  expect_equal(as.numeric(r2_parse_mat(res$kv, "b1")), ref$b1, tolerance = 1e-7)
  expect_equal(as.numeric(res$kv$sig2_1), ref$sig2_1, tolerance = 1e-7)
  expect_equal(r2_parse_mat(res$kv, "V1g"), unname(ref$V1_gmm), tolerance = 1e-7)
  expect_equal(r2_parse_mat(res$kv, "V1r"), unname(ref$V1_rob), tolerance = 1e-7)
  expect_equal(as.numeric(r2_parse_mat(res$kv, "b2")), ref$b2, tolerance = 1e-7)
  expect_equal(r2_parse_mat(res$kv, "V2wc"), unname(ref$V2_wc), tolerance = 1e-6)

  # estat abond and lgmmiv() are rejected with r(198); interior gaps fail with r(451)
  r2_expect_rc(
    '
xtset id t
xtdpd y L.y x, dgmmiv(y, lagrange(2 4)) div(x) noconstant fodeviation
estat abond
',
    df = df, expected_rc = 198L
  )
  r2_expect_rc(
    '
xtset id t
xtdpd y L.y x, dgmmiv(y, lagrange(2 4)) lgmmiv(y) div(x) fodeviation
',
    df = df, expected_rc = 198L
  )
  r2_expect_rc(
    '
drop if id == 1 & t == 3
xtset id t
xtdpd y L.y x, dgmmiv(y, lagrange(2 4)) div(x) noconstant fodeviation
',
    df = df, expected_rc = 451L
  )
})

# ===========================================================================
# 3. P0: xttobit predict & margins for pr(a,b), e(a,b), ystar(a,b) + offset()
# ===========================================================================
r2_trunc_cens_oracle <- function(mu, sigma, a = -Inf, b = Inf) {
  a1 <- if (is.finite(a)) (a - mu) / sigma else rep(-Inf, length(mu))
  a2 <- if (is.finite(b)) (b - mu) / sigma else rep(Inf, length(mu))
  Phi1 <- pnorm(a1)
  Phi2 <- pnorm(a2)
  phi1 <- ifelse(is.finite(a1), dnorm(a1), 0)
  phi2 <- ifelse(is.finite(a2), dnorm(a2), 0)
  pr <- pmax(Phi2 - Phi1, .Machine$double.eps)
  e_val <- mu + sigma * (phi1 - phi2) / pr
  low_part <- if (is.finite(a)) a * Phi1 else 0
  high_part <- if (is.finite(b)) b * pnorm(a2, lower.tail = FALSE) else 0
  ystar_val <- low_part + high_part + (Phi2 - Phi1) * mu + sigma * (phi1 - phi2)
  list(pr = Phi2 - Phi1, e = e_val, ystar = ystar_val)
}

test_that("round2 P0: xttobit predict and margins include offset() in pr/e/ystar and reject stdf", {
  set.seed(42)
  N <- 30L
  Ti <- 5L
  df <- expand.grid(t = seq_len(Ti), id = seq_len(N))
  u_i <- rnorm(N, 0, 0.6)[df$id]
  df$x1 <- rnorm(nrow(df))
  df$x2 <- rbinom(nrow(df), 1L, 0.5)
  df$off <- seq(-0.4, 0.4, length.out = nrow(df))
  ystar <- 0.5 + 0.9 * df$x1 - 0.6 * df$x2 + df$off + u_i + rnorm(nrow(df), 0, 0.8)
  df$y <- pmax(0, ystar)

  script <- paste0(
    '
xtset id t
xttobit y x1 x2, ll(0) offset(off)
',
    r2_dump_mat("e(b)", "b"),
    r2_dump_mat("e(V)", "V"),
    '
predict double p_pr, pr(0.5, 2.5)
predict double p_e, e(0.5, 2.5)
predict double p_ys, ystar(0.5, 2.5)
summarize p_pr, meanonly
display "KV:mean_pr=" %21.15g r(mean)
summarize p_e, meanonly
display "KV:mean_e=" %21.15g r(mean)
summarize p_ys, meanonly
display "KV:mean_ys=" %21.15g r(mean)

margins, predict(e(0.5, 2.5))
',
    r2_dump_mat("r(table)", "mt_e"),
    '
margins, dydx(x1) predict(ystar(0.5, 2.5))
',
    r2_dump_mat("r(table)", "mt_ys")
  )
  res <- r2_run_kv(script, df = df)
  b <- as.numeric(r2_parse_mat(res$kv, "b"))
  V <- r2_parse_mat(res$kv, "V")

  eval_obs <- function(theta, x1_vec = df$x1) {
    X_cur <- cbind(x1_vec, df$x2, 1)
    mu <- as.numeric(X_cur %*% theta[1:3]) + df$off
    sig <- sqrt(theta[4]^2 + theta[5]^2)
    r2_trunc_cens_oracle(mu, sig, a = 0.5, b = 2.5)
  }

  obs0 <- eval_obs(b)
  expect_equal(as.numeric(res$kv$mean_pr), mean(obs0$pr), tolerance = 1e-7)
  expect_equal(as.numeric(res$kv$mean_e), mean(obs0$e), tolerance = 1e-7)
  expect_equal(as.numeric(res$kv$mean_ys), mean(obs0$ystar), tolerance = 1e-7)

  mt_e <- r2_parse_mat(res$kv, "mt_e")
  expect_equal(mt_e[1L, 1L], mean(obs0$e), tolerance = 1e-6)
  expect_equal(mt_e[2L, 1L], r2_delta_se(function(th) mean(eval_obs(th)$e), b, V), tolerance = 1e-5)

  ame_ystar <- function(th) {
    h <- 1e-6
    mean((eval_obs(th, df$x1 + h)$ystar - eval_obs(th, df$x1 - h)$ystar) / (2 * h))
  }
  mt_ys <- r2_parse_mat(res$kv, "mt_ys")
  expect_equal(mt_ys[1L, 1L], ame_ystar(b), tolerance = 1e-6)
  expect_equal(mt_ys[2L, 1L], r2_delta_se(ame_ystar, b, V), tolerance = 1e-5)

  r2_expect_rc(
    '
xtset id t
xttobit y x1 x2, ll(0) offset(off)
margins, predict(stdf)
',
    df = df, expected_rc = 198L
  )
})

# ===========================================================================
# 4. P0/P1: xtpoisson RE/normal/PA margins, e(corr) preservation, (offset) tag
# ===========================================================================
test_that("round2 P0/P1: xtpoisson margins handles RE normal/Gamma and PA preserves e(corr) and (offset)", {
  set.seed(108)
  N <- 35L
  Ti <- 4L
  df <- expand.grid(t = seq_len(Ti), id = seq_len(N))
  u_i <- rnorm(N, 0, 0.4)[df$id]
  df$x1 <- rnorm(nrow(df), 0, 0.6)
  df$x2 <- rbinom(nrow(df), 1L, 0.5)
  df$off <- rep(c(-0.2, -0.1, 0.1, 0.2), times = N)
  df$y <- rpois(nrow(df), exp(0.3 + 0.5 * df$x1 - 0.3 * df$x2 + df$off + u_i))

  script <- paste0(
    '
xtset id t
xtpoisson y x1 x2, re normal offset(off)
',
    r2_dump_mat("e(b)", "b_rn"),
    r2_dump_mat("e(V)", "V_rn"),
    '
margins
',
    r2_dump_mat("r(table)", "mt_n"),
    '
margins, predict(nu0)
',
    r2_dump_mat("r(table)", "mt_nu0"),
    '
margins, predict(iru0)
',
    r2_dump_mat("r(table)", "mt_iru0"),
    '
xtpoisson y x1 x2, re offset(off)
',
    r2_dump_mat("e(b)", "b_rg"),
    r2_dump_mat("e(V)", "V_rg"),
    '
margins, predict(nu0)
',
    r2_dump_mat("r(table)", "mg_nu0"),
    '
margins, predict(pr0(0))
',
    r2_dump_mat("r(table)", "mg_pr0"),
    '
xtpoisson y x1 x2, pa corr(ar 1) offset(off) iterate(80)
display "KV:pois_pa_corr=" e(corr)
xtnbreg y x1 x2, pa corr(independent) iterate(80)
display "KV:nb_pa_corr=" e(corr)
'
  )
  res <- r2_run_kv(script, df = df)
  b <- as.numeric(r2_parse_mat(res$kv, "b_rn"))
  V <- r2_parse_mat(res$kv, "V_rn")
  X_int <- cbind(df$x1, df$x2, 1)

  fn_n <- function(th) mean(exp(as.numeric(X_int %*% th[1:3]) + df$off + 0.5 * exp(th[4])))
  fn_nu0 <- function(th) mean(exp(as.numeric(X_int %*% th[1:3]) + df$off))
  fn_iru0 <- function(th) mean(exp(as.numeric(X_int %*% th[1:3])))

  mt_n <- r2_parse_mat(res$kv, "mt_n")
  mt_nu0 <- r2_parse_mat(res$kv, "mt_nu0")
  mt_iru0 <- r2_parse_mat(res$kv, "mt_iru0")
  expect_equal(mt_n[1L, 1L], fn_n(b), tolerance = 1e-5)
  expect_equal(mt_n[2L, 1L], r2_delta_se(fn_n, b, V), tolerance = 1e-4)
  expect_equal(mt_nu0[1L, 1L], fn_nu0(b), tolerance = 1e-6)
  expect_equal(mt_nu0[2L, 1L], r2_delta_se(fn_nu0, b, V), tolerance = 1e-5)
  expect_equal(mt_iru0[1L, 1L], fn_iru0(b), tolerance = 1e-6)
  expect_equal(mt_iru0[2L, 1L], r2_delta_se(fn_iru0, b, V), tolerance = 1e-5)

  bg <- as.numeric(r2_parse_mat(res$kv, "b_rg"))
  Vg <- r2_parse_mat(res$kv, "V_rg")
  fg_nu0 <- function(th) mean(exp(as.numeric(X_int %*% th[1:3]) + df$off))
  fg_pr0 <- function(th) mean(dpois(0L, exp(as.numeric(X_int %*% th[1:3]) + df$off)))
  mg_nu0 <- r2_parse_mat(res$kv, "mg_nu0")
  mg_pr0 <- r2_parse_mat(res$kv, "mg_pr0")
  expect_equal(mg_nu0[1L, 1L], fg_nu0(bg), tolerance = 1e-6)
  expect_equal(mg_nu0[2L, 1L], r2_delta_se(fg_nu0, bg, Vg), tolerance = 1e-5)
  expect_equal(mg_pr0[1L, 1L], fg_pr0(bg), tolerance = 1e-6)
  expect_equal(mg_pr0[2L, 1L], r2_delta_se(fg_pr0, bg, Vg), tolerance = 1e-5)

  expect_match(res$kv$pois_pa_corr, "^ar\\s*1$", ignore.case = TRUE)
  expect_equal(res$kv$nb_pa_corr, "independent")
  expect_match(res$output, "\\(offset\\)")
  expect_false(grepl("\\(exposure\\)", res$output))
})

# ===========================================================================
# 5. P0: nonlinear.rs — xtlogit,fe pu0, multi-var at() interactions, xtologit at()
# ===========================================================================
test_that("round2 P0: xtlogit, fe margins evaluates logistic pu0 and rejects default pc1", {
  set.seed(314)
  N <- 40L
  Ti <- 5L
  df <- expand.grid(t = seq_len(Ti), id = seq_len(N))
  a_i <- rnorm(N, 0, 0.7)[df$id]
  df$x1 <- rnorm(nrow(df))
  df$x2 <- rnorm(nrow(df))
  df$y <- rbinom(nrow(df), 1L, plogis(a_i + 0.8 * df$x1 - 0.5 * df$x2))

  r2_expect_rc(
    '
xtset id t
xtlogit y x1 x2, fe
margins
',
    df = df, expected_rc = 198L
  )

  script <- paste0(
    '
xtset id t
xtlogit y x1 x2, fe
',
    r2_dump_mat("e(b)", "b"),
    r2_dump_mat("e(V)", "V"),
    '
margins, predict(pu0)
',
    r2_dump_mat("r(table)", "mt_pu0"),
    '
margins, dydx(x1) predict(pu0)
',
    r2_dump_mat("r(table)", "mt_dydx")
  )
  res <- r2_run_kv(script, df = df)
  b <- as.numeric(r2_parse_mat(res$kv, "b"))
  V <- r2_parse_mat(res$kv, "V")
  grp_sum <- ave(df$y, df$id, FUN = sum)
  esamp <- grp_sum > 0 & grp_sum < Ti
  Xs <- as.matrix(df[esamp, c("x1", "x2")])

  fn_pu0 <- function(th) mean(plogis(as.numeric(Xs %*% th)))
  fn_dydx <- function(th) {
    p <- plogis(as.numeric(Xs %*% th))
    mean(th[1L] * p * (1 - p))
  }
  mt_pu0 <- r2_parse_mat(res$kv, "mt_pu0")
  mt_dydx <- r2_parse_mat(res$kv, "mt_dydx")
  expect_equal(mt_pu0[1L, 1L], fn_pu0(b), tolerance = 1e-6)
  expect_equal(mt_pu0[2L, 1L], r2_delta_se(fn_pu0, b, V), tolerance = 1e-5)
  expect_equal(mt_dydx[1L, 1L], fn_dydx(b), tolerance = 1e-6)
  expect_equal(mt_dydx[2L, 1L], r2_delta_se(fn_dydx, b, V), tolerance = 1e-5)
})

test_that("round2 P0: multi-variable at() evaluates interactions simultaneously and works for xtologit", {
  set.seed(2718)
  N <- 45L
  Ti <- 4L
  df <- expand.grid(t = seq_len(Ti), id = seq_len(N))
  df$south <- as.integer(df$id > (N / 2))
  df$year <- 78 + df$t * 2
  eta <- -3.0 + 0.6 * df$south + 0.03 * df$year + 0.04 * (df$south * df$year)
  df$y_bin <- rbinom(nrow(df), 1L, plogis(eta))

  u_i <- rnorm(N, 0, 0.5)[df$id]
  df$x1 <- rnorm(nrow(df))
  df$x2 <- rnorm(nrow(df))
  lat <- 0.9 * df$x1 - 0.5 * df$x2 + u_i + rlogis(nrow(df))
  df$y_ord <- as.integer(cut(lat, breaks = c(-Inf, -0.5, 0.8, Inf)))

  script <- paste0(
    '
xtset id t
xtlogit y_bin i.south##c.year, pa corr(independent)
',
    r2_dump_mat("e(b)", "b_pa"),
    '
margins, at(south=(0 1) year=(80 84))
',
    r2_dump_mat("r(table)", "mt_at"),
    '
margins, dydx(year) at(south=(0 1) year=80)
',
    r2_dump_mat("r(table)", "mt_dydx_at"),
    '
xtologit y_ord x1 x2
',
    r2_dump_mat("e(b)", "b_olo"),
    '
margins, at(x1=(-1 1)) predict(pr outcome(2))
',
    r2_dump_mat("r(table)", "mt_olo")
  )
  res <- r2_run_kv(script, df = df)
  b_pa <- as.numeric(r2_parse_mat(res$kv, "b_pa"))
  eval_pa_cell <- function(s_val, y_val) {
    if (length(b_pa) == 6L) {
      xb <- b_pa[2L] * s_val + b_pa[3L] * y_val + b_pa[5L] * (s_val * y_val) + b_pa[6L]
      slope_y <- b_pa[3L] + b_pa[5L] * s_val
    } else {
      xb <- b_pa[1L] * s_val + b_pa[2L] * y_val + b_pa[3L] * (s_val * y_val) + b_pa[4L]
      slope_y <- b_pa[2L] + b_pa[3L] * s_val
    }
    p <- plogis(xb)
    list(p = p, dydx_y = slope_y * p * (1 - p))
  }

  mt_at <- r2_parse_mat(res$kv, "mt_at")
  expected_at <- c(
    eval_pa_cell(0, 80)$p, eval_pa_cell(0, 84)$p,
    eval_pa_cell(1, 80)$p, eval_pa_cell(1, 84)$p
  )
  expect_equal(as.numeric(mt_at[1L, ]), expected_at, tolerance = 1e-6)

  mt_dydx_at <- r2_parse_mat(res$kv, "mt_dydx_at")
  expect_equal(
    as.numeric(mt_dydx_at[1L, ]),
    c(eval_pa_cell(0, 80)$dydx_y, eval_pa_cell(1, 80)$dydx_y),
    tolerance = 1e-6
  )

  b_olo <- as.numeric(r2_parse_mat(res$kv, "b_olo"))
  gh <- r2_gh_prob_quad(12L)
  eval_olo_out2 <- function(x1_override) {
    eta_i <- b_olo[1L] * x1_override + b_olo[2L] * df$x2
    sig_u <- sqrt(max(b_olo[5L], 0))
    mean(vapply(eta_i, function(e_i) {
      u_nodes <- sig_u * gh$z
      sum(gh$w * (plogis(b_olo[4L] - e_i - u_nodes) - plogis(b_olo[3L] - e_i - u_nodes)))
    }, numeric(1)))
  }
  mt_olo <- r2_parse_mat(res$kv, "mt_olo")
  expect_equal(as.numeric(mt_olo[1L, ]), c(eval_olo_out2(-1), eval_olo_out2(1)), tolerance = 1e-5)
})

# ===========================================================================
# 6. P1/P2: noconstant, dkraay delta, xtheckman, quadchk, Hadri robust, xtfrontier
# ===========================================================================
test_that("round2 P1: xtpcse and xtrc preserve noconstant into margins", {
  set.seed(77)
  N <- 12L
  Ti <- 10L
  df <- expand.grid(t = seq_len(Ti), id = seq_len(N))
  df$x1 <- rnorm(nrow(df))
  df$x2 <- rnorm(nrow(df))
  df$y <- 1.4 * df$x1 - 0.7 * df$x2 + rnorm(nrow(df), 0, 0.5)

  script <- paste0(
    '
xtset id t
xtpcse y x1 x2, noconstant
',
    r2_dump_mat("e(b)", "b_pcse"),
    r2_dump_mat("e(V)", "V_pcse"),
    '
margins, dydx(x1)
',
    r2_dump_mat("r(table)", "m_pcse"),
    '
xtrc y x1 x2, noconstant
',
    r2_dump_mat("e(b)", "b_rc"),
    r2_dump_mat("e(V)", "V_rc"),
    '
margins, dydx(x1)
',
    r2_dump_mat("r(table)", "m_rc")
  )
  res <- r2_run_kv(script, df = df)
  expect_equal(r2_parse_mat(res$kv, "m_pcse")[1L, 1L], r2_parse_mat(res$kv, "b_pcse")[1L, 1L], tolerance = 1e-10)
  expect_equal(r2_parse_mat(res$kv, "m_pcse")[2L, 1L], sqrt(r2_parse_mat(res$kv, "V_pcse")[1L, 1L]), tolerance = 1e-8)
  expect_equal(r2_parse_mat(res$kv, "m_rc")[1L, 1L], r2_parse_mat(res$kv, "b_rc")[1L, 1L], tolerance = 1e-10)
  expect_equal(r2_parse_mat(res$kv, "m_rc")[2L, 1L], sqrt(r2_parse_mat(res$kv, "V_rc")[1L, 1L]), tolerance = 1e-8)
})

test_that("round2 P1: Driscoll-Kraay vce(dkraay) is invariant to time-grid delta scaling", {
  set.seed(99)
  N <- 20L
  Ti <- 14L
  df <- expand.grid(t = seq_len(Ti), id = seq_len(N))
  df$yr5 <- 1950L + 5L * df$t
  df$x1 <- rnorm(nrow(df))
  df$x2 <- rnorm(nrow(df))
  df$y <- 0.5 * df$x1 + 1.1 * df$x2 + rnorm(N, 0, 0.5)[df$id] + rnorm(nrow(df), 0, 0.4)

  script <- paste0(
    '
xtset id t
xtreg y x1 x2, fe vce(dkraay bartlett 2)
',
    r2_dump_mat("e(V)", "V_b1"),
    '
xtreg y x1 x2, fe vce(dkraay nwest opt)
',
    r2_dump_mat("e(V)", "V_o1"),
    '
xtset id yr5, delta(5)
xtreg y x1 x2, fe vce(dkraay bartlett 2)
',
    r2_dump_mat("e(V)", "V_b5"),
    '
xtreg y x1 x2, fe vce(dkraay nwest opt)
',
    r2_dump_mat("e(V)", "V_o5")
  )
  res <- r2_run_kv(script, df = df)
  expect_equal(r2_parse_mat(res$kv, "V_b5"), r2_parse_mat(res$kv, "V_b1"), tolerance = 1e-11)
  expect_equal(r2_parse_mat(res$kv, "V_o5"), r2_parse_mat(res$kv, "V_o1"), tolerance = 1e-11)
})

test_that("round2 P1/P2: xtheckman margins, quadchk guard, Hadri kernel+robust, and xtfrontier constraints", {
  set.seed(515)
  N <- 35L
  Ti <- 4L
  df <- expand.grid(t = seq_len(Ti), id = seq_len(N))
  df$x1 <- rnorm(nrow(df))
  df$z1 <- rnorm(nrow(df))
  df$g <- rbinom(nrow(df), 1L, 0.5)
  sel <- (0.5 + 0.8 * df$x1 + 0.9 * df$z1 + rnorm(nrow(df))) > 0
  df$s <- as.integer(sel)
  df$y <- ifelse(sel, 1.0 + 0.7 * df$x1 + 0.3 * df$g + rnorm(nrow(df), 0, 0.6), NA_real_)
  df$y_bin <- as.integer(df$x1 + rnorm(nrow(df)) > 0)
  df$y_sf <- 2.0 + 0.6 * df$x1 + rnorm(nrow(df), 0, 0.3)

  r2_expect_rc(
    '
xtset id t
xtheckman y x1 i.g, select(s = x1 z1)
margins, predict(stdp)
',
    df = df, expected_rc = 198L
  )

  res_heck <- r2_run_kv(
    '
xtset id t
xtheckman y x1 i.g, select(s = x1 z1)
margins, dydx(x1)
margins g
',
    df = df
  )
  expect_match(res_heck$output, "Average marginal effects")
  expect_match(res_heck$output, "0\\.g")
  expect_match(res_heck$output, "1\\.g")

  r2_expect_rc(
    '
xtset id t
xtlogit y_bin x1, re
regress y_bin x1
quadchk
',
    df = df, expected_rc = 301L
  )

  r2_expect_rc(
    '
xtset id t
constraint 1 [y_sf]x1 = 0
xtfrontier y_sf x1, ti constraints(1)
',
    df = df, expected_rc = 198L
  )

  # Hadri LM with both kernel(bartlett 5) and robust uses per-panel LRV normalization
  px <- as.data.frame(haven::read_dta(manual_data_path("pennxrate")))
  d_oecd <- px[px$oecd == 1, ]
  d_oecd <- d_oecd[order(d_oecd$id, d_oecd$year), ]
  y_dm <- d_oecd$lnrxrate - ave(d_oecd$lnrxrate, d_oecd$year, FUN = mean)
  panels <- split(y_dm, d_oecd$id)
  N_p <- length(panels)
  TT <- length(panels[[1L]])
  lm_i <- vapply(panels, function(yi) {
    ei <- yi - mean(yi)
    eta_i <- sum(cumsum(ei)^2) / (TT^2)
    lrv <- sum(ei^2) / TT
    for (j in 1:5) {
      w_j <- 1 - j / 6
      lrv <- lrv + 2 * w_j * sum(ei[(j + 1L):TT] * ei[1L:(TT - j)]) / TT
    }
    eta_i / lrv
  }, numeric(1))
  z_rob_oracle <- sqrt(N_p) * (mean(lm_i) - 1 / 6) / sqrt(1 / 45)

  res_h <- r2_run_kv(
    '
use "pennxrate.dta", clear
xtunitroot hadri lnrxrate if oecd, kernel(bartlett 5) robust demean
display "KV:z_rob=" %21.15g r(z)
xtunitroot hadri lnrxrate if oecd, kernel(bartlett 5) demean
display "KV:z_pool=" %21.15g r(z)
',
    data = "pennxrate"
  )
  expect_equal(as.numeric(res_h$kv$z_rob), z_rob_oracle, tolerance = 1e-4)
  expect_equal(as.numeric(res_h$kv$z_pool), 9.0953, tolerance = 1e-4)
  expect_true(abs(as.numeric(res_h$kv$z_rob) - as.numeric(res_h$kv$z_pool)) > 1.0)
})
