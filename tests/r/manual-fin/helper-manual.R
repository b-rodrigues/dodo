# Shared helpers and independent R oracles for Stata 19 Financial Statistics
# Reference Manual example tests (`tests/r/manual-fin/`).

suppressPackageStartupMessages({
  library(testthat)
  library(haven)
  library(rhea)
})

if (!nzchar(Sys.getenv("DODO_NO_PROFILE"))) {
  Sys.setenv(DODO_NO_PROFILE = "1")
}

manual_tag <- function(res, tag) {
  lines <- grep(paste0("^", tag, "="), res$lines, value = TRUE)
  if (length(lines) == 0L) return(NA_character_)
  trimws(sub(paste0("^", tag, "="), "", lines[[length(lines)]]))
}

manual_num <- function(res, tag) {
  suppressWarnings(as.numeric(manual_tag(res, tag)))
}

manual_section <- function(res, start_marker, end_marker = NULL) {
  starts <- grep(paste0("^", start_marker, "$"), res$lines)
  if (length(starts) == 0L) {
    stop("Start marker not found in Dodo output: ", start_marker, call. = FALSE)
  }
  from <- starts[[length(starts)]] + 1L
  if (is.null(end_marker)) {
    to <- length(res$lines)
  } else {
    ends <- grep(paste0("^", end_marker, "$"), res$lines)
    ends <- ends[ends > from]
    to <- if (length(ends) == 0L) length(res$lines) else ends[[1]] - 1L
  }
  lines <- if (from <= to) res$lines[from:to] else character()
  res$lines <- lines
  res$output <- paste(lines, collapse = "\n")
  res
}

expect_manual_output_match <- function(res, pattern) {
  expect_true(
    any(grepl(pattern, res$lines, perl = TRUE)),
    info = paste(
      "Dodo output did not match manual pattern:", pattern,
      "\n--- Dodo output ---\n", res$output
    )
  )
}

expect_manual_num_approx <- function(res, tag, expected, tol = 1e-4, label = tag) {
  got <- manual_num(res, tag)
  expect_true(
    is.finite(got) && abs(got - expected) <= tol,
    info = sprintf(
      "%s mismatch: got %s, expected %s (tol %s)\n--- Dodo output ---\n%s",
      label, format(got, digits = 12), format(expected, digits = 12), format(tol), res$output
    )
  )
}

expect_manual_row_approx <- function(res, row_pattern, expected, tol = 1e-4, rel_tol = 0, label = NULL) {
  hits <- grep(row_pattern, res$lines, value = TRUE, perl = TRUE)
  expect_true(
    length(hits) > 0L,
    info = paste(
      "No line matched row pattern:", row_pattern,
      if (!is.null(label)) paste0(" (", label, ")") else "",
      "\n--- Dodo output ---\n", res$output
    )
  )
  if (length(hits) == 0L) return(invisible(NULL))
  num_re <- "-?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+-]?\\d+)?"
  best_ok <- FALSE
  best_msg <- ""
  for (ln in hits) {
    rhs <- sub(row_pattern, "", ln, perl = TRUE)
    rhs <- gsub("(?<=\\d),(?=\\d{3}\\b)", "", rhs, perl = TRUE)
    m <- gregexpr(num_re, rhs, perl = TRUE)
    vals <- as.numeric(regmatches(rhs, m)[[1]])
    if (length(vals) < length(expected)) {
      best_msg <- paste("Expected", length(expected), "numbers after", row_pattern, "but got", length(vals), "in:", ln)
      next
    }
    got <- vals[seq_along(expected)]
    diffs <- abs(got - expected)
    limits <- pmax(tol, rel_tol * abs(expected))
    if (all(is.finite(got) & diffs <= limits)) {
      best_ok <- TRUE
      break
    }
    best_msg <- sprintf(
      "Approx mismatch for %s%s\n  line: %s\n  got:  %s\n  exp:  %s\n  diff: %s (lim: %s)",
      row_pattern, if (!is.null(label)) paste0(" [", label, "]") else "",
      ln,
      paste(format(got, digits = 8), collapse = ", "),
      paste(format(expected, digits = 8), collapse = ", "),
      paste(format(diffs, digits = 3), collapse = ", "),
      paste(format(limits, digits = 3), collapse = ", ")
    )
  }
  expect_true(best_ok, info = best_msg)
}

expect_manual_plot_saved <- function(res, filename) {
  path <- file.path(res$workdir, filename)
  expect_true(file.exists(path), info = paste("Expected graph not found:", path, "\n", res$output))
  if (file.exists(path)) {
    expect_gt(file.info(path)$size, 0)
    if (grepl("\\.svg$", filename, ignore.case = TRUE)) {
      txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
      expect_true(grepl("<svg\\b", txt, perl = TRUE),
                  info = paste("Exported SVG lacks <svg> root element:", filename))
    }
  }
}

manual_fin_data_dir <- function() {
  file.path(rhea::repo_root(), "tests", "r", "manual-fin", "data")
}

download_if_missing <- function(url, path) {
  if (file.exists(path) && file.info(path)$size > 0) return(path)
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = "manual-fin-", tmpdir = dirname(path))
  old_timeout <- getOption("timeout")
  options(timeout = max(old_timeout, 120))
  on.exit(options(timeout = old_timeout), add = TRUE)
  err <- NULL
  ok <- tryCatch(
    {
      utils::download.file(url, destfile = tmp, mode = "wb", quiet = TRUE)
      TRUE
    },
    error = function(e) { err <<- conditionMessage(e); FALSE },
    warning = function(w) { err <<- conditionMessage(w); FALSE }
  )
  if (!ok || !file.exists(tmp) || file.info(tmp)$size == 0) {
    unlink(tmp)
    stop("Failed to download ", url, if (!is.null(err)) paste0(": ", err) else "", call. = FALSE)
  }
  if (!file.rename(tmp, path)) {
    unlink(tmp)
    stop("Could not move downloaded file into ", path, call. = FALSE)
  }
  path
}

manual_data_path <- function(name) {
  file_name <- if (grepl("\\.dta$", name)) name else paste0(name, ".dta")
  download_if_missing(
    paste0("https://www.stata-press.com/data/r19/", file_name),
    file.path(manual_fin_data_dir(), file_name)
  )
}

manual_bcal_path <- function(name = "_stock.stbcal") {
  download_if_missing(
    paste0("https://www.stata.com/businesscals/r19/files/", name),
    file.path(manual_fin_data_dir(), name)
  )
}

run_manual_example <- function(code, data = character(), bcals = character(),
                               quiet = FALSE, allow_gui_noop = FALSE,
                               cleanup_env = parent.frame()) {
  wd <- tempfile("dodo-manual-fin-")
  dir.create(wd, recursive = TRUE)
  if (!is.null(cleanup_env)) {
    do.call(
      base::on.exit,
      list(bquote(unlink(.(wd), recursive = TRUE)), add = TRUE),
      envir = cleanup_env
    )
  }
  for (name in data) {
    src <- manual_data_path(name)
    file.copy(src, file.path(wd, basename(src)), overwrite = TRUE)
  }
  for (bc in bcals) {
    src <- manual_bcal_path(bc)
    file.copy(src, file.path(wd, basename(src)), overwrite = TRUE)
  }
  script_path <- file.path(wd, "test.do")
  writeLines(code, script_path)
  res <- rhea::run_dodo(
    script = script_path,
    workdir = wd,
    quiet = quiet,
    extra_args = if (allow_gui_noop) "--allow-gui-noop" else character()
  )
  res$workdir <- wd
  res
}

# Read a numeric matrix printed by `matlist` or emitted via display loop.
read_dodo_mat_tags <- function(res, prefix, nrow, ncol) {
  m <- matrix(NA_real_, nrow = nrow, ncol = ncol)
  for (i in seq_len(nrow)) {
    for (j in seq_len(ncol)) {
      m[i, j] <- manual_num(res, sprintf("%s_%d_%d", prefix, i, j))
    }
  }
  m
}

dodo_mat_display_lines <- function(mat_expr, prefix, nrow, ncol) {
  lines <- character()
  for (i in seq_len(nrow)) {
    for (j in seq_len(ncol)) {
      lines <- c(lines, sprintf('display "%s_%d_%d=" %%20.12g el(%s,%d,%d)', prefix, i, j, mat_expr, i, j))
    }
  }
  lines
}

# ---------------------------------------------------------------------------
# Independent R oracles (base R + stats + haven) — verified against Stata 19
# ---------------------------------------------------------------------------

load_finex <- function() {
  haven::read_dta(manual_data_path("finex"))
}

oracle_finreturns <- function(x, type = "simple", mult = NULL, add = NULL, m = NULL) {
  x <- as.numeric(x)
  n <- length(x)
  lag_x <- c(NA_real_, x[-n])
  r <- switch(
    type,
    simple = (x - lag_x) / lag_x,
    ratio = x / lag_x,
    fdiff = x - lag_x,
    log = log(x / lag_x),
    annual = (x / lag_x)^m - 1,
    logannual = log(x / lag_x) * m,
    stop("Unknown return type: ", type)
  )
  if (!is.null(mult)) r <- r * mult
  if (!is.null(add)) r <- r + as.numeric(add)
  as.numeric(r)
}

oracle_finportfolio_equal <- function(R, rf = NULL) {
  K <- ncol(R)
  w <- rep(1 / K, K)
  mu <- colMeans(R)
  S <- stats::cov(R)
  ret <- sum(w * mu)
  v <- drop(t(w) %*% S %*% w)
  if (is.null(rf)) {
    rf_bar <- 0
    sharpe <- ret / sqrt(v)
  } else {
    rf_bar <- mean(rf)
    Re <- R - rf
    sharpe <- sum(w * colMeans(Re)) / sqrt(drop(t(w) %*% stats::cov(Re) %*% w))
  }
  list(w = w, ret = ret, var = v, sd = sqrt(v), rf = rf_bar, sharpe = sharpe)
}

oracle_finportfolio_minvar <- function(R, target = NULL, noshort = FALSE, gamma = NULL, rf = NULL) {
  K <- ncol(R)
  mu <- colMeans(R)
  S <- stats::cov(R)
  if (!noshort) {
    if (is.null(target)) {
      A <- rbind(cbind(S, rep(1, K)), c(rep(1, K), 0))
      sol <- solve(A, c(rep(0, K), 1))
      w <- sol[seq_len(K)]
    } else {
      A <- rbind(cbind(S, mu, rep(1, K)), c(mu, 0, 0), c(rep(1, K), 0, 0))
      sol <- solve(A, c(rep(0, K), target, 1))
      w <- sol[seq_len(K)]
    }
  } else {
    g <- if (!is.null(gamma)) gamma else if (!is.null(target)) 0.0001 * target else 0.0001 * (min(mu) + max(mu)) / 2
    if (is.null(target)) {
      f <- function(u) {
        w <- exp(u - max(u)); w <- w / sum(w)
        drop(t(w) %*% S %*% w) - g * sum(log(w))
      }
      o <- stats::optim(rep(0, K), f, method = "BFGS", control = list(reltol = 1e-15, abstol = 1e-15, maxit = 5000))
      w <- exp(o$par - max(o$par)); w <- w / sum(w)
    } else {
      # Solve equality-constrained barrier problem via damped Newton-Raphson.
      lo <- which(mu < target)
      hi <- which(mu > target)
      stopifnot(length(lo) > 0L, length(hi) > 0L)
      m_lo <- mean(mu[lo]); m_hi <- mean(mu[hi])
      alpha <- (m_hi - target) / (m_hi - m_lo)
      w <- numeric(K)
      w[lo] <- alpha / length(lo)
      w[hi] <- (1 - alpha) / length(hi)
      A <- rbind(mu, rep(1, K))
      for (iter in seq_len(200L)) {
        grad <- 2 * drop(S %*% w) - g / w
        H <- 2 * S + diag(g / (w^2), K)
        KKT <- rbind(cbind(H, t(A)), cbind(A, matrix(0, 2, 2)))
        rhs <- c(-grad, -(drop(A %*% w) - c(target, 1)))
        step <- solve(KKT, rhs)[seq_len(K)]
        if (max(abs(step)) < 1e-12) break
        s_len <- 1
        while (any(w + s_len * step <= 1e-15)) s_len <- s_len * 0.5
        f0 <- drop(t(w) %*% S %*% w) - g * sum(log(w))
        while (s_len > 1e-12) {
          wn <- w + s_len * step
          fn <- drop(t(wn) %*% S %*% wn) - g * sum(log(wn))
          if (fn <= f0 + 1e-4 * s_len * sum(grad * step)) break
          s_len <- s_len * 0.5
        }
        w <- w + s_len * step
      }
    }
  }
  ret <- sum(w * mu)
  v <- drop(t(w) %*% S %*% w)
  if (is.null(rf)) {
    rf_bar <- 0
    sharpe <- ret / sqrt(v)
  } else {
    rf_bar <- mean(rf)
    Re <- R - rf
    sharpe <- sum(w * colMeans(Re)) / sqrt(drop(t(w) %*% stats::cov(Re) %*% w))
  }
  list(w = w, ret = ret, var = v, sd = sqrt(v), rf = rf_bar, sharpe = sharpe)
}

oracle_finportfolio_maxsharpe <- function(R, noshort = FALSE, gamma = NULL, rf = NULL) {
  K <- ncol(R)
  mu <- colMeans(R)
  S <- stats::cov(R)
  Re <- if (is.null(rf)) R else R - rf
  mu_e <- colMeans(Re)
  S_e <- stats::cov(Re)
  if (!noshort) {
    z <- solve(S_e, mu_e)
    w <- z / sum(z)
  } else {
    g <- if (!is.null(gamma)) gamma else 0.0001 * (min(mu_e) + max(mu_e)) / 2
    f <- function(u) {
      w <- exp(u - max(u)); w <- w / sum(w)
      -(sum(w * mu_e) / sqrt(drop(t(w) %*% S_e %*% w)) + g * sum(log(w)))
    }
    o <- stats::nlminb(rep(0, K), f, control = list(rel.tol = 1e-13, x.tol = 1e-13, eval.max = 5000, iter.max = 2000))
    w <- exp(o$par - max(o$par)); w <- w / sum(w)
  }
  ret <- sum(w * mu)
  v <- drop(t(w) %*% S %*% w)
  rf_bar <- if (is.null(rf)) 0 else mean(rf)
  sharpe <- sum(w * mu_e) / sqrt(drop(t(w) %*% S_e %*% w))
  list(w = w, ret = ret, var = v, sd = sqrt(v), rf = rf_bar, sharpe = sharpe)
}

oracle_finsummarize <- function(R, rf = NULL, bench = NULL, adjust = FALSE, nodfk = FALSE) {
  R <- as.matrix(R)
  N <- nrow(R)
  K <- ncol(R)
  if (is.null(rf)) rf <- rep(0, N)
  c_df <- if (nodfk) 1 else N / (N - 1)
  est_list <- list()
  psi_list <- list()
  for (j in seq_len(K)) {
    y <- R[, j]
    re <- y - rf
    mu <- mean(y)
    sd_y <- sqrt(c_df * mean((y - mu)^2))
    mu_e <- mean(re)
    sd_e <- sqrt(c_df * mean((re - mu_e)^2))
    sh <- mu_e / sd_e
    psi_mu <- y - mu
    psi_sd <- (c_df * (y - mu)^2 - sd_y^2) / (2 * sd_y)
    psi_mu_e <- re - mu_e
    psi_sd_e <- (c_df * (re - mu_e)^2 - sd_e^2) / (2 * sd_e)
    psi_sh <- (psi_mu_e - sh * psi_sd_e) / sd_e
    if (is.null(bench)) {
      est_list[[j]] <- c(mean = mu, sd = sd_y, sharpe = sh)
      psi_list[[j]] <- cbind(psi_mu, psi_sd, psi_sh)
    } else {
      x <- if (adjust) bench - rf else bench
      Xm <- cbind(1, x)
      ab <- solve(crossprod(Xm), crossprod(Xm, re))
      e <- re - drop(Xm %*% ab)
      Ginv <- solve(crossprod(Xm) / N)
      psi_ab <- t(Ginv %*% t(Xm * e))
      tr <- mu_e / ab[2]
      psi_tr <- (psi_mu_e - tr * psi_ab[, 2]) / ab[2]
      est_list[[j]] <- c(mean = mu, sd = sd_y, sharpe = sh, treynor = tr, alpha = ab[1], beta = ab[2])
      psi_list[[j]] <- cbind(psi_mu, psi_sd, psi_sh, psi_tr, psi_ab[, 1], psi_ab[, 2])
    }
  }
  Psi <- do.call(cbind, psi_list)
  V <- crossprod(Psi) / (N^2)
  list(b = unlist(est_list), V = V, se = sqrt(diag(V)), est_mat = do.call(rbind, est_list))
}

oracle_capm <- function(Y, X, rf = NULL, adjust_cols = integer(), noconstant = FALSE, vce = "robust", hac_lag = NULL) {
  Y <- as.matrix(Y)
  X <- as.matrix(X)
  T_obs <- nrow(Y)
  K <- ncol(Y)
  M <- ncol(X)
  if (!is.null(rf)) {
    Y <- Y - rf
    for (j in adjust_cols) X[, j] <- X[, j] - rf
  }
  Xm <- if (noconstant) X else cbind(X, 1)
  P <- ncol(Xm)
  B <- solve(crossprod(Xm), crossprod(Xm, Y))
  E <- Y - Xm %*% B
  XtXinv <- solve(crossprod(Xm))
  # Stacked scores S: T x (K * P)
  if (vce == "unadjusted") {
    Sig <- crossprod(E) / T_obs
    V <- kronecker(Sig, XtXinv)
  } else {
    S <- matrix(0, T_obs, K * P)
    for (k in seq_len(K)) {
      cols <- ((k - 1L) * P + 1L):(k * P)
      S[, cols] <- (Xm * E[, k]) %*% XtXinv
    }
    if (vce == "robust") {
      V <- crossprod(S)
    } else if (vce == "hac") {
      L <- if (is.null(hac_lag)) T_obs - 2L else hac_lag
      V <- crossprod(S)
      if (L >= 1L) {
        for (l in seq_len(L)) {
          w <- 1 - l / (L + 1)
          G <- crossprod(S[(l + 1):T_obs, , drop = FALSE], S[1:(T_obs - l), , drop = FALSE])
          V <- V + w * (G + t(G))
        }
      }
    } else {
      stop("Unsupported vce in oracle_capm: ", vce)
    }
  }
  out <- list(B = B, V = V, se = matrix(sqrt(diag(V)), P, K))
  if (!noconstant) {
    idx_a <- seq_len(K) * P
    a_hat <- B[P, ]
    V_aa <- V[idx_a, idx_a, drop = FALSE]
    chi2 <- drop(t(a_hat) %*% solve(V_aa, a_hat))
    xbar <- colMeans(X)
    Om <- crossprod(sweep(X, 2, xbar)) / T_obs
    Sig_grs <- crossprod(E) / (T_obs - M - 1)
    F_stat <- (T_obs * (T_obs - K - M) / (K * (T_obs - M - 1))) *
      (1 + drop(t(xbar) %*% solve(Om, xbar)))^(-1) *
      drop(t(a_hat) %*% solve(Sig_grs, a_hat))
    out$alpha <- a_hat
    out$grs_chi2 <- chi2
    out$grs_chi2_p <- stats::pchisq(chi2, K, lower.tail = FALSE)
    out$grs_F <- F_stat
    out$grs_F_p <- stats::pf(F_stat, K, T_obs - K - M, lower.tail = FALSE)
    out$grs_df_num <- K
    out$grs_df_den <- T_obs - K - M
  }
  out
}

oracle_fmb <- function(Y, X, rf = NULL, adjust_cols = integer(), noconstant = FALSE,
                       gls = FALSE, dfk = FALSE, shanken = FALSE) {
  Y <- as.matrix(Y)
  X <- as.matrix(X)
  T_obs <- nrow(Y)
  K <- ncol(Y)
  M <- ncol(X)
  if (!is.null(rf)) {
    Y <- Y - rf
    for (j in adjust_cols) X[, j] <- X[, j] - rf
  }
  Xm <- if (noconstant) X else cbind(X, 1)
  B1 <- solve(crossprod(Xm), crossprod(Xm, Y))
  E1 <- Y - Xm %*% B1
  Sigma_e <- crossprod(E1) / T_obs
  betas <- t(B1[seq_len(M), , drop = FALSE]) # K x M
  Z <- cbind(betas, 1) # K x (M + 1)
  if (!gls) {
    W <- solve(crossprod(Z), t(Z))
  } else {
    Sinv <- solve(Sigma_e)
    W <- solve(t(Z) %*% Sinv %*% Z, t(Z) %*% Sinv)
  }
  theta_t <- W %*% t(Y) # (M + 1) x T
  theta_hat <- rowMeans(theta_t)
  centered <- theta_t - theta_hat
  denom <- if (dfk) T_obs * (T_obs - 1) else T_obs^2
  V <- tcrossprod(centered) / denom
  if (shanken) {
    xbar <- colMeans(X)
    Sig_x <- crossprod(sweep(X, 2, xbar)) / T_obs
    lam <- theta_hat[seq_len(M)]
    c_sh <- drop(t(lam) %*% solve(Sig_x, lam))
    Sig_pad <- matrix(0, M + 1, M + 1)
    Sig_pad[seq_len(M), seq_len(M)] <- Sig_x
    V <- (1 / T_obs) * ((1 + c_sh) * (T_obs * V - Sig_pad) + Sig_pad)
  }
  list(b = theta_hat, V = V, se = sqrt(diag(V)), beta = betas, Sigma_e = Sigma_e, theta_t = t(theta_t))
}

oracle_stata_pctile <- function(x, p, altdef = FALSE) {
  xs <- sort(x)
  n <- length(xs)
  if (!altdef) {
    P <- n * p / 100
    i <- floor(P)
    if (i == P && i >= 1 && i < n) {
      (xs[i] + xs[i + 1]) / 2
    } else {
      xs[min(n, max(1, i + 1))]
    }
  } else {
    u <- (n + 1) * p / 100
    i <- floor(u)
    h <- u - i
    x_lo <- if (i <= 0) xs[1] else xs[min(n, i)]
    x_hi <- if (i + 1 > n) xs[n] else xs[max(1, i + 1)]
    (1 - h) * x_lo + h * x_hi
  }
}

oracle_var_normal <- function(x, p) {
  mean(x) + stats::sd(x) * stats::qnorm(p / 100)
}

oracle_var_arima <- function(x, order, p) {
  fit <- stats::arima(x, order = order, method = "ML")
  mu_hat <- x - as.numeric(stats::residuals(fit))
  sig_hat <- sqrt(fit$sigma2)
  z <- stats::qnorm(p / 100)
  pred1 <- stats::predict(fit, n.ahead = 1)
  list(
    hist = mean(mu_hat + z * sig_hat),
    onestep = as.numeric(pred1$pred) + z * as.numeric(pred1$se),
    fit = fit
  )
}

oracle_var_ewma <- function(x, lambda = NULL, p = 5, noconstant = FALSE) {
  T_n <- length(x)
  build <- function(mu, om, lam) {
    e <- x - mu
    s0 <- mean(e^2)
    h <- numeric(T_n + 1)
    h[1] <- om + s0
    for (t in 2:(T_n + 1)) h[t] <- om + lam * h[t - 1] + (1 - lam) * e[t - 1]^2
    list(e = e, h = h)
  }
  nll <- function(par) {
    idx <- 1L
    mu <- par[idx]; idx <- idx + 1L
    om <- if (noconstant) 0 else { v <- exp(par[idx]); idx <- idx + 1L; v }
    lam <- if (!is.null(lambda)) lambda else stats::plogis(par[idx])
    b <- build(mu, om, lam)
    if (any(b$h[1:T_n] <= 0)) return(1e12)
    0.5 * sum(log(2 * pi) + log(b$h[1:T_n]) + b$e^2 / b$h[1:T_n])
  }
  init <- c(mean(x))
  if (!noconstant) init <- c(init, log(0.01 * stats::var(x)))
  if (is.null(lambda)) init <- c(init, stats::qlogis(0.94))
  if (length(init) == 1L) {
    opt <- stats::optim(init, nll, method = "Brent", lower = min(x) - 10, upper = max(x) + 10)
  } else {
    opt <- stats::optim(init, nll, method = "BFGS", control = list(reltol = 1e-14, maxit = 2000))
  }
  idx <- 1L
  mu <- opt$par[idx]; idx <- idx + 1L
  om <- if (noconstant) 0 else { v <- exp(opt$par[idx]); idx <- idx + 1L; v }
  lam <- if (!is.null(lambda)) lambda else stats::plogis(opt$par[idx])
  b <- build(mu, om, lam)
  z <- stats::qnorm(p / 100)
  list(
    lambda = lam,
    omega = om,
    mu = mu,
    hist = mean(mu + z * sqrt(b$h[1:T_n])),
    onestep = mu + z * sqrt(b$h[T_n + 1])
  )
}

oracle_qged_std <- function(p, nu) {
  lam <- sqrt(2^(-2 / nu) * gamma(1 / nu) / gamma(3 / nu))
  if (p < 0.5) {
    -lam * (2 * stats::qgamma(1 - 2 * p, shape = 1 / nu, rate = 1))^(1 / nu)
  } else if (p > 0.5) {
    lam * (2 * stats::qgamma(2 * p - 1, shape = 1 / nu, rate = 1))^(1 / nu)
  } else 0
}

oracle_var_arch <- function(x, p = 5, dist = "normal", shape = NULL) {
  T_n <- length(x)
  eval_mod <- function(mu, phi, a1, b1, om, nu) {
    u <- x - mu
    e <- numeric(T_n); e[1] <- u[1]
    for (t in 2:T_n) e[t] <- u[t] - phi * u[t - 1]
    s0 <- mean(e^2)
    h <- numeric(T_n + 1); h[1] <- om + (a1 + b1) * s0
    for (t in 2:(T_n + 1)) h[t] <- om + a1 * e[t - 1]^2 + b1 * h[t - 1]
    yhat <- numeric(T_n + 1); yhat[1] <- mu
    for (t in 2:(T_n + 1)) yhat[t] <- mu + phi * u[t - 1]
    list(e = e, h = h, yhat = yhat)
  }
  nll <- function(par) {
    mu <- par[1]; phi <- par[2]; a1 <- par[3]; b1 <- par[4]; om <- par[5]
    nu <- if (dist == "normal") NA_real_ else if (!is.null(shape)) shape else {
      if (dist == "ged") exp(par[6]) else 2 + exp(par[6])
    }
    if (abs(phi) >= 0.999 || a1 < 0 || b1 < 0 || om <= 1e-12) return(1e12)
    if (dist == "ged" && (nu <= 0.1 || nu > 50)) return(1e12)
    if (dist == "t" && (nu <= 2.05 || nu > 200)) return(1e12)
    em <- eval_mod(mu, phi, a1, b1, om, nu)
    hh <- em$h[1:T_n]; ee <- em$e
    if (any(hh <= 0)) return(1e12)
    if (dist == "normal") {
      0.5 * sum(log(2 * pi) + log(hh) + ee^2 / hh)
    } else if (dist == "ged") {
      log_lam <- -log(2) / nu + 0.5 * (lgamma(1 / nu) - lgamma(3 / nu))
      lam <- exp(log_lam)
      cc <- log(nu) - log_lam - (1 + 1 / nu) * log(2) - lgamma(1 / nu)
      -sum(cc - 0.5 * log(hh) - 0.5 * (abs(ee) / (sqrt(hh) * lam))^nu)
    } else {
      cc <- lgamma((nu + 1) / 2) - lgamma(nu / 2) - 0.5 * log(pi * (nu - 2))
      -sum(cc - 0.5 * log(hh) - ((nu + 1) / 2) * log(1 + ee^2 / ((nu - 2) * hh)))
    }
  }
  init <- c(mean(x), 0.1, 0.08, 0.8, 0.1 * stats::var(x))
  if (dist == "ged" && is.null(shape)) init <- c(init, log(1.6))
  if (dist == "t" && is.null(shape)) init <- c(init, log(6))
  opt <- stats::nlminb(init, nll, control = list(rel.tol = 1e-13, x.tol = 1e-13, eval.max = 5000, iter.max = 2000))
  pr <- opt$par
  nu <- if (dist == "normal") NA_real_ else if (!is.null(shape)) shape else if (dist == "ged") exp(pr[6]) else 2 + exp(pr[6])
  em <- eval_mod(pr[1], pr[2], pr[3], pr[4], pr[5], nu)
  z <- if (dist == "normal") {
    stats::qnorm(p / 100)
  } else if (dist == "ged") {
    oracle_qged_std(p / 100, nu)
  } else {
    stats::qt(p / 100, df = nu) * sqrt((nu - 2) / nu)
  }
  list(
    ll = -opt$objective,
    par = pr,
    shape = nu,
    h = em$h[1:T_n],
    hist = mean(em$yhat[1:T_n] + z * sqrt(em$h[1:T_n])),
    onestep = em$yhat[T_n + 1] + z * sqrt(em$h[T_n + 1])
  )
}

oracle_archlm <- function(resid, lag) {
  e2 <- resid^2
  ne <- length(e2)
  Xl <- sapply(seq_len(lag), function(k) e2[(lag + 1 - k):(ne - k)])
  yl <- e2[(lag + 1):ne]
  r2 <- summary(stats::lm(yl ~ Xl))$r.squared
  chi2 <- length(yl) * r2
  list(chi2 = chi2, df = lag, p = stats::pchisq(chi2, lag, lower.tail = FALSE))
}
