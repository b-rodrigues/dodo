# Shared helpers for Finite Mixture Models Reference Manual example tests.
#
# Tests in this directory are intentionally independent from the main oracle
# suite in tests/r/testthat/: they encode the examples printed in the Stata 19
# Finite Mixture Models Reference Manual ([FMM]) and are expected to fail while
# Dodo lacks a command or disagrees with the manual. Nothing here should be
# weakened to make Dodo pass.
#
# For component entries whose manual PDFs contain only syntax/quick starts with
# no printed numeric output, expected values are computed by verified R oracles
# (pscl::zeroinfl and fmm_r_mle(), which uses exact Stata gsem/fmm likelihoods
# with scaled covariates, nlminb, and numDeriv::hessian). Both have been
# verified against the worked Stata 19 manual examples (stamp, mus03sub,
# gsem_mixture, fish2, lenses).

suppressPackageStartupMessages({
  library(rhea)
  library(numDeriv)
})

if (!nzchar(Sys.getenv("DODO_NO_PROFILE"))) {
  Sys.setenv(DODO_NO_PROFILE = "1")
}

# Extract the value of a `display "TAG=value"` line emitted by Dodo.
manual_tag <- function(res, tag) {
  lines <- grep(paste0("^", tag, "="), res$lines, value = TRUE)
  if (length(lines) == 0L) {
    return(NA_character_)
  }
  trimws(sub(paste0("^", tag, "="), "", lines[[length(lines)]]))
}

manual_num <- function(res, tag) {
  suppressWarnings(as.numeric(manual_tag(res, tag)))
}

# Return a copy of `res` whose output is limited to the lines between the
# unique start marker (exclusive) and optional end marker (exclusive).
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
    ends <- ends[ends >= from]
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

expect_manual_num_approx <- function(res, tag, expected, tol, label = tag) {
  got <- manual_num(res, tag)
  expect_true(
    is.finite(got) && abs(got - expected) <= tol,
    info = sprintf(
      "%s mismatch: got %s, expected %s (absolute tolerance %s)\n--- Dodo output ---\n%s",
      label, format(got), format(expected), format(tol), res$output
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

expect_manual_plots_distinct <- function(res, filenames) {
  paths <- file.path(res$workdir, filenames)
  if (!all(file.exists(paths))) return(invisible(NULL))
  contents <- vapply(paths, function(p) paste(readLines(p, warn = FALSE), collapse = "\n"), character(1))
  expect_equal(length(unique(contents)), length(filenames),
               info = paste("Expected distinct exported graphs for:", paste(filenames, collapse = ", ")))
}

manual_data_path <- function(name) {
  file_name <- if (grepl("\\.dta$", name)) name else paste0(name, ".dta")
  data_dir <- file.path(rhea::repo_root(), "tests", "r", "manual-fmm", "data")
  path <- file.path(data_dir, file_name)
  if (!file.exists(path)) {
    dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
    url <- paste0("https://www.stata-press.com/data/r19/", file_name)
    tmp <- tempfile(pattern = "manual-dataset-", tmpdir = data_dir, fileext = ".dta")
    old_timeout <- getOption("timeout")
    options(timeout = max(old_timeout, 120))
    on.exit(options(timeout = old_timeout), add = TRUE)
    err <- NULL
    ok <- tryCatch(
      {
        utils::download.file(url, destfile = tmp, mode = "wb", quiet = TRUE)
        TRUE
      },
      error = function(e) {
        err <<- conditionMessage(e)
        FALSE
      },
      warning = function(w) {
        err <<- conditionMessage(w)
        FALSE
      }
    )
    if (!ok || !file.exists(tmp) || file.info(tmp)$size == 0) {
      unlink(tmp)
      stop(
        "Failed to download manual example dataset ", file_name, " from ", url,
        if (!is.null(err)) paste0(": ", err) else "",
        call. = FALSE
      )
    }
    if (!file.rename(tmp, path)) {
      unlink(tmp)
      stop("Could not move downloaded dataset into ", path, call. = FALSE)
    }
  }
  path
}

run_manual_example <- function(code, data = character(), dta_files = list(), quiet = FALSE) {
  wd <- tempfile("dodo-manual-fmm-")
  dir.create(wd, recursive = TRUE)
  ok <- FALSE
  on.exit(if (!ok) unlink(wd, recursive = TRUE), add = TRUE)
  for (name in data) {
    src <- manual_data_path(name)
    file.copy(src, file.path(wd, basename(src)), overwrite = TRUE)
  }
  for (nm in names(dta_files)) {
    haven::write_dta(dta_files[[nm]], file.path(wd, nm))
  }
  script_path <- file.path(wd, "test.do")
  writeLines(code, script_path)
  res <- rhea::run_dodo(
    script = script_path,
    workdir = wd,
    quiet = quiet,
    extra_args = "--allow-gui-noop"
  )
  res$workdir <- wd
  ok <- TRUE
  res
}

# ---- Verified R exact-MLE oracle helpers ----

fmm_invlogit <- function(x) {
  ifelse(x >= 0, 1 / (1 + exp(-x)), exp(x) / (1 + exp(x)))
}

fmm_logsumexp <- function(mat) {
  if (is.null(dim(mat))) {
    mx <- max(mat)
    return(mx + log(sum(exp(mat - mx))))
  }
  mx <- apply(mat, 1, max)
  mx + log(rowSums(exp(mat - mx)))
}

fmm_inv_link <- function(eta, link) {
  switch(link,
    identity = eta,
    log = exp(pmin(pmax(eta, -50), 50)),
    logit = fmm_invlogit(eta),
    probit = pnorm(eta),
    cloglog = -expm1(-exp(pmin(pmax(eta, -50), 30))),
    stop("Unsupported link: ", link, call. = FALSE)
  )
}

fmm_log_inv_link <- function(eta, link) {
  switch(link,
    logit = ifelse(eta >= 0, -log1p(exp(-eta)), eta - log1p(exp(eta))),
    probit = pnorm(eta, log.p = TRUE),
    cloglog = log(pmax(-expm1(-exp(pmin(pmax(eta, -50), 30))), 1e-300)),
    stop("Unsupported binary link: ", link, call. = FALSE)
  )
}

fmm_log_1m_inv_link <- function(eta, link) {
  switch(link,
    logit = ifelse(eta >= 0, -eta - log1p(exp(-eta)), -log1p(exp(eta))),
    probit = pnorm(-eta, log.p = TRUE),
    cloglog = -exp(pmin(pmax(eta, -50), 30)),
    stop("Unsupported binary link: ", link, call. = FALSE)
  )
}

# Log-density for a single observation vector under one Stata gsem/fmm component.
# `spec` is a list with `family`, `link` (optional), `y`, `y2` (optional for intreg),
# `ll`/`ul` (optional for tobit/truncreg/tpoisson), `offset` (optional), `trials` (optional),
# `d` (failure indicator for streg), `t0` (entry time for streg), `aft` (bool for streg),
# `disp` ("mean" or "constant" for nbreg), `cats` (ordered/multinomial levels),
# `base_out` (for mlogit), `pm_val` (for pointmass).
fmm_comp_logpdf <- function(spec, eta, aux) {
  n <- length(eta)
  off <- if (!is.null(spec$offset)) spec$offset else rep(0, n)
  z <- eta + off
  y <- spec$y
  switch(spec$family,
    gaussian = {
      s <- exp(aux[1])
      mu <- if (identical(spec$link, "log")) exp(pmin(pmax(z, -50), 50)) else z
      dnorm(y, mean = mu, sd = s, log = TRUE)
    },
    bernoulli = {
      yb <- as.numeric(y != 0)
      lp <- fmm_log_inv_link(z, spec$link %||% "logit")
      lq <- fmm_log_1m_inv_link(z, spec$link %||% "logit")
      yb * lp + (1 - yb) * lq
    },
    binomial = {
      k <- spec$trials
      lk <- spec$link %||% "logit"
      lp <- fmm_log_inv_link(z, lk)
      lq <- fmm_log_1m_inv_link(z, lk)
      lgamma(k + 1) - lgamma(y + 1) - lgamma(k - y + 1) + y * lp + (k - y) * lq
    },
    beta = {
      mu <- pmin(pmax(fmm_inv_link(z, spec$link %||% "logit"), 1e-12), 1 - 1e-12)
      s <- exp(aux[1])
      a <- mu * s
      b <- (1 - mu) * s
      lgamma(s) - lgamma(a) - lgamma(b) + (a - 1) * log(y) + (b - 1) * log(1 - y)
    },
    poisson = {
      mu <- exp(pmin(pmax(z, -50), 50))
      dpois(y, lambda = mu, log = TRUE)
    },
    nbinomial = {
      mu <- exp(pmin(pmax(z, -50), 50))
      if (identical(spec$disp, "constant")) {
        delta <- exp(aux[1])
        m <- mu / delta
        p <- 1 / (1 + delta)
      } else {
        alpha <- exp(aux[1])
        m <- 1 / alpha
        p <- 1 / (1 + alpha * mu)
      }
      lgamma(y + m) - lgamma(y + 1) - lgamma(m) + m * log(p) + y * log(1 - p)
    },
    tpoisson = {
      mu <- exp(pmin(pmax(z, -50), 50))
      L <- spec$ll
      trunc_prob <- ppois(L, lambda = mu, lower.tail = FALSE)
      dpois(y, lambda = mu, log = TRUE) - log(pmax(trunc_prob, 1e-300))
    },
    tobit = {
      s <- exp(aux[1])
      ll_v <- spec$ll
      ul_v <- spec$ul
      out <- dnorm(y, mean = z, sd = s, log = TRUE)
      if (!is.null(ll_v)) {
        is_l <- is.finite(ll_v) & (y <= ll_v)
        out[is_l] <- pnorm((ll_v[is_l] - z[is_l]) / s, log.p = TRUE)
      }
      if (!is.null(ul_v)) {
        is_u <- is.finite(ul_v) & (y >= ul_v)
        out[is_u] <- pnorm((z[is_u] - ul_v[is_u]) / s, log.p = TRUE)
      }
      out
    },
    intreg = {
      s <- exp(aux[1])
      yl <- spec$y
      yu <- spec$y2
      out <- numeric(n)
      for (i in seq_len(n)) {
        a <- yl[i]; b <- yu[i]
        if (is.finite(a) && is.finite(b) && a == b) {
          out[i] <- dnorm(a, z[i], s, log = TRUE)
        } else if (!is.finite(a) && is.finite(b)) {
          out[i] <- pnorm((b - z[i]) / s, log.p = TRUE)
        } else if (is.finite(a) && !is.finite(b)) {
          out[i] <- pnorm((z[i] - a) / s, log.p = TRUE)
        } else {
          za <- (a - z[i]) / s; zb <- (b - z[i]) / s
          if (za > 0 && zb > 0) {
            out[i] <- log(pmax(pnorm(-za) - pnorm(-zb), 1e-300))
          } else {
            out[i] <- log(pmax(pnorm(zb) - pnorm(za), 1e-300))
          }
        }
      }
      out
    },
    truncreg = {
      s <- exp(aux[1])
      ll_v <- spec$ll
      ul_v <- spec$ul
      lo <- if (is.null(ll_v)) rep(0, n) else ifelse(is.finite(ll_v), pnorm((ll_v - z) / s), 0)
      hi <- if (is.null(ul_v)) rep(1, n) else ifelse(is.finite(ul_v), pnorm((ul_v - z) / s), 1)
      dnorm(y, mean = z, sd = s, log = TRUE) - log(pmax(hi - lo, 1e-300))
    },
    ologit = {
      k <- length(spec$cats)
      cuts <- c(-Inf, cumsum(c(aux[1], if (k > 2) exp(aux[2:(k - 1)]) else numeric())), Inf)
      idx <- match(y, spec$cats)
      p_hi <- plogis(cuts[idx + 1] - z)
      p_lo <- plogis(cuts[idx] - z)
      log(pmax(p_hi - p_lo, 1e-300))
    },
    oprobit = {
      k <- length(spec$cats)
      cuts <- c(-Inf, cumsum(c(aux[1], if (k > 2) exp(aux[2:(k - 1)]) else numeric())), Inf)
      idx <- match(y, spec$cats)
      p_hi <- pnorm(cuts[idx + 1] - z)
      p_lo <- pnorm(cuts[idx] - z)
      log(pmax(p_hi - p_lo, 1e-300))
    },
    exponential = {
      d <- if (!is.null(spec$d)) spec$d else rep(1, n)
      t0 <- if (!is.null(spec$t0)) spec$t0 else rep(0, n)
      lam <- if (isTRUE(spec$aft)) exp(-z) else exp(z)
      d * (log(lam) - lam * y) + (1 - d) * (-lam * y) - (-lam * t0)
    },
    weibull = {
      s <- exp(aux[1])
      d <- if (!is.null(spec$d)) spec$d else rep(1, n)
      t0 <- if (!is.null(spec$t0)) spec$t0 else rep(0, n)
      lam <- if (isTRUE(spec$aft)) exp(-s * z) else exp(z)
      log_s_y <- -lam * (y^s)
      log_f_y <- log(lam) + log(s) + (s - 1) * log(y) + log_s_y
      log_s_t0 <- ifelse(t0 > 0, -lam * (t0^s), 0)
      d * log_f_y + (1 - d) * log_s_y - log_s_t0
    },
    gamma = {
      s <- exp(aux[1])
      shape <- 1 / (s * s)
      scale <- exp(z) * s * s
      d <- if (!is.null(spec$d)) spec$d else rep(1, n)
      t0 <- if (!is.null(spec$t0)) spec$t0 else rep(0, n)
      log_f_y <- dgamma(y, shape = shape, scale = scale, log = TRUE)
      log_s_y <- pgamma(y, shape = shape, scale = scale, lower.tail = FALSE, log.p = TRUE)
      log_s_t0 <- ifelse(t0 > 0, pgamma(t0, shape = shape, scale = scale, lower.tail = FALSE, log.p = TRUE), 0)
      d * log_f_y + (1 - d) * log_s_y - log_s_t0
    },
    loglogistic = {
      s <- exp(aux[1])
      d <- if (!is.null(spec$d)) spec$d else rep(1, n)
      t0 <- if (!is.null(spec$t0)) spec$t0 else rep(0, n)
      w <- (log(y) - z) / s
      log_s_y <- -log1p(exp(pmin(w, 500))) - pmax(w - 500, 0)
      log_f_y <- w - log(s) - log(y) + 2 * log_s_y
      log_s_t0 <- ifelse(t0 > 0, {
        w0 <- (log(t0) - z) / s
        -log1p(exp(pmin(w0, 500))) - pmax(w0 - 500, 0)
      }, 0)
      d * log_f_y + (1 - d) * log_s_y - log_s_t0
    },
    lognormal = {
      s <- exp(aux[1])
      d <- if (!is.null(spec$d)) spec$d else rep(1, n)
      t0 <- if (!is.null(spec$t0)) spec$t0 else rep(0, n)
      w <- (log(y) - z) / s
      log_f_y <- dnorm(w, log = TRUE) - log(s) - log(y)
      log_s_y <- pnorm(-w, log.p = TRUE)
      log_s_t0 <- ifelse(t0 > 0, pnorm(-(log(t0) - z) / s, log.p = TRUE), 0)
      d * log_f_y + (1 - d) * log_s_y - log_s_t0
    },
    pointmass = {
      v <- spec$pm_val %||% 0
      ifelse(abs(y - v) < 1e-12, 0, -Inf)
    },
    stop("Unsupported family: ", spec$family, call. = FALSE)
  )
}

`%||%` <- function(a, b) if (is.null(a)) b else a

# Generic exact-MLE oracle for standard/hybrid FMM models using nlminb + numDeriv.
# `specs` is a list of C component specs (each having `X` plus family fields).
# `Z` is the latent-class design matrix (or NULL for intercept-only).
# `lcbase` is the base class index (1..C).
fmm_r_mle <- function(specs, Z = NULL, lcbase = 1L, starts = NULL, weights = NULL, tol = 1e-13) {
  C <- length(specs)
  n <- nrow(specs[[1]]$X)
  if (is.null(Z)) Z <- matrix(1, nrow = n, ncol = 1)
  if (is.null(weights)) weights <- rep(1, n)
  kz <- ncol(Z)
  non_base <- setdiff(seq_len(C), lcbase)
  aux_len <- function(sp) {
    switch(sp$family,
      gaussian = 1L, beta = 1L, nbinomial = 1L, tobit = 1L, intreg = 1L,
      truncreg = 1L, weibull = 1L, gamma = 1L, loglogistic = 1L, lognormal = 1L,
      ologit = length(sp$cats) - 1L, oprobit = length(sp$cats) - 1L,
      0L
    )
  }
  layout <- list()
  pos <- 1L
  g_idx <- list()
  for (c in non_base) {
    g_idx[[as.character(c)]] <- pos:(pos + kz - 1L)
    pos <- pos + kz
  }
  for (c in seq_len(C)) {
    sp <- specs[[c]]
    if (sp$family == "pointmass") {
      layout[[c]] <- list(b = integer(0), aux = integer(0))
    } else {
      kb <- ncol(sp$X)
      bi <- if (kb > 0) pos:(pos + kb - 1L) else integer(0)
      pos <- pos + kb
      na <- aux_len(sp)
      ai <- if (na > 0) pos:(pos + na - 1L) else integer(0)
      pos <- pos + na
      layout[[c]] <- list(b = bi, aux = ai)
    }
  }
  nll <- function(par) {
    gmat <- matrix(0, nrow = n, ncol = C)
    for (c in non_base) gmat[, c] <- as.vector(Z %*% par[g_idx[[as.character(c)]]])
    lpi <- gmat - fmm_logsumexp(gmat)
    ll_mat <- matrix(0, nrow = n, ncol = C)
    for (c in seq_len(C)) {
      sp <- specs[[c]]
      ly <- layout[[c]]
      eta <- if (length(ly$b) > 0) as.vector(sp$X %*% par[ly$b]) else rep(0, n)
      aux <- if (length(ly$aux) > 0) par[ly$aux] else numeric(0)
      ll_mat[, c] <- lpi[, c] + fmm_comp_logpdf(sp, eta, aux)
    }
    val <- -sum(weights * fmm_logsumexp(ll_mat))
    if (!is.finite(val)) 1e30 else val
  }
  if (is.null(starts)) starts <- list(rep(0, pos - 1L))
  best <- list(objective = Inf, par = starts[[1]])
  for (s0 in starts) {
    opt <- tryCatch(
      nlminb(s0, nll, control = list(rel.tol = tol, eval.max = 5000, iter.max = 2000)),
      error = function(e) NULL
    )
    if (!is.null(opt) && is.finite(opt$objective) && opt$objective < best$objective) {
      best <- opt
    }
  }
  H <- numDeriv::hessian(nll, best$par)
  V <- tryCatch(solve(H), error = function(e) MASS::ginv(H))
  list(ll = -best$objective, par = best$par, V = V, se = sqrt(pmax(diag(V), 0)),
       g_idx = g_idx, layout = layout, convergence = best$convergence)
}

# Extract sorted class-mean or class-intercept key for permutation-invariant checks
fmm_expect_ll_match <- function(res, expected_ll, tol = 1e-3, label = "fmm ll") {
  expect_manual_output_match(res, "Finite mixture model")
  expect_manual_row_approx(res, "^\\s*Log likelihood\\s*=", expected_ll, tol = tol, label = label)
}

# Helper to verify Dodo emitted a coefficient matching an expected value across
# any class (used when symmetric class labels may permute).
expect_manual_any_class_coef <- function(res, coef_pattern, expected_values, tol = 1e-3, label = coef_pattern) {
  hits <- grep(coef_pattern, res$lines, value = TRUE, perl = TRUE)
  expect_true(length(hits) >= length(expected_values),
              info = paste("Too few matches for", label, ":\n", res$output))
  num_re <- "-?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+-]?\\d+)?"
  got <- vapply(hits, function(ln) {
    rhs <- sub(coef_pattern, "", ln, perl = TRUE)
    m <- gregexpr(num_re, rhs, perl = TRUE)
    vals <- as.numeric(regmatches(rhs, m)[[1]])
    if (length(vals) >= 1L) vals[1L] else NA_real_
  }, numeric(1))
  got <- sort(got[is.finite(got)])
  exp_s <- sort(expected_values)
  expect_true(length(got) == length(exp_s) && all(abs(got - exp_s) <= tol),
              info = sprintf("%s mismatch: got [%s], expected [%s] (tol=%s)\n--- Dodo output ---\n%s",
                             label, paste(format(got, digits = 8), collapse = ", "),
                             paste(format(exp_s, digits = 8), collapse = ", "),
                             format(tol), res$output))
}
