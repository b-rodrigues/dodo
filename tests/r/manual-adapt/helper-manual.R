# Shared helpers for Adaptive Designs: Group Sequential Trials manual tests.
#
# Tests in this directory are intentionally independent from the main oracle
# suite in tests/r/testthat/: they encode the examples printed in the Stata 19
# Adaptive Designs Reference Manual and are expected to fail while Dodo lacks
# the gs commands or disagrees with the manual. Nothing here should be weakened
# to make Dodo pass.

suppressPackageStartupMessages({
  library(testthat)
  library(rhea)
})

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

# Assert that at least one output line matches a regular expression. Includes
# the full Dodo output in the failure message to keep diagnosis straightforward.
expect_manual_output_match <- function(res, pattern) {
  expect_true(
    any(grepl(pattern, res$lines, perl = TRUE)),
    info = paste(
      "Dodo output did not match manual pattern:", pattern,
      "\n--- Dodo output ---\n", res$output
    )
  )
}

# Assert that the combined multi-line stdout matches a regular expression
# (useful for wrapped footnotes whose line-break column is incidental).
expect_manual_text_match <- function(res, pattern) {
  expect_true(
    grepl(pattern, res$output, perl = TRUE),
    info = paste(
      "Dodo output text did not match manual pattern:", pattern,
      "\n--- Dodo output ---\n", res$output
    )
  )
}

expect_manual_output_no_match <- function(res, pattern) {
  expect_false(
    any(grepl(pattern, res$lines, perl = TRUE)),
    info = paste(
      "Dodo output unexpectedly matched manual pattern:", pattern,
      "\n--- Dodo output ---\n", res$output
    )
  )
}

# Build an anchored regex matching one row of a Stata 19 `gsbounds` or
# `gsdesign` boundary / sample-size table.
#
# Conventions encoded by Stata 19's table formatter:
#   - Unattainable early classical futility bounds (stop = 2) print `.  .  .`
#     in the futility columns.
#   - Unscheduled efficacy looks in futility-only designs (stop = 0) leave the
#     efficacy columns blank on looks 1..K-1 (no `.` tokens).
#   - Wide tables wrap `Look / N1 N2 N` (or `Look / N`) onto a second table at
#     the 79-column batch `linesize`.
#
# All PCRE metacharacters are escaped literally; thousands commas like "1,106"
# become optional (",?") so formatted or unformatted integers both match; the
# end of line is anchored with "\\s*$" so "5" cannot match "50" and "12" cannot
# match "120".
manual_gs_row_regex <- function(look, vals) {
  esc <- vapply(vals, function(v) {
    v <- gsub("([.\\\\|^$*+?()\\[\\]{}])", "\\\\\\1", v, perl = TRUE)
    v <- gsub("(?<=\\d),(?=\\d{3}\\b)", ",?", v, perl = TRUE)
    v
  }, character(1))
  paste0("^\\s*", look, "\\s+", paste(esc, collapse = "\\s+"), "\\s*$")
}

# Assert that at least one line matching `row_pattern` contains numeric tokens
# matching `expected` within absolute tolerance `tol` (or relative tolerance `rel_tol`).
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

# Assert that a graph-producing manual example actually wrote the expected
# exported graph file.
expect_manual_plot_saved <- function(res, filename) {
  path <- file.path(res$workdir, filename)
  expect_true(file.exists(path), info = paste("Expected graph not found:", path, "\n", res$output))
  if (file.exists(path)) {
    expect_gt(file.info(path)$size, 0)
  }
}

# Run a manual example in a fresh workdir. The gs commands use only their
# command arguments and options, so no datasets are needed.
# Workdir cleanup is registered on `cleanup_env` immediately after creation so
# temp directories are removed even if `rhea::run_dodo()` throws.
run_manual_example <- function(code, quiet = FALSE, allow_gui_noop = TRUE,
                               cleanup_env = parent.frame()) {
  if (identical(Sys.getenv("MANUAL_ADAPT_ORACLE_ONLY"), "1")) {
    testthat::skip("Skipping Dodo example test in oracle-only mode")
  }
  wd <- tempfile("dodo-manual-")
  dir.create(wd, recursive = TRUE)
  if (!is.null(cleanup_env)) {
    do.call(
      base::on.exit,
      list(bquote(unlink(.(wd), recursive = TRUE)), add = TRUE),
      envir = cleanup_env
    )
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

# ---------------------------------------------------------------------------
# Independent R oracle helpers for group sequential designs (base R only).
# ---------------------------------------------------------------------------

manual_gl_cache <- new.env(parent = emptyenv())

manual_gauss_legendre <- function(n = 64L) {
  key <- as.character(n)
  if (!is.null(manual_gl_cache[[key]])) {
    return(manual_gl_cache[[key]])
  }
  b <- seq_len(n - 1) / sqrt(4 * seq_len(n - 1)^2 - 1)
  J <- matrix(0, n, n)
  J[cbind(seq_len(n - 1), seq_len(n - 1) + 1)] <- b
  J[cbind(seq_len(n - 1) + 1, seq_len(n - 1))] <- b
  e <- eigen(J, symmetric = TRUE)
  out <- list(nodes = e$values, weights = 2 * (e$vectors[1, ])^2)
  manual_gl_cache[[key]] <- out
  out
}

manual_quad_grid <- function(a, b, n = 64L, center = 0) {
  # Clip infinite continuation limits around the stage mean so tails beyond
  # center +/- 12 have negligible probability under both H0 and Ha.
  if (!is.finite(a)) a <- center - 12
  if (!is.finite(b)) b <- center + 12
  if (b <= a) {
    return(list(x = numeric(), w = numeric()))
  }
  gl <- manual_gauss_legendre(n)
  mid <- (a + b) / 2
  half <- (b - a) / 2
  list(x = mid + half * gl$nodes, w = half * gl$weights)
}

# Recursive integration of the group sequential sub-density with independent
# increments. E[Z_k] = mu * sqrt(t_k); mu = 0 under H0 and mu = sqrt(M) under
# Ha, where M is the maximum information. The continuation region is the
# efficacy continuation interval intersected with the complement of the
# futility acceptance interval; futility stopping is ignored when
# `ignore_futility = TRUE` (needed for nonbinding alpha). Returns the
# stagewise efficacy and futility probabilities and their totals.
manual_gs_probs <- function(t, eff_lo, eff_hi,
                            fut_lo = rep(NA_real_, length(t)),
                            fut_hi = rep(NA_real_, length(t)),
                            mu = 0, ignore_futility = FALSE, n = 64L) {
  K <- length(t)
  ceff <- numeric(K)
  cfut <- numeric(K)
  prev <- NULL
  for (k in seq_len(K)) {
    e_lo <- eff_lo[k]
    e_hi <- eff_hi[k]
    has_fut <- !ignore_futility && !is.na(fut_lo[k]) && !is.na(fut_hi[k])
    if (has_fut) {
      # Clamp futility acceptance interval to [e_lo, e_hi] so cfut cannot
      # double-count ceff if intervals overlap.
      f_lo <- max(e_lo, min(e_hi, fut_lo[k]))
      f_hi <- max(e_lo, min(e_hi, fut_hi[k]))
      if (f_hi <= f_lo) has_fut <- FALSE
    }
    mk <- mu * sqrt(t[k])
    if (k == 1L) {
      ceff[k] <- pnorm(e_lo, mk, 1) + pnorm(e_hi, mk, 1, lower.tail = FALSE)
      cfut[k] <- if (!has_fut) 0 else pnorm(f_hi, mk, 1) - pnorm(f_lo, mk, 1)
      cont_ints <- if (!has_fut) {
        list(c(e_lo, e_hi))
      } else {
        list(c(e_lo, f_lo), c(f_hi, e_hi))
      }
      xs <- numeric()
      ws <- numeric()
      for (int in cont_ints) {
        if (int[2] > int[1]) {
          g <- manual_quad_grid(int[1], int[2], n, center = mk)
          xs <- c(xs, g$x)
          ws <- c(ws, g$w)
        }
      }
      h <- dnorm(xs, mk, 1) * ws
      prev <- list(x = xs, h = h, w = ws)
    } else {
      if (length(prev$x) == 0L) {
        ceff[k] <- 0
        cfut[k] <- 0
        next
      }
      c_fac <- sqrt(t[k - 1] / t[k])
      s <- sqrt(1 - t[k - 1] / t[k])
      cond_m <- c_fac * prev$x + mu * (t[k] - t[k - 1]) / sqrt(t[k])
      eff_p <- pnorm(e_lo, cond_m, s) + pnorm(e_hi, cond_m, s, lower.tail = FALSE)
      fut_p <- if (!has_fut) 0 else pnorm(f_hi, cond_m, s) - pnorm(f_lo, cond_m, s)
      ceff[k] <- sum(prev$h * eff_p)
      cfut[k] <- sum(prev$h * fut_p)
      cont_ints <- if (!has_fut) {
        list(c(e_lo, e_hi))
      } else {
        list(c(e_lo, f_lo), c(f_hi, e_hi))
      }
      zs <- numeric()
      ws <- numeric()
      for (int in cont_ints) {
        if (int[2] > int[1]) {
          g <- manual_quad_grid(int[1], int[2], n, center = mk)
          zs <- c(zs, g$x)
          ws <- c(ws, g$w)
        }
      }
      if (length(zs) > 0L) {
        P <- dnorm(outer(zs, cond_m, "-"), 0, s)
        hz <- as.vector(P %*% prev$h) * ws
      } else {
        hz <- numeric()
      }
      prev <- list(x = zs, h = hz, w = ws)
    }
  }
  list(eff = ceff, fut = cfut, total_eff = sum(ceff), total_fut = sum(cfut))
}

# Classical Wang-Tsiatis futility bound magnitude from the manual's formula:
# f_k = C * t_k^(Delta_f - 1/2) + sqrt(M) * (t_k^(1/2) - t_k^(Delta_f - 1/2)).
manual_classical_futility <- function(t, C, M, delta_f) {
  C * t^(delta_f - 0.5) + sqrt(M) * (sqrt(t) - t^(delta_f - 0.5))
}

# Full classical Wang-Tsiatis design solver for efficacy-only, nonbinding
# futility, and binding futility boundaries. Solves (C, M) directly from
# (alpha, power) without any hardcoded information ratios.
manual_classical_design <- function(t, delta_e, delta_f = NULL, alpha, power,
                                    two_sided = TRUE, binding = FALSE, n = 64L) {
  K <- length(t)
  F <- (qnorm(if (two_sided) 1 - alpha / 2 else 1 - alpha) + qnorm(power))^2
  eval_pair <- function(C, M, mu, ignore_fut) {
    e <- C * t^(delta_e - 0.5)
    eff_lo <- if (two_sided) -e else rep(-Inf, K)
    eff_hi <- e
    if (is.null(delta_f) || ignore_fut) {
      manual_gs_probs(t, eff_lo, eff_hi, mu = mu, ignore_futility = TRUE, n = n)
    } else {
      f <- manual_classical_futility(t, C, M, delta_f)
      if (two_sided) {
        f_lo <- ifelse(f > 0, -f, NA_real_)
        f_hi <- ifelse(f > 0, f, NA_real_)
      } else {
        f_lo <- rep(-Inf, K)
        f_hi <- f
      }
      manual_gs_probs(t, eff_lo, eff_hi, f_lo, f_hi,
                      mu = mu, ignore_futility = FALSE, n = n)
    }
  }
  if (is.null(delta_f) || !binding) {
    C <- uniroot(function(C) eval_pair(C, F, 0, TRUE)$total_eff - alpha,
                 c(0.5, 10), tol = 1e-10)$root
    M <- uniroot(function(M) eval_pair(C, M, sqrt(M), is.null(delta_f))$total_eff - power,
                 c(F * 0.8, F * 4), tol = 1e-9)$root
  } else {
    solve_C <- function(M) {
      uniroot(function(C) eval_pair(C, M, 0, FALSE)$total_eff - alpha,
              c(0.5, 10), tol = 1e-9)$root
    }
    M <- uniroot(function(M) {
      C <- solve_C(M)
      eval_pair(C, M, sqrt(M), FALSE)$total_eff - power
    }, c(F * 0.8, F * 4), tol = 1e-8)$root
    C <- solve_C(M)
  }
  e <- C * t^(delta_e - 0.5)
  f <- if (is.null(delta_f)) NULL else manual_classical_futility(t, C, M, delta_f)
  list(C = C, eff = e, fut = f, bounds = e, F = F, M = M, info_ratio = M / F)
}

# Classical Wang-Tsiatis efficacy bounds (convenience wrapper).
manual_classical_efficacy <- function(t, delta, alpha, power, two_sided = TRUE, n = 64L) {
  manual_classical_design(t, delta_e = delta, delta_f = NULL,
                          alpha = alpha, power = power,
                          two_sided = two_sided, binding = FALSE, n = n)
}

# Cumulative error-spending function for the error-spending boundaries.
manual_alpha_spent <- function(kind, t, alpha, two_sided, rho = NULL, gamma = NULL) {
  if (kind == "obfleming") {
    if (two_sided) {
      pmin(4 - 4 * pnorm(qnorm(1 - alpha / 4) / sqrt(t)), alpha)
    } else {
      pmin(2 - 2 * pnorm(qnorm(1 - alpha / 2) / sqrt(t)), alpha)
    }
  } else if (kind == "pocock") {
    pmin(alpha * log(1 + (exp(1) - 1) * t), alpha)
  } else if (kind == "kdemets") {
    pmin(alpha * t^rho, alpha)
  } else if (kind == "hsdecani") {
    if (gamma != 0) {
      alpha * (1 - exp(-gamma * t)) / (1 - exp(-gamma))
    } else {
      alpha * t
    }
  } else {
    stop("Unknown spending function: ", kind)
  }
}

manual_z_pvalue <- function(z, direction = c("two-sided", "upper", "lower")) {
  direction <- match.arg(direction)
  if (direction == "two-sided") {
    2 * pnorm(-abs(z))
  } else if (direction == "upper") {
    pnorm(z, lower.tail = FALSE)
  } else {
    pnorm(z)
  }
}

# Full error-spending design solver for efficacy-only, futility-only, and
# combined efficacy + (binding or nonbinding) futility boundaries.
manual_es_design <- function(t, eff_kind = NULL, fut_kind = NULL, alpha, power,
                             two_sided = TRUE, binding = FALSE,
                             eff_rho = NULL, eff_gamma = NULL,
                             fut_rho = NULL, fut_gamma = NULL, n = 64L) {
  K <- length(t)
  F <- (qnorm(if (two_sided) 1 - alpha / 2 else 1 - alpha) + qnorm(power))^2
  aspent <- if (!is.null(eff_kind)) {
    manual_alpha_spent(eff_kind, t, alpha, two_sided, rho = eff_rho, gamma = eff_gamma)
  } else {
    c(rep(0, K - 1), alpha)
  }
  bspent <- if (!is.null(fut_kind)) {
    manual_alpha_spent(fut_kind, t, 1 - power, two_sided = FALSE,
                       rho = fut_rho, gamma = fut_gamma)
  } else {
    NULL
  }

  solve_for_M <- function(M) {
    e <- rep(Inf, K)
    if (is.null(eff_kind) && !binding) {
      e[K] <- qnorm(if (two_sided) 1 - alpha / 2 else 1 - alpha)
    }
    f <- rep(NA_real_, K)
    f_lo <- rep(NA_real_, K)
    f_hi <- rep(NA_real_, K)
    for (k in seq_len(K)) {
      if (!is.null(eff_kind) || (binding && k == K)) {
        target_a <- aspent[k]
        fn_e <- function(crit) {
          ek <- e[1:k]
          ek[k] <- crit
          elo <- if (two_sided) -ek else rep(-Inf, k)
          manual_gs_probs(t[1:k], elo, ek, f_lo[1:k], f_hi[1:k],
                          mu = 0, ignore_futility = !binding, n = n)$total_eff - target_a
        }
        lo_e <- if (two_sided) 0.05 else -8
        if (fn_e(lo_e) <= 0) {
          e[k] <- lo_e
        } else {
          e[k] <- uniroot(fn_e, c(lo_e, 12), tol = 1e-9)$root
        }
      }
      if (!is.null(fut_kind)) {
        if (k < K) {
          target_b <- bspent[k]
          fn_f <- function(crit) {
            fl <- f_lo[1:k]
            fh <- f_hi[1:k]
            if (two_sided) {
              fl[k] <- if (crit > 0) -crit else NA_real_
              fh[k] <- if (crit > 0) crit else NA_real_
            } else {
              fl[k] <- -Inf
              fh[k] <- crit
            }
            elo <- if (two_sided) -e[1:k] else rep(-Inf, k)
            manual_gs_probs(t[1:k], elo, e[1:k], fl, fh,
                            mu = sqrt(M), ignore_futility = FALSE, n = n)$total_fut - target_b
          }
          lo_b <- if (two_sided) 0 else -12
          hi_b <- min(e[k], 12)
          if (fn_f(lo_b) >= 0) {
            f[k] <- NA_real_
          } else if (fn_f(hi_b) <= 0) {
            f[k] <- hi_b
            if (two_sided) {
              f_lo[k] <- -f[k]
              f_hi[k] <- f[k]
            } else {
              f_lo[k] <- -Inf
              f_hi[k] <- f[k]
            }
          } else {
            f[k] <- uniroot(fn_f, c(lo_b, hi_b), tol = 1e-9)$root
            if (two_sided) {
              f_lo[k] <- -f[k]
              f_hi[k] <- f[k]
            } else {
              f_lo[k] <- -Inf
              f_hi[k] <- f[k]
            }
          }
        } else {
          f[k] <- e[k]
          if (two_sided) {
            f_lo[k] <- -f[k]
            f_hi[k] <- f[k]
          } else {
            f_lo[k] <- -Inf
            f_hi[k] <- f[k]
          }
        }
      }
    }
    elo <- if (two_sided) -e else rep(-Inf, K)
    p <- manual_gs_probs(t, elo, e, f_lo, f_hi,
                         mu = sqrt(M), ignore_futility = is.null(fut_kind), n = n)
    list(eff = e, fut = f, probs = p)
  }

  M <- uniroot(function(M) solve_for_M(M)$probs$total_eff - power,
               c(F * 0.8, F * 4), tol = 1e-8)$root
  sol <- solve_for_M(M)
  list(eff = sol$eff, fut = sol$fut, bounds = sol$eff,
       F = F, M = M, info_ratio = M / F,
       aspent = aspent, bspent = bspent)
}

# Error-spending efficacy boundaries (convenience wrapper).
manual_es_efficacy <- function(t, kind, alpha, power, two_sided = TRUE,
                               rho = NULL, gamma = NULL, n = 64L) {
  manual_es_design(t, eff_kind = kind, fut_kind = NULL,
                   alpha = alpha, power = power,
                   two_sided = two_sided, binding = FALSE,
                   eff_rho = rho, eff_gamma = gamma, n = n)
}

# Expected sample size or events given actual (e.g., rounded) stage sizes and
# stagewise efficacy and futility stopping probabilities.
manual_expected_sample_size <- function(sizes, eff_prob, fut_prob = rep(0, length(sizes))) {
  K <- length(sizes)
  stop_prob <- eff_prob + fut_prob
  stop_prob[K] <- 1 - sum(stop_prob[-K])
  sum(sizes * stop_prob)
}

# Expected information (events or sample units) for an efficacy-only design,
# given stagewise efficacy-crossing probabilities and maximum information M.
manual_expected_info <- function(t, eff_prob, M) {
  manual_expected_sample_size(M * t, eff_prob)
}
