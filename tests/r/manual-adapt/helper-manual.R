# Shared helpers for Adaptive Designs: Group Sequential Trials manual tests.
#
# Tests in this directory are intentionally independent from the main oracle
# suite in tests/r/testthat/: they encode the examples printed in the Stata 19
# Adaptive Designs Reference Manual and are expected to fail while Dodo lacks
# the gs commands or disagrees with the manual. Nothing here should be weakened
# to make Dodo pass.

suppressPackageStartupMessages(library(rhea))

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

expect_manual_output_no_match <- function(res, pattern) {
  expect_false(
    any(grepl(pattern, res$lines, perl = TRUE)),
    info = paste(
      "Dodo output unexpectedly matched manual pattern:", pattern,
      "\n--- Dodo output ---\n", res$output
    )
  )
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
run_manual_example <- function(code, quiet = FALSE) {
  wd <- tempfile("dodo-manual-")
  dir.create(wd, recursive = TRUE)
  script_path <- file.path(wd, "test.do")
  writeLines(code, script_path)
  res <- rhea::run_dodo(
    script = script_path,
    workdir = wd,
    quiet = quiet,
    extra_args = "--allow-gui-noop"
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

manual_quad_grid <- function(a, b, n = 64L) {
  # Clipping infinite continuation limits is harmless: the tails beyond
  # +/-10 have probability below 1e-23.
  if (!is.finite(a)) a <- -10
  if (!is.finite(b)) b <- 10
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
                            fut_lo = rep(-Inf, length(t)),
                            fut_hi = rep(Inf, length(t)),
                            mu = 0, ignore_futility = FALSE, n = 64L) {
  K <- length(t)
  ceff <- numeric(K)
  cfut <- numeric(K)
  prev <- NULL
  for (k in seq_len(K)) {
    e_lo <- eff_lo[k]
    e_hi <- eff_hi[k]
    f_lo <- if (ignore_futility) -Inf else fut_lo[k]
    f_hi <- if (ignore_futility) Inf else fut_hi[k]
    if (k == 1L) {
      m1 <- mu * sqrt(t[1])
      ceff[k] <- pnorm(e_lo, m1, 1) + pnorm(e_hi, m1, 1, lower.tail = FALSE)
      cfut[k] <- if (ignore_futility) 0 else pnorm(f_hi, m1, 1) - pnorm(f_lo, m1, 1)
      cont_ints <- if (ignore_futility) {
        list(c(e_lo, e_hi))
      } else {
        list(c(e_lo, min(e_hi, f_lo)), c(max(e_lo, f_hi), e_hi))
      }
      xs <- numeric()
      ws <- numeric()
      for (int in cont_ints) {
        if (int[2] > int[1]) {
          g <- manual_quad_grid(int[1], int[2], n)
          xs <- c(xs, g$x)
          ws <- c(ws, g$w)
        }
      }
      h <- dnorm(xs, m1, 1) * ws
      prev <- list(x = xs, h = h, w = ws)
    } else {
      c <- sqrt(t[k - 1] / t[k])
      s <- sqrt(1 - t[k - 1] / t[k])
      cond_m <- c * prev$x + mu * (t[k] - t[k - 1]) / sqrt(t[k])
      eff_p <- pnorm(e_lo, cond_m, s) + pnorm(e_hi, cond_m, s, lower.tail = FALSE)
      fut_p <- if (ignore_futility) 0 else pnorm(f_hi, cond_m, s) - pnorm(f_lo, cond_m, s)
      ceff[k] <- sum(prev$h * eff_p)
      cfut[k] <- sum(prev$h * fut_p)
      cont_ints <- if (ignore_futility) {
        list(c(e_lo, e_hi))
      } else {
        list(c(e_lo, min(e_hi, f_lo)), c(max(e_lo, f_hi), e_hi))
      }
      zs <- numeric()
      ws <- numeric()
      for (int in cont_ints) {
        if (int[2] > int[1]) {
          g <- manual_quad_grid(int[1], int[2], n)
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

# Classical Wang-Tsiatis efficacy bounds e_k = C * t_k^(Delta - 1/2), solving
# C from alpha and the information ratio from power. Returns positive bound
# magnitudes, the fixed-study information F, max information M, and M/F.
manual_classical_efficacy <- function(t, delta, alpha, power, two_sided = TRUE, n = 64L) {
  K <- length(t)
  if (two_sided) {
    C <- uniroot(function(C) {
      e <- C * t^(delta - 0.5)
      manual_gs_probs(t, -e, e, ignore_futility = TRUE, mu = 0, n = n)$total_eff - alpha
    }, c(qnorm(1 - alpha / 2), 10), tol = 1e-10)$root
    e <- C * t^(delta - 0.5)
    F <- (qnorm(1 - alpha / 2) + qnorm(power))^2
    M <- uniroot(function(M) {
      manual_gs_probs(t, -e, e, ignore_futility = TRUE, mu = sqrt(M), n = n)$total_eff - power
    }, c(F * 0.8, F * 3), tol = 1e-9)$root
  } else {
    C <- uniroot(function(C) {
      e <- C * t^(delta - 0.5)
      manual_gs_probs(t, rep(-Inf, K), e, ignore_futility = TRUE, mu = 0, n = n)$total_eff - alpha
    }, c(qnorm(1 - alpha), 10), tol = 1e-10)$root
    e <- C * t^(delta - 0.5)
    F <- (qnorm(1 - alpha) + qnorm(power))^2
    M <- uniroot(function(M) {
      manual_gs_probs(t, rep(-Inf, K), e, ignore_futility = TRUE, mu = sqrt(M), n = n)$total_eff - power
    }, c(F * 0.8, F * 3), tol = 1e-9)$root
  }
  list(C = C, bounds = e, F = F, M = M, info_ratio = M / F)
}

# Classical futility bound magnitude from the manual's formula:
# f_k = C * t_k^(Delta_f - 1/2) + sqrt(M) * (t_k^(1/2) - t_k^(Delta_f - 1/2)).
manual_classical_futility <- function(t, C, M, delta_f) {
  C * t^(delta_f - 0.5) + sqrt(M) * (sqrt(t) - t^(delta_f - 0.5))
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

# Error-spending efficacy boundaries and information ratio. Boundaries are found
# sequentially under H0 so that the cumulative rejection probability equals the
# cumulative spending function at each information fraction.
manual_es_efficacy <- function(t, kind, alpha, power, two_sided = TRUE,
                               rho = NULL, gamma = NULL, n = 64L) {
  aspent <- manual_alpha_spent(kind, t, alpha, two_sided, rho = rho, gamma = gamma)
  K <- length(t)
  e <- numeric(K)
  for (k in seq_len(K)) {
    target <- aspent[k]
    ek <- e
    ek[k] <- 1
    fn <- function(crit) {
      ek[k] <- crit
      if (two_sided) {
        manual_gs_probs(t[1:k], -ek[1:k], ek[1:k],
                        ignore_futility = TRUE, mu = 0, n = n)$total_eff - target
      } else {
        manual_gs_probs(t[1:k], rep(-Inf, k), ek[1:k],
                        ignore_futility = TRUE, mu = 0, n = n)$total_eff - target
      }
    }
    e[k] <- uniroot(fn, c(0.05, 10), tol = 1e-9)$root
  }
  F <- if (two_sided) {
    (qnorm(1 - alpha / 2) + qnorm(power))^2
  } else {
    (qnorm(1 - alpha) + qnorm(power))^2
  }
  M <- uniroot(function(M) {
    p <- if (two_sided) {
      manual_gs_probs(t, -e, e, ignore_futility = TRUE, mu = sqrt(M), n = n)$total_eff
    } else {
      manual_gs_probs(t, rep(-Inf, K), e, ignore_futility = TRUE, mu = sqrt(M), n = n)$total_eff
    }
    p - power
  }, c(F * 0.8, F * 3), tol = 1e-8)$root
  list(bounds = e, F = F, M = M, info_ratio = M / F)
}

# Expected information (events or sample units) for an efficacy-only design,
# given stagewise efficacy-crossing probabilities and maximum information M.
manual_expected_info <- function(t, eff_prob, M) {
  K <- length(t)
  stop_prob <- eff_prob
  stop_prob[K] <- 1 - sum(eff_prob[-K])
  M * sum(t * stop_prob)
}
