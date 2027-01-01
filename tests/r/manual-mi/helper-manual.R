# Shared helpers and independent R oracles for Stata 19 Multiple-Imputation
# Reference Manual example tests (`tests/r/manual-mi/`).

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

manual_mi_data_dir <- function() {
  file.path(rhea::repo_root(), "tests", "r", "manual-mi", "data")
}

download_if_missing <- function(url, path) {
  if (file.exists(path) && file.info(path)$size > 0) return(path)
  if (nzchar(Sys.getenv("DODO_OFFLINE"))) {
    testthat::skip(paste("Offline (DODO_OFFLINE set); missing cached dataset:", basename(path)))
  }
  dir.create(dirname(path), recursive = TRUE, showWarnings = FALSE)
  tmp <- tempfile(pattern = "manual-mi-", tmpdir = dirname(path))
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
    testthat::skip(paste0("Failed to download ", url, if (!is.null(err)) paste0(": ", err) else ""))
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
    file.path(manual_mi_data_dir(), file_name)
  )
}

run_manual_example <- function(code, data = character(),
                               quiet = FALSE, allow_gui_noop = FALSE,
                               cleanup_env = parent.frame(),
                               extra_args = character()) {
  wd <- tempfile("dodo-manual-mi-")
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
  script_path <- file.path(wd, "test.do")
  writeLines(code, script_path)
  args <- extra_args
  if (allow_gui_noop) args <- c(args, "--allow-gui-noop")
  res <- rhea::run_dodo(
    script = script_path,
    workdir = wd,
    quiet = quiet,
    extra_args = args
  )
  res$workdir <- wd
  res
}

# ---------------------------------------------------------------------------
# Independent R oracles for Multiple Imputation (base R + stats + haven)
# ---------------------------------------------------------------------------

oracle_rubin_combine <- function(Q_list, U_list, df_c = NULL, nosmall = FALSE, level = 95) {
  M <- length(Q_list)
  stopifnot(M >= 2L, length(U_list) == M)
  k <- length(Q_list[[1]])
  Q_mat <- do.call(rbind, Q_list)
  q_bar <- colMeans(Q_mat)
  W <- Reduce(`+`, U_list) / M
  B <- stats::cov(Q_mat)
  if (!is.matrix(B)) B <- matrix(B, k, k)
  infl <- 1 + 1 / M
  T_mat <- W + infl * B
  se <- sqrt(pmax(diag(T_mat), 0))
  w_d <- diag(W)
  b_d <- diag(B)
  t_d <- diag(T_mat)
  rvi <- ifelse(w_d > 0, infl * b_d / w_d, 0)
  nu_large <- ifelse(rvi > 0, (M - 1) * (1 + 1 / rvi)^2, Inf)

  use_small <- !nosmall && !is.null(df_c) && is.finite(df_c) && df_c > 0
  if (use_small) {
    gamma <- ifelse(t_d > 0, infl * b_d / t_d, 0)
    nu_obs <- df_c * (df_c + 1) * (1 - gamma) / (df_c + 3)
    df_mi <- ifelse(is.finite(nu_large), 1 / (1 / nu_large + 1 / nu_obs), nu_obs)
    lam <- function(v) (v + 1) / (v + 3)
    fmi <- ifelse(t_d > 0, 1 - (lam(df_mi) / lam(df_c)) * (w_d / t_d), 0)
  } else {
    df_mi <- nu_large
    fmi <- ifelse(is.finite(nu_large), (rvi + 2 / (nu_large + 3)) / (rvi + 1), 0)
  }
  re <- 1 / (1 + fmi / M)
  t_stat <- q_bar / se
  p_val <- 2 * stats::pt(-abs(t_stat), df = df_mi)
  alpha <- (1 - level / 100) / 2
  t_crit <- stats::qt(1 - alpha, df = df_mi)
  ci_lo <- q_bar - t_crit * se
  ci_hi <- q_bar + t_crit * se
  list(
    b = q_bar, W = W, B = B, V = T_mat, se = se,
    df = df_mi, rvi = rvi, fmi = fmi, re = re,
    t = t_stat, p = p_val, ci_lo = ci_lo, ci_hi = ci_hi,
    M = M,
    rvi_avg = infl * sum(diag(B %*% solve(W))) / k,
    fmi_max = max(fmi)
  )
}

oracle_mi_test_wald <- function(q_bar, W, B, M, df_c = NULL, nosmall = FALSE, ufmitest = FALSE) {
  k <- length(q_bar)
  if (!ufmitest) {
    Winv <- solve(W)
    r_avg <- (1 + 1 / M) * sum(diag(B %*% Winv)) / k
    F_stat <- drop(t(q_bar) %*% Winv %*% q_bar) / (k * (1 + r_avg))
    t_df <- k * (M - 1)
    if (r_avg <= 0) {
      df_r <- Inf
    } else if (!nosmall && !is.null(df_c) && is.finite(df_c) && df_c > 0) {
      # Exact single-constraint Barnard-Rubin (1999) when k == 1;
      # Reiter (2007) Biometrika 94(2):502-508 eq. (5) when k >= 2.
      if (k == 1) {
        gamma <- r_avg / (1 + r_avg)
        nu_obs <- df_c * (df_c + 1) * (1 - gamma) / (df_c + 3)
        nu_large <- (M - 1) * (1 + 1 / r_avg)^2
        df_r <- 1 / (1 / nu_large + 1 / nu_obs)
      } else if (t_df <= 4) {
        gamma <- r_avg / (1 + r_avg)
        nu_obs <- df_c * (df_c + 1) * (1 - gamma) / (df_c + 3)
        nu_large <- (M - 1) * (1 + 1 / r_avg)^2
        nu_1 <- 1 / (1 / nu_large + 1 / nu_obs)
        df_r <- (k + 1) * nu_1 / 2
      } else {
        a <- r_avg * t_df / (t_df - 2)
        vs <- ((df_c + 1) / (df_c + 3)) * df_c
        c0 <- 1 / (t_df - 4)
        c1 <- vs - 2 * (1 + a)
        c2 <- vs - 4 * (1 + a)
        if (c2 > 1e-6) {
          z <- 1 / c2 +
            c0 * (a^2 * c1) / ((1 + a)^2 * c2) +
            c0 * (8 * a^2 * c1) / ((1 + a) * c2^2) +
            c0 * (4 * a^2) / ((1 + a) * c2) +
            c0 * (4 * a^2) / (c2 * c1) +
            c0 * (16 * a^2) / (c2^2)
          df_r <- 4 + 1 / z
        } else {
          gamma <- r_avg / (1 + r_avg)
          nu_obs <- vs * (1 - gamma)
          nu_large <- 4 + (t_df - 4) * (1 + (1 - 2 / t_df) / r_avg)^2
          df_r <- 1 / (1 / nu_large + 1 / nu_obs)
        }
      }
    } else {
      df_r <- if (t_df > 4) {
        4 + (t_df - 4) * (1 + (1 - 2 / t_df) / r_avg)^2
      } else {
        0.5 * t_df * (1 + 1 / k) * (1 + 1 / r_avg)^2
      }
    }
    p_val <- stats::pf(F_stat, k, df_r, lower.tail = FALSE)
    list(F = F_stat, df = k, df_r = df_r, p = p_val, rvi = r_avg)
  } else {
    V <- W + (1 + 1 / M) * B
    Vinv <- solve(V)
    F_stat <- drop(t(q_bar) %*% Vinv %*% q_bar) / k
    r_avg <- (1 + 1 / M) * sum(diag(B %*% solve(W))) / k
    nu_large <- if (r_avg > 1e-12) (M - 1) * (1 + 1 / r_avg)^2 else Inf
    if (!nosmall && !is.null(df_c) && is.finite(df_c) && df_c > 0) {
      gamma_u <- min(max((1 + 1 / M) * sum(diag(B %*% Vinv)) / k, 0), 1 - 1e-12)
      nu_obs <- df_c * (df_c + 1) * (1 - gamma_u) / (df_c + 3)
      df_r <- if (is.finite(nu_large)) 1 / (1 / nu_large + 1 / nu_obs) else nu_obs
    } else {
      df_r <- nu_large
    }
    p_val <- stats::pf(F_stat, k, df_r, lower.tail = FALSE)
    list(F = F_stat, df = k, df_r = df_r, p = p_val, rvi = r_avg)
  }
}
