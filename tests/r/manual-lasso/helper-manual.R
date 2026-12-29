# Shared helpers for Stata 19 Lasso Reference Manual example tests.
#
# Tests in this directory faithfully encode the worked examples and specifications
# from the Stata 19 Lasso Reference Manual (https://www.stata.com/bookstore/lasso-reference-manual/).
# Where R oracles are included, agreement with Stata 19 printed output is verified first.
# Nothing here should be weakened to make Dodo pass.

suppressPackageStartupMessages({
  library(testthat)
  library(rhea)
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

# Slice output lines between start_marker (exclusive) and optional end_marker (exclusive).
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

expect_manual_num_approx <- function(res, tag, expected, tol = 1e-4, rel_tol = 0, label = tag) {
  got <- manual_num(res, tag)
  lim <- max(tol, rel_tol * abs(expected))
  expect_true(
    is.finite(got) && abs(got - expected) <= lim,
    info = sprintf(
      "%s mismatch: got %s, expected %s (tolerance %s)\n--- Dodo output ---\n%s",
      label, format(got), format(expected), format(lim), res$output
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

# Download on demand a Stata Press Stata 19 dataset (.dta) or helper file (.do).
manual_data_path <- function(name) {
  file_name <- if (grepl("\\.(dta|do)$", name)) name else paste0(name, ".dta")
  data_dir <- file.path(rhea::repo_root(), "tests", "r", "manual-lasso", "data")
  path <- file.path(data_dir, file_name)
  if (!file.exists(path)) {
    dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
    url <- paste0("https://www.stata-press.com/data/r19/", file_name)
    tmp <- tempfile(pattern = "manual-lasso-", tmpdir = data_dir, fileext = paste0(".", tools::file_ext(file_name)))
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
        "Failed to download manual asset ", file_name, " from ", url,
        if (!is.null(err)) paste0(": ", err) else "",
        call. = FALSE
      )
    }
    if (!file.rename(tmp, path)) {
      unlink(tmp)
      stop("Could not move downloaded asset into ", path, call. = FALSE)
    }
  }
  path
}

# Run a Stata do-snippet in a fresh temp workdir with requested .dta datasets and extra files (.do).
run_manual_example <- function(code, data = character(), files = character(), quiet = FALSE, cleanup_env = parent.frame()) {
  wd <- tempfile("dodo-manual-lasso-")
  dir.create(wd, recursive = TRUE)
  ok <- FALSE
  on.exit(if (!ok) unlink(wd, recursive = TRUE), add = TRUE)
  auto_path <- file.path(
    rhea::repo_root(),
    "corpus", "projects", "intro-stata-econ", "files",
    "stata_tutorial_files", "auto.dta"
  )
  if (file.exists(auto_path)) {
    file.copy(auto_path, file.path(wd, "auto.dta"), overwrite = TRUE)
  }
  for (name in data) {
    src <- manual_data_path(name)
    file.copy(src, file.path(wd, basename(src)), overwrite = TRUE)
  }
  for (name in files) {
    src <- manual_data_path(name)
    file.copy(src, file.path(wd, basename(src)), overwrite = TRUE)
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
  if (!is.null(cleanup_env)) {
    do.call(
      base::on.exit,
      list(bquote(unlink(.(wd), recursive = TRUE)), add = TRUE),
      envir = cleanup_env
    )
  }
  res
}

# ---------- Verified R Oracle Helpers ----------

# Build exact Stata-style full-level indicator matrix for factor columns.
lasso_make_design <- function(df, cont_vars = character(), factor_vars = character()) {
  cols <- list()
  for (fv in factor_vars) {
    vals <- sort(unique(as.numeric(df[[fv]])))
    for (v in vals) {
      lbl <- if (abs(v - round(v)) == 0) sprintf("%.0f.%s", v, fv) else paste0(v, ".", fv)
      cols[[lbl]] <- as.numeric(as.numeric(df[[fv]]) == v)
    }
  }
  for (cv in cont_vars) {
    cols[[cv]] <- as.numeric(df[[cv]])
  }
  do.call(cbind, cols)
}

# Exact Belloni-Chernozhukov-Wang plugin lambda constant verified against Stata 19
# (fakesurvey_vl N=914, p=277 -> linear het 0.1470747, sqrtlasso 134.4262).
lasso_plugin_lambda_linear <- function(n, p, c0 = 1.1) {
  gamma <- 0.1 / log(max(p, n))
  (c0 / sqrt(n)) * stats::qnorm(1 - gamma / (2 * p))
}

lasso_plugin_lambda_sqrt <- function(n, p, c0 = 1.1) {
  gamma <- 0.1 / log(max(p, n))
  c0 * sqrt(n) * stats::qnorm(1 - gamma / (2 * p))
}

# Gaussian BIC matching Stata 19 lassoknots: N*(ln(2*pi*MSE) + 1) + k*ln(N).
lasso_gaussian_bic <- function(y, yhat, k_including_cons) {
  n <- length(y)
  mse <- mean((y - yhat)^2)
  n * (log(2 * pi * mse) + 1) + k_including_cons * log(n)
}

# Closed-form HC1/HC2/HC3/OLS/cluster linear VCE matching Stata regress / dsregress.
ols_vce_oracle <- function(y, X, mode = "robust", cluster = NULL) {
  n <- nrow(X)
  p <- ncol(X)
  fit <- stats::lm.fit(X, y)
  beta <- fit$coefficients
  resid <- fit$residuals
  XtX_inv <- solve(crossprod(X))
  df_r <- n - p
  if (mode == "ols") {
    s2 <- sum(resid^2) / df_r
    V <- s2 * XtX_inv
  } else if (mode == "robust") {
    meat <- crossprod(X * resid)
    V <- (n / df_r) * XtX_inv %*% meat %*% XtX_inv
  } else if (mode == "hc2") {
    h <- rowSums((X %*% XtX_inv) * X)
    meat <- crossprod(X * (resid / sqrt(1 - h)))
    V <- XtX_inv %*% meat %*% XtX_inv
  } else if (mode == "hc3") {
    h <- rowSums((X %*% XtX_inv) * X)
    meat <- crossprod(X * (resid / (1 - h)))
    V <- XtX_inv %*% meat %*% XtX_inv
  } else if (mode == "cluster") {
    cl <- as.factor(cluster)
    G <- nlevels(cl)
    S <- rowsum(X * resid, cl, reorder = FALSE)
    meat <- crossprod(S)
    V <- (G / (G - 1)) * ((n - 1) / df_r) * XtX_inv %*% meat %*% XtX_inv
  } else {
    stop("Unsupported VCE mode: ", mode)
  }
  list(coef = beta, V = V, se = sqrt(diag(V)), resid = resid)
}
