# Shared helpers for Bayesian Analysis Reference Manual example tests.
#
# Tests in this directory are intentionally independent from the main oracle
# suite in tests/r/testthat/: they encode the examples printed in the Stata 19
# Bayesian Analysis Reference Manual and are expected to fail while Dodo lacks
# the command or disagrees with the manual. Nothing here should be weakened to
# make Dodo pass.

suppressPackageStartupMessages(library(rhea))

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

# Assert a displayed scalar is within an absolute tolerance of the manual value.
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

# Strip thousands-separator commas from standalone formatted integers/decimals
# without merging comma-separated numeric arguments like `0,100` or `0.5,100`.
manual_strip_thousands <- function(x) {
  m <- gregexpr("(?<=^|[\\s|│\\[-])[1-9]\\d{0,2}(?:,\\d{3})+(?=$|[^\\d,])", x, perl = TRUE)
  regmatches(x, m) <- lapply(regmatches(x, m), function(toks) gsub(",", "", toks, fixed = TRUE))
  x
}

# Assert that at least one line matching `row_pattern` (or specifically the
# `occurrence`-th matching line when `occurrence` is supplied) contains numeric
# tokens matching `expected` within absolute tolerance `tol` (or relative
# tolerance `rel_tol`).
expect_manual_row_approx <- function(res, row_pattern, expected, tol = 1e-4, rel_tol = 0,
                                     occurrence = NULL, label = NULL) {
  hits <- grep(row_pattern, res$lines, value = TRUE, perl = TRUE)
  tag_lbl <- if (!is.null(label)) paste0(" (", label, ")") else ""
  if (!is.null(occurrence)) {
    expect_true(
      length(hits) >= occurrence,
      info = sprintf(
        "Expected occurrence %d of row pattern %s%s, but found %d matching line(s)\n--- Dodo output ---\n%s",
        occurrence, row_pattern, tag_lbl, length(hits), res$output
      )
    )
    if (length(hits) < occurrence) return(invisible(NULL))
    hits <- hits[[occurrence]]
  } else {
    expect_true(
      length(hits) > 0L,
      info = paste(
        "No line matched row pattern:", row_pattern, tag_lbl,
        "\n--- Dodo output ---\n", res$output
      )
    )
    if (length(hits) == 0L) return(invisible(NULL))
  }
  num_re <- "-?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+-]?\\d+)?"
  best_ok <- FALSE
  best_val_msg <- NULL
  best_val_score <- Inf
  best_count_msg <- NULL
  for (ln in hits) {
    # Strip leading row label before extracting numbers so labels like `1.` or `c1` don't shift indices.
    rhs <- sub(row_pattern, "", ln, perl = TRUE)
    rhs <- manual_strip_thousands(rhs)
    m <- gregexpr(num_re, rhs, perl = TRUE)
    vals <- as.numeric(regmatches(rhs, m)[[1]])
    if (length(vals) < length(expected)) {
      if (is.null(best_count_msg)) {
        best_count_msg <- paste("Expected", length(expected), "numbers after", row_pattern, "but got", length(vals), "in:", ln)
      }
      next
    }
    got <- vals[seq_along(expected)]
    diffs <- abs(got - expected)
    limits <- pmax(tol, rel_tol * abs(expected))
    if (all(is.finite(got) & diffs <= limits)) {
      best_ok <- TRUE
      break
    }
    score <- max(ifelse(is.finite(diffs), diffs / pmax(limits, 1e-12), Inf))
    if (is.null(best_val_msg) || score < best_val_score) {
      best_val_score <- score
      best_val_msg <- sprintf(
        "Approx mismatch for %s%s\n  line: %s\n  got:  %s\n  exp:  %s\n  diff: %s (lim: %s)",
        row_pattern, if (!is.null(label)) paste0(" [", label, "]") else "",
        ln,
        paste(format(got, digits = 8), collapse = ", "),
        paste(format(expected, digits = 8), collapse = ", "),
        paste(format(diffs, digits = 3), collapse = ", "),
        paste(format(limits, digits = 3), collapse = ", ")
      )
    }
  }
  best_msg <- if (!is.null(best_val_msg)) best_val_msg else best_count_msg
  expect_true(best_ok, info = paste0(best_msg, "\n--- Dodo output ---\n", res$output))
}

# Extract numeric tokens from every line matching `row_pattern` with at
# least `min_cols` numeric tokens.
manual_all_row_numbers <- function(res, row_pattern, min_cols = 2L) {
  hits <- grep(row_pattern, res$lines, value = TRUE, perl = TRUE)
  if (length(hits) == 0L) return(list())
  num_re <- "-?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+-]?\\d+)?"
  out <- list()
  for (ln in hits) {
    rhs <- sub(row_pattern, "", ln, perl = TRUE)
    rhs <- manual_strip_thousands(rhs)
    m <- gregexpr(num_re, rhs, perl = TRUE)
    vals <- as.numeric(regmatches(rhs, m)[[1]])
    if (length(vals) >= min_cols) out[[length(out) + 1L]] <- vals
  }
  out
}

# Extract numeric tokens from the `occurrence`-th line matching `row_pattern`.
manual_row_numbers <- function(res, row_pattern, min_cols = 2L, occurrence = 1L) {
  rows <- manual_all_row_numbers(res, row_pattern, min_cols = min_cols)
  if (length(rows) < occurrence) return(numeric())
  rows[[occurrence]]
}

# Assert that a posterior-summary parameter row has 6 well-formed numeric
# columns (Mean, SD, MCSE, Median, Lower CrI, Upper CrI).
expect_manual_bayes_param_row <- function(res, row_pattern, positive = FALSE,
                                          occurrence = 1L, label = NULL) {
  vals <- manual_row_numbers(res, row_pattern, min_cols = 6L, occurrence = occurrence)
  tag_lbl <- if (!is.null(label)) paste0(" [", label, "]") else ""
  expect_true(
    length(vals) >= 6L,
    info = paste(
      "Expected 6 posterior-summary columns in row matching", row_pattern, tag_lbl,
      "\n--- Dodo output ---\n", res$output
    )
  )
  if (length(vals) < 6L) return(invisible(NULL))
  expect_true(all(is.finite(vals[1:6])),
              info = paste("Non-finite posterior summary for", row_pattern, tag_lbl))
  expect_true(vals[[2]] > 0,
              info = paste("Expected positive posterior SD for", row_pattern, tag_lbl))
  expect_true(vals[[3]] >= 0 && vals[[3]] <= vals[[2]],
              info = paste("Expected 0 <= MCSE <= SD for", row_pattern, tag_lbl))
  expect_true(
    vals[[5]] < vals[[6]] &&
      vals[[5]] <= vals[[4]] && vals[[4]] <= vals[[6]],
    info = paste("Credible interval ordering mismatch for", row_pattern, tag_lbl)
  )
  if (positive) {
    expect_true(vals[[1]] > 0 && vals[[5]] > 0,
                info = paste("Expected positive eform row for", row_pattern, tag_lbl))
  }
  invisible(vals)
}

# Check that a posterior-summary row exists with six well-formed columns and
# that the posterior mean and SD match the manual scale. Set has_median = FALSE
# for bayesselect predictor rows (Mean, SD, MCSE, Lower CrI, Upper CrI, Incl.).
expect_manual_bayes_mean <- function(res, row_pattern, expected_mean, expected_sd,
                                     rel_sd = 0.25, occurrence = 1L,
                                     has_median = TRUE, label = NULL) {
  vals <- manual_row_numbers(res, row_pattern, min_cols = 6L, occurrence = occurrence)
  tag_lbl <- if (!is.null(label)) paste0(" [", label, "]") else ""
  expect_true(
    length(vals) >= 6L,
    info = paste(
      "Expected 6 posterior-summary columns in row matching", row_pattern, tag_lbl,
      "\n--- Dodo output ---\n", res$output
    )
  )
  if (length(vals) < 6L) return(invisible(NULL))
  expect_true(all(is.finite(vals[1:6])),
              info = paste("Non-finite posterior summary for", row_pattern, tag_lbl))
  sd_tol <- max(0.35 * expected_sd, 1e-4)
  expect_true(
    vals[[2]] > 0 && abs(vals[[2]] - expected_sd) <= sd_tol,
    info = paste("Posterior SD mismatch for", row_pattern, "got", vals[[2]], "expected", expected_sd)
  )
  expect_true(vals[[3]] >= 0 && vals[[3]] <= vals[[2]],
              info = paste("Expected 0 <= MCSE <= SD for", row_pattern, tag_lbl))
  if (has_median) {
    expect_true(
      vals[[5]] < vals[[6]] &&
        vals[[5]] <= vals[[4]] && vals[[4]] <= vals[[6]],
      info = paste("Credible interval ordering mismatch for", row_pattern, tag_lbl)
    )
  } else {
    expect_true(
      vals[[4]] < vals[[5]],
      info = paste("Credible interval ordering mismatch for", row_pattern, tag_lbl)
    )
  }
  tol <- max(rel_sd * expected_sd, 1e-6)
  expect_true(
    is.finite(vals[[1]]) && abs(vals[[1]] - expected_mean) <= tol,
    info = paste(
      "Posterior mean mismatch for", row_pattern,
      "got", vals[[1]], "expected", expected_mean, "(absolute tolerance", tol, ")"
    )
  )
}

# Standard structural header checks for a single-chain bayes/bayesmh fit.
expect_manual_bayes_fit_header <- function(res, n_obs = 120,
                                          iterations = "12,500",
                                          burnin = "2,500",
                                          sample = "10,000",
                                          summary_heading = "Likelihood:") {
  expect_manual_output_match(res, "Model summary")
  expect_manual_output_match(res, summary_heading)
  expect_manual_output_match(res, paste0("MCMC iterations\\s*=\\s*", iterations))
  expect_manual_output_match(res, paste0("Burn-in\\s*=\\s*", burnin))
  expect_manual_output_match(res, paste0("MCMC sample size\\s*=\\s*", sample))
  expect_manual_output_match(res, paste0("Number of obs\\s*=\\s*", n_obs))
  expect_manual_output_match(res, "Equal-tailed")
  expect_manual_output_match(res, "\\[95% cred\\. interval\\]")
}

# Assert that a graph-producing manual example actually wrote a valid non-empty
# exported graph file.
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

# Assert that multiple exported graph files in the same test exist and are not
# identical placeholder files.
expect_manual_plots_distinct <- function(res, filenames) {
  paths <- file.path(res$workdir, filenames)
  expect_true(
    all(file.exists(paths)),
    info = paste(
      "Missing exported graph(s):",
      paste(filenames[!file.exists(paths)], collapse = ", "),
      "\n--- Dodo output ---\n", res$output
    )
  )
  if (!all(file.exists(paths))) return(invisible(NULL))
  contents <- vapply(paths, function(p) paste(readLines(p, warn = FALSE), collapse = "\n"), character(1))
  expect_equal(length(unique(contents)), length(filenames),
               info = paste("Expected distinct exported graphs for:", paste(filenames, collapse = ", ")))
}

# Assert that an exported SVG file contains text/markup matching every regex in `patterns`.
expect_manual_svg_contains <- function(res, filename, patterns) {
  path <- file.path(res$workdir, filename)
  expect_true(file.exists(path), info = paste("Expected SVG not found:", path, "\n", res$output))
  if (!file.exists(path)) return(invisible(NULL))
  txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
  for (pat in patterns) {
    expect_true(
      grepl(pat, txt, perl = TRUE),
      info = paste("Exported SVG", filename, "did not match pattern:", pat)
    )
  }
}

# Count geometric curve/band primitives (<path>, <polygon>, <polyline>) in an exported SVG.
manual_svg_shape_count <- function(res, filename) {
  path <- file.path(res$workdir, filename)
  expect_true(file.exists(path), info = paste("Expected SVG not found:", path, "\n", res$output))
  if (!file.exists(path)) return(0L)
  txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
  m <- gregexpr("<(?:path|polygon|polyline)\\b", txt, perl = TRUE)[[1]]
  if (length(m) == 1L && m[[1]] == -1L) 0L else length(m)
}

# Path to a Stata Press Stata 19 documentation dataset. Datasets are not
# committed; missing files are downloaded on demand into the gitignored
# tests/r/manual-bayes/data/ cache (see data/README.md for provenance).
manual_data_path <- function(name) {
  file_name <- if (grepl("\\.dta$", name)) name else paste0(name, ".dta")
  data_dir <- file.path(rhea::repo_root(), "tests", "r", "manual-bayes", "data")
  path <- file.path(data_dir, file_name)
  if (!file.exists(path)) {
    dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
    url <- paste0("https://www.stata-press.com/data/r19/", file_name)
    tmp <- tempfile(pattern = "manual-dataset-", tmpdir = data_dir, fileext = ".dta")
    old_timeout <- getOption("timeout")
    options(timeout = max(old_timeout, 120))
    on.exit(options(timeout = old_timeout), add = TRUE)
    err <- NULL
    warn_msg <- NULL
    ok <- tryCatch(
      withCallingHandlers(
        {
          status <- utils::download.file(url, destfile = tmp, mode = "wb", quiet = TRUE)
          identical(status, 0L)
        },
        warning = function(w) {
          warn_msg <<- conditionMessage(w)
          invokeRestart("muffleWarning")
        }
      ),
      error = function(e) {
        err <<- conditionMessage(e)
        FALSE
      }
    )
    if (!ok || !file.exists(tmp) || !isTRUE(file.info(tmp)$size > 0)) {
      unlink(tmp)
      detail <- err %||% warn_msg
      stop(
        "Failed to download manual example dataset ", file_name, " from ", url,
        if (!is.null(detail)) paste0(": ", detail) else "",
        call. = FALSE
      )
    }
    if (!file.rename(tmp, path)) {
      unlink(tmp)
      if (!(file.exists(path) && isTRUE(file.info(path)$size > 0))) {
        stop("Could not move downloaded dataset into ", path, call. = FALSE)
      }
    }
  }
  path
}

# Run a manual example in a fresh workdir with one or more downloaded .dta
# datasets copied into it under their original names. Automatically cleans up
# the workdir when `env` exits.
run_manual_example <- function(code, data = character(), quiet = FALSE, env = parent.frame()) {
  wd <- tempfile("dodo-manual-")
  dir.create(wd, recursive = TRUE)
  ok <- FALSE
  on.exit(if (!ok) unlink(wd, recursive = TRUE), add = TRUE)
  for (name in data) {
    src <- manual_data_path(name)
    copied <- file.copy(src, file.path(wd, basename(src)), overwrite = TRUE)
    if (!isTRUE(copied)) {
      stop("Failed to copy manual dataset ", src, " into ", wd, call. = FALSE)
    }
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
  if (!is.null(env)) {
    withr::defer(unlink(wd, recursive = TRUE), envir = env)
  }
  ok <- TRUE
  res
}

# Deterministic synthetic data for manual entries whose Quick start uses
# generic variable names (y, x1, x2, ...) and has no worked example. Formulas
# avoid random-number draws and set a fixed RNG seed so all quick-start MCMC
# runs are reproducible.
manual_bayes_sim_do <- function() {
  c(
    "clear",
    "set obs 120",
    "generate id = ceil(_n/6)",
    "generate t = mod(_n - 1, 6) + 1",
    "generate x1 = mod(_n, 5) - 2",
    "generate x2 = mod(_n, 7) / 7",
    "generate z = mod(_n, 4)",
    "generate z1 = mod(_n*7, 11) / 11",
    "generate z2 = mod(_n*13, 17) / 17",
    "generate y = 20 + 2*x1 - 1.5*x2 + sin(_n)",
    "generate y2 = 30 - 1.5*x1 + 0.5*x2 + cos(_n)",
    "generate ybin = mod(_n, 3) == 0",
    "generate ybin2 = mod(_n, 4) == 0",
    "generate yord = 1 + mod(_n, 4)",
    "generate yzio = cond(mod(_n, 2) == 0, 0, 1 + mod(_n, 3))",
    "generate ycnt = 1 + mod(_n, 5) + 8*(mod(_n, 11) == 0)",
    "generate yzip = cond(mod(_n, 3) == 0, 0, 1 + mod(_n, 4) + 8*(mod(_n, 11) == 0))",
    "generate ybeta = 0.2 + 0.6*(mod(_n, 9) + 0.5)/10",
    "generate ylow = y - 1",
    "generate yhigh = y + 1",
    "generate ytcnt = 10 + mod(_n, 4) + 8*(mod(_n, 11) == 0)",
    "generate ytime = mod(_n - 1, 12) + 1",
    "generate yfail = mod(_n, 4) == 0",
    "generate yheck = y if mod(_n, 4) != 0",
    "generate yheckbin = ybin if mod(_n, 4) != 0",
    "generate yheckord = yord if mod(_n, 5) != 0",
    "set seed 14"
  )
}
