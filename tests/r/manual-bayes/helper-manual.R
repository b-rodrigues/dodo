# Shared helpers for Bayesian Analysis Reference Manual example tests.
#
# Tests in this directory are intentionally independent from the main oracle
# suite in tests/r/testthat/: they encode the examples printed in the Stata 19
# Bayesian Analysis Reference Manual and are expected to fail while Dodo lacks
# the command or disagrees with the manual. Nothing here should be weakened to
# make Dodo pass.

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
    # Strip leading row label before extracting numbers so labels like `1.` or `c1` don't shift indices.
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

# Extract numeric tokens from the first line matching `row_pattern`.
manual_row_numbers <- function(res, row_pattern) {
  hits <- grep(row_pattern, res$lines, value = TRUE, perl = TRUE)
  if (length(hits) == 0L) return(numeric())
  num_re <- "-?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+-]?\\d+)?"
  for (ln in hits) {
    rhs <- sub(row_pattern, "", ln, perl = TRUE)
    rhs <- gsub("(?<=\\d),(?=\\d{3}\\b)", "", rhs, perl = TRUE)
    m <- gregexpr(num_re, rhs, perl = TRUE)
    vals <- as.numeric(regmatches(rhs, m)[[1]])
    if (length(vals) >= 2L) return(vals)
  }
  numeric()
}

# Check that a posterior-summary row exists with at least the six reported
# columns (mean, sd, MCSE, median, lower CrI, upper CrI) and that the posterior
# mean is close to the manual value relative to its posterior standard
# deviation. MCMC output is stochastic, so the mean is checked on a scale tied
# to the reported posterior spread rather than bit-for-bit.
expect_manual_bayes_mean <- function(res, row_pattern, expected_mean, expected_sd,
                                     rel_sd = 0.25, label = NULL) {
  vals <- manual_row_numbers(res, row_pattern)
  expect_true(
    length(vals) >= 6L,
    info = paste(
      "Expected 6 posterior-summary columns in row matching", row_pattern,
      if (!is.null(label)) paste0(" [", label, "]") else "",
      "\n--- Dodo output ---\n", res$output
    )
  )
  if (length(vals) < 6L) return(invisible(NULL))
  expect_true(all(is.finite(vals[1:6])),
              info = paste("Non-finite posterior summary for", row_pattern))
  expect_equal(
    vals[[1]], expected_mean,
    tolerance = max(rel_sd * expected_sd, 1e-6),
    info = paste("Posterior mean mismatch for", row_pattern, "got", vals[[1]], "expected", expected_mean)
  )
}

# Standard structural header checks for a single-chain bayes/bayesmh fit.
expect_manual_bayes_fit_header <- function(res, n_obs = 120,
                                          iterations = "12,500",
                                          burnin = "2,500",
                                          sample = "10,000") {
  expect_manual_output_match(res, "Model summary")
  expect_manual_output_match(res, "Likelihood:")
  expect_manual_output_match(res, paste0("MCMC iterations\\s*=\\s*", iterations))
  expect_manual_output_match(res, paste0("Burn-in\\s*=\\s*", burnin))
  expect_manual_output_match(res, paste0("MCMC sample size\\s*=\\s*", sample))
  expect_manual_output_match(res, paste0("Number of obs\\s*=\\s*", n_obs))
  expect_manual_output_match(res, "Equal-tailed")
  expect_manual_output_match(res, "\\[95% cred\\. interval\\]")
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

# Load one of the small datasets bundled with the repository.
manual_auto_df <- function() {
  auto_path <- file.path(
    rhea::repo_root(),
    "corpus", "projects", "intro-stata-econ", "files",
    "stata_tutorial_files", "auto.dta"
  )
  if (!file.exists(auto_path)) {
    stop("Required in-repo auto.dta fixture not found: ", auto_path)
  }
  haven::read_dta(auto_path)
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

# Run a manual example in a fresh workdir with one or more downloaded .dta
# datasets copied into it under their original names.
run_manual_example <- function(code, data = character(), quiet = FALSE) {
  wd <- tempfile("dodo-manual-")
  dir.create(wd, recursive = TRUE)
  # The in-repo auto.dta fixture is used by many manual examples.
  auto_path <- file.path(
    rhea::repo_root(),
    "corpus", "projects", "intro-stata-econ", "files",
    "stata_tutorial_files", "auto.dta"
  )
  if (file.exists(auto_path)) {
    file.copy(auto_path, file.path(wd, "auto.dta"))
  }
  for (name in data) {
    src <- manual_data_path(name)
    file.copy(src, file.path(wd, basename(src)))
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
  res
}

# Deterministic synthetic data for manual entries whose Quick start uses
# generic variable names (y, x1, x2, ...) and has no worked example. Formulas
# avoid random-number draws so the R oracle can reconstruct the same data.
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
    "generate yzio = cond(mod(_n, 3) == 0, 0, mod(_n, 3))",
    "generate ycnt = 1 + mod(_n, 5)",
    "generate yzip = cond(mod(_n, 3) == 0, 0, 1 + mod(_n, 4))",
    "generate ybeta = 0.2 + 0.6*(mod(_n, 9) + 0.5)/10",
    "generate ylow = y - 1",
    "generate yhigh = y + 1",
    "generate ytcnt = 10 + mod(_n, 4)",
    "generate ytime = mod(_n - 1, 12) + 1",
    "generate yfail = mod(_n, 4) == 0",
    "generate yheck = y if mod(_n, 4) != 0",
    "generate yheckbin = ybin if mod(_n, 4) != 0",
    "generate yheckord = yord if mod(_n, 5) != 0"
  )
}

# R reconstruction of manual_bayes_sim_do().
manual_bayes_sim_df <- function() {
  n <- seq_len(120)
  x1 <- n %% 5 - 2
  x2 <- (n %% 7) / 7
  y <- 20 + 2 * x1 - 1.5 * x2 + sin(n)
  y2 <- 30 - 1.5 * x1 + 0.5 * x2 + cos(n)
  ybin <- as.numeric(n %% 3 == 0)
  yord <- 1 + n %% 4
  data.frame(
    id = ceiling(n / 6),
    t = (n - 1) %% 6 + 1,
    x1 = x1,
    x2 = x2,
    z = n %% 4,
    z1 = ((n * 7) %% 11) / 11,
    z2 = ((n * 13) %% 17) / 17,
    y = y,
    y2 = y2,
    ybin = ybin,
    ybin2 = as.numeric(n %% 4 == 0),
    yord = yord,
    yzio = ifelse(n %% 3 == 0, 0, n %% 3),
    ycnt = 1 + n %% 5,
    yzip = ifelse(n %% 3 == 0, 0, 1 + n %% 4),
    ybeta = 0.2 + 0.6 * (n %% 9 + 0.5) / 10,
    ylow = y - 1,
    yhigh = y + 1,
    ytcnt = 10 + n %% 4,
    ytime = (n - 1) %% 12 + 1,
    yfail = as.numeric(n %% 4 == 0),
    yheck = ifelse(n %% 4 == 0, NA_real_, y),
    yheckbin = ifelse(n %% 4 == 0, NA_real_, ybin),
    yheckord = ifelse(n %% 5 == 0, NA_real_, yord)
  )
}

# Basic oracle checks for the synthetic fixture.
manual_bayes_expect_sim_data <- function(d = manual_bayes_sim_df()) {
  expect_equal(nrow(d), 120)
  expect_equal(length(unique(d$id)), 20)
  expect_equal(sum(d$ybin), 40)
  expect_equal(sum(d$yfail), 30)
  expect_equal(sort(unique(stats::na.omit(d$yheckord))), 1:4)
  expect_equal(length(unique(d$yord)), 4)
  expect_true(all(d$ybeta > 0 & d$ybeta < 1))
  expect_true(all(d$ytcnt > 5))
  idx <- seq_len(120)
  expect_true(all(is.na(d$yheck[idx %% 4 == 0])))
  expect_true(all(!is.na(d$yheck[idx %% 4 != 0])))
}
