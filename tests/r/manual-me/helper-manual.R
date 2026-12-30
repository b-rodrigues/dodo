# Shared helpers for Multilevel Mixed-Effects Reference Manual example tests.
#
# Tests in this directory are intentionally independent from the main oracle
# suite in tests/r/testthat/: they encode the examples printed in the Stata 19
# Multilevel Mixed-Effects Reference Manual and are expected to fail while
# Dodo lacks a command or disagrees with the manual. Nothing here should be
# weakened to make Dodo pass.

suppressPackageStartupMessages({
  library(testthat)
  library(rhea)
})

if (!nzchar(Sys.getenv("DODO_NO_PROFILE"))) {
  Sys.setenv(DODO_NO_PROFILE = "1")
}

# Extract the value of a `display "TAG=value"` line emitted by Dodo.
manual_tag <- function(res, tag) {
  pat <- paste0("(?:^|\\s)", tag, "=")
  lines <- grep(pat, res$lines, value = TRUE, perl = TRUE)
  if (length(lines) == 0L) {
    return(NA_character_)
  }
  rhs <- sub(paste0(".*?", pat), "", lines[[length(lines)]], perl = TRUE)
  rhs <- sub("\\s+[A-Za-z_][A-Za-z0-9_]*=.*$", "", rhs, perl = TRUE)
  trimws(rhs)
}

manual_num <- function(res, tag) {
  suppressWarnings(as.numeric(manual_tag(res, tag)))
}

# Return a copy of `res` whose output is limited to the lines between the
# unique start marker (exclusive) and optional end marker (exclusive).
# Markers are emitted by `display "MARKER"` in the generated do-file.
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

# Assert that the combined multi-line stdout matches a regular expression.
expect_manual_text_match <- function(res, pattern) {
  expect_true(
    grepl(pattern, res$output, perl = TRUE),
    info = paste(
      "Dodo output text did not match manual pattern:", pattern,
      "\n--- Dodo output ---\n", res$output
    )
  )
}

# Assert a displayed scalar is within an absolute tolerance of the manual value.
expect_manual_num_approx <- function(res, tag, expected, tol = 1e-4, label = tag) {
  got <- manual_num(res, tag)
  expect_true(
    is.finite(got) && abs(got - expected) <= tol,
    info = sprintf(
      "%s mismatch: got %s, expected %s (absolute tolerance %s)\n--- Dodo output ---\n%s",
      label, format(got, digits = 10), format(expected, digits = 10), format(tol), res$output
    )
  )
}

# Strip thousands-separator commas from standalone formatted integers/decimals.
manual_strip_thousands <- function(x) {
  m <- gregexpr("(?<=^|[\\s|│\\[-])[1-9]\\d{0,2}(?:,\\d{3})+(?=$|[^\\d,])", x, perl = TRUE)
  regmatches(x, m) <- lapply(regmatches(x, m), function(toks) gsub(",", "", toks, fixed = TRUE))
  x
}

# Assert that at least one line matching `row_pattern` (or specifically the
# `occurrence`-th matching line when supplied) contains numeric tokens matching
# `expected` within absolute tolerance `tol` (or relative tolerance `rel_tol`).
expect_manual_row_approx <- function(res, row_pattern, expected, tol = 1e-3, rel_tol = 0,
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
    rhs <- sub(paste0(".*?", row_pattern), "", ln, perl = TRUE)
    if (!grepl("\\|", row_pattern) && grepl("|", rhs, fixed = TRUE)) {
      rhs <- sub("^[^|]*\\|", "", rhs, perl = TRUE)
    }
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

# Assert that a graph-producing manual example wrote a valid non-empty SVG.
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

# Assert that multiple exported graph files exist and are not identical.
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

# Path to a Stata Press Stata 19 documentation dataset. Datasets are not
# committed; missing files are downloaded on demand into the gitignored
# tests/r/manual-me/data/ cache (see data/README.md for provenance).
manual_data_path <- function(name) {
  file_name <- if (grepl("\\.dta$", name)) name else paste0(name, ".dta")
  data_dir <- file.path(rhea::repo_root(), "tests", "r", "manual-me", "data")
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
    do.call(
      base::on.exit,
      list(bquote(unlink(.(wd), recursive = TRUE)), add = TRUE),
      envir = env
    )
  }
  ok <- TRUE
  res
}
