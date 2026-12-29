# Shared helpers for DSGE Reference Manual example tests.
#
# Tests in this directory encode the examples printed in the Stata 19 Dynamic
# Stochastic General Equilibrium Models Reference Manual faithfully. Nothing
# here should be weakened to make Dodo pass.

suppressPackageStartupMessages(library(rhea))

if (!nzchar(Sys.getenv("DODO_NO_PROFILE"))) {
  Sys.setenv(DODO_NO_PROFILE = "1")
}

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

expect_manual_num_approx <- function(res, tag, expected, tol, label = tag) {
  got <- manual_num(res, tag)
  expect_true(
    is.finite(got) && abs(got - expected) <= tol,
    info = sprintf(
      "%s mismatch: got %s, expected %s (absolute tolerance %s)\n--- Dodo output ---\n%s",
      label, format(got, digits = 10), format(expected, digits = 10), format(tol), res$output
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

manual_all_row_numbers <- function(res, row_pattern, min_cols = 1L) {
  hits <- grep(row_pattern, res$lines, value = TRUE, perl = TRUE)
  if (length(hits) == 0L) return(list())
  num_re <- "-?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+-]?\\d+)?"
  out <- list()
  for (ln in hits) {
    rhs <- sub(row_pattern, "", ln, perl = TRUE)
    rhs <- gsub("(?<=\\d),(?=\\d{3}\\b)", "", rhs, perl = TRUE)
    m <- gregexpr(num_re, rhs, perl = TRUE)
    vals <- as.numeric(regmatches(rhs, m)[[1]])
    if (length(vals) >= min_cols) out[[length(out) + 1L]] <- vals
  }
  out
}

manual_row_numbers <- function(res, row_pattern, min_cols = 1L, occurrence = 1L) {
  rows <- manual_all_row_numbers(res, row_pattern, min_cols = min_cols)
  if (length(rows) < occurrence) return(numeric())
  rows[[occurrence]]
}

expect_manual_plot_saved <- function(res, filename) {
  path <- file.path(res$workdir, filename)
  expect_true(file.exists(path), info = paste("Expected graph not found:", path, "\n", res$output))
  if (file.exists(path)) {
    expect_gt(file.info(path)$size, 0)
    if (grepl("\\.svg$", filename, ignore.case = TRUE)) {
      txt <- paste(readLines(path, warn = FALSE), collapse = "\n")
      expect_true(
        grepl("<svg\\b", txt, perl = TRUE),
        info = paste("Exported SVG lacks <svg> root element:", filename)
      )
    }
  }
}

expect_manual_plots_distinct <- function(res, filenames) {
  paths <- file.path(res$workdir, filenames)
  if (!all(file.exists(paths))) return(invisible(NULL))
  contents <- vapply(paths, function(p) paste(readLines(p, warn = FALSE), collapse = "\n"), character(1))
  expect_equal(
    length(unique(contents)), length(filenames),
    info = paste("Expected distinct exported graphs for:", paste(filenames, collapse = ", "))
  )
}

manual_data_path <- function(name) {
  file_name <- if (grepl("\\.dta$", name)) name else paste0(name, ".dta")
  data_dir <- file.path(rhea::repo_root(), "tests", "r", "manual-dsge", "data")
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

run_manual_example <- function(code, data = character(), quiet = FALSE) {
  wd <- tempfile("dodo-manual-dsge-")
  dir.create(wd, recursive = TRUE)
  ok <- FALSE
  on.exit(if (!ok) unlink(wd, recursive = TRUE), add = TRUE)
  for (name in data) {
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
  res
}
