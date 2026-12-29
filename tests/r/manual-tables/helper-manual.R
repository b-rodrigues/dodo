# Shared helpers for Customizable Tables and Collected Results Reference Manual
# example tests.
#
# Tests in this directory are intentionally independent from the main oracle
# suite in tests/r/testthat/: they encode the examples printed in the Stata 19
# Customizable Tables and Collected Results Reference Manual and are expected to
# fail while Dodo lacks the command or disagrees with the manual. Nothing here
# should be weakened to make Dodo pass.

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

expect_manual_output_no_match <- function(res, pattern) {
  expect_false(
    any(grepl(pattern, res$lines, perl = TRUE)),
    info = paste(
      "Dodo output unexpectedly matched manual pattern:", pattern,
      "\n--- Dodo output ---\n", res$output
    )
  )
}

# Assert that, for a vector of regular expressions, the first matching output
# lines occur in the order given by the manual.
expect_manual_output_order <- function(res, patterns) {
  positions <- vapply(patterns, function(pattern) {
    hits <- grep(pattern, res$lines, perl = TRUE)
    if (length(hits) == 0L) NA_integer_ else hits[[1]]
  }, integer(1))
  expect_false(
    any(is.na(positions)),
    info = paste(
      "One or more patterns were missing from Dodo output:",
      paste(patterns[is.na(positions)], collapse = ", "),
      "\n--- Dodo output ---\n", res$output
    )
  )
  expect_identical(
    unname(positions),
    sort(unname(positions)),
    info = paste(
      "Dodo output lines were not in the order printed by the manual:",
      paste(patterns, positions, sep = " => ", collapse = "; "),
      "\n--- Dodo output ---\n", res$output
    )
  )
}

# Path to a Stata Press Stata 19 documentation dataset. Datasets are not
# committed; missing files are downloaded on demand into the gitignored
# tests/r/manual-tables/data/ cache (see data/README.md for provenance).
manual_data_path <- function(name) {
  file_name <- if (grepl("\\.dta$", name)) name else paste0(name, ".dta")
  data_dir <- file.path(rhea::repo_root(), "tests", "r", "manual-tables", "data")
  path <- file.path(data_dir, file_name)
  if (!file.exists(path)) {
    dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
    url <- paste0("https://www.stata-press.com/data/r19/", file_name)
    tmp <- tempfile(pattern = "manual-dataset-", tmpdir = data_dir, fileext = ".dta")
    old_timeout <- getOption("timeout")
    options(timeout = max(old_timeout, 120))
    on.exit(options(timeout = old_timeout), add = TRUE)
    err <- NULL
    ok <- FALSE
    for (attempt in 1:3) {
      ok <- tryCatch(
        {
          utils::download.file(url, destfile = tmp, mode = "wb", quiet = TRUE)
          file.exists(tmp) && file.info(tmp)$size > 0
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
      if (ok) break
      Sys.sleep(attempt)
    }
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

# Convert a haven data frame to plain R data, dropping Stata value labels so
# numeric and character comparisons match the printed manual values directly.
manual_plain_df <- function(d) {
  d <- as.data.frame(d)
  as.data.frame(lapply(d, function(x) {
    if (inherits(x, "haven_labelled")) x <- haven::zap_labels(x)
    if (inherits(x, "Date")) {
      x <- as.numeric(x)
    } else if (inherits(x, "POSIXct")) {
      x <- as.numeric(x)
    } else if (is.factor(x)) {
      x <- as.character(x)
    } else {
      x <- unclass(x)
    }
    attributes(x) <- NULL
    x
  }), stringsAsFactors = FALSE, check.names = FALSE)
}

# Read a documentation dataset as plain R data, dropping Stata value labels so
# numeric and character comparisons match the printed manual values directly.
manual_read_df <- function(name) {
  manual_plain_df(haven::read_dta(manual_data_path(name)))
}

# Read the in-repo auto.dta fixture used by the collection-principles examples.
auto_fixture_df <- function() {
  path <- file.path(
    rhea::repo_root(),
    "corpus", "projects", "intro-stata-econ", "files",
    "stata_tutorial_files", "auto.dta"
  )
  if (!file.exists(path)) {
    stop("auto.dta fixture not found at ", path, call. = FALSE)
  }
  manual_plain_df(haven::read_dta(path))
}

# Run a manual example in a fresh workdir with one or more downloaded .dta
# datasets copied into it under their original names. Extra input files can be
# supplied in `files` (named list of character vectors) and data frames in
# `dfs` (named list written as .dta files).
run_manual_example <- function(code, data = character(), files = list(),
                               dfs = list(), quiet = FALSE) {
  wd <- tempfile("dodo-manual-")
  dir.create(wd, recursive = TRUE)
  tryCatch(
    {
      # The in-repo auto.dta fixture is used by collection-principles examples.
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
      for (name in names(files)) {
        dest <- file.path(wd, name)
        dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
        writeLines(files[[name]], dest)
      }
      for (name in names(dfs)) {
        dest <- file.path(wd, paste0(name, ".dta"))
        haven::write_dta(dfs[[name]], dest)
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
    },
    error = function(e) {
      unlink(wd, recursive = TRUE)
      stop(e)
    }
  )
}

# Convenience wrapper for a simple two-variable regression on nhanes2, which is
# the starting point of many manual examples.
nhanes2_regression_script <- function() {
  c(
    'use "nhanes2.dta", clear',
    "quietly: collect: regress bpsystol age weight"
  )
}
