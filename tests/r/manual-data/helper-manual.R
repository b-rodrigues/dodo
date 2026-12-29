# Shared helpers for Data Management Reference Manual example tests.
#
# Tests in this directory are intentionally independent from the main oracle
# suite in tests/r/testthat/: they encode the examples printed in the Stata 19
# Data Management Reference Manual and are expected to fail while Dodo lacks the
# command or disagrees with the manual. Nothing here should be weakened to make
# Dodo pass.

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

# Read a documentation dataset as plain R data (zapping Stata value labels so
# numeric and character comparisons match the printed manual values directly).
manual_read_df <- function(name) {
  d <- as.data.frame(haven::read_dta(manual_data_path(name)))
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

# Path to a Stata Press Stata 19 documentation dataset. Datasets are not
# committed; missing files are downloaded on demand into the gitignored
# tests/r/manual-data/data/ cache (see data/README.md for provenance).
manual_data_path <- function(name) {
  file_name <- if (grepl("\\.dta$", name)) name else paste0(name, ".dta")
  data_dir <- file.path(rhea::repo_root(), "tests", "r", "manual-data", "data")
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

# Download a non-Stata documentation asset (for example a .raw or .do file)
# from https://www.stata-press.com/data/r19/ into the local data cache.
manual_asset_path <- function(name) {
  data_dir <- file.path(rhea::repo_root(), "tests", "r", "manual-data", "data")
  path <- file.path(data_dir, name)
  if (!file.exists(path)) {
    dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
    url <- paste0("https://www.stata-press.com/data/r19/", name)
    tmp <- tempfile(pattern = "manual-asset-", tmpdir = data_dir)
    old_timeout <- getOption("timeout")
    options(timeout = max(old_timeout, 120))
    on.exit(options(timeout = old_timeout), add = TRUE)
    ok <- FALSE
    for (attempt in 1:3) {
      ok <- tryCatch({
        utils::download.file(url, destfile = tmp, mode = "wb", quiet = TRUE)
        file.exists(tmp) && file.info(tmp)$size > 0
      }, error = function(e) FALSE, warning = function(w) FALSE)
      if (ok) break
      Sys.sleep(attempt)
    }
    if (!ok || !file.exists(tmp) || file.info(tmp)$size == 0) {
      unlink(tmp)
      stop("Failed to download manual example asset ", name, " from ", url,
           call. = FALSE)
    }
    file.rename(tmp, path)
  }
  path
}

# Run a manual example in a fresh workdir with one or more downloaded .dta
# datasets copied into it under their original names. Extra input files (for
# example do-files or raw data created by the manual example) can be supplied
# in `files`, a named list mapping file names to character vectors of lines.
# Download and cache an arbitrary manual-linked asset by URL (for example the
# Stata Press sample files auto.parquet, auto.sas7bdat, or auto.sav).
manual_cached_url <- function(url, name = basename(url)) {
  data_dir <- file.path(rhea::repo_root(), "tests", "r", "manual-data", "data")
  path <- file.path(data_dir, name)
  if (!file.exists(path)) {
    dir.create(data_dir, recursive = TRUE, showWarnings = FALSE)
    tmp <- tempfile(pattern = "manual-url-", tmpdir = data_dir, fileext = "-part")
    old_timeout <- getOption("timeout")
    options(timeout = max(old_timeout, 120))
    on.exit(options(timeout = old_timeout), add = TRUE)
    ok <- FALSE
    for (attempt in 1:3) {
      ok <- tryCatch({
        utils::download.file(url, destfile = tmp, mode = "wb", quiet = TRUE)
        file.exists(tmp) && file.info(tmp)$size > 0
      }, error = function(e) FALSE, warning = function(w) FALSE)
      if (ok) break
      Sys.sleep(attempt)
    }
    if (!ok || !file.exists(tmp) || file.info(tmp)$size == 0) {
      unlink(tmp)
      stop("Failed to download manual asset ", url, call. = FALSE)
    }
    file.rename(tmp, path)
  }
  path
}

run_manual_example <- function(code, data = character(), files = list(),
                               files_raw = list(), dfs = list(),
                               local_files = list(), quiet = FALSE,
                               ignore_cd = TRUE) {
  wd <- tempfile("dodo-manual-")
  dir.create(wd, recursive = TRUE)
  tryCatch(
    {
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
        src <- if (grepl("\\.[A-Za-z0-9]+$", name) && !grepl("\\.dta$", name)) {
          manual_asset_path(name)
        } else {
          manual_data_path(name)
        }
        file.copy(src, file.path(wd, basename(src)))
      }
      for (name in names(files)) {
        dest <- file.path(wd, name)
        dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
        writeLines(files[[name]], dest)
      }
      for (name in names(files_raw)) {
        dest <- file.path(wd, name)
        dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
        writeBin(files_raw[[name]], dest)
      }
      for (name in names(dfs)) {
        dest <- file.path(wd, paste0(name, ".dta"))
        haven::write_dta(dfs[[name]], dest)
      }
      for (name in names(local_files)) {
        dest <- file.path(wd, name)
        dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
        file.copy(local_files[[name]], dest, overwrite = TRUE)
      }
      script_path <- file.path(wd, "test.do")
      writeLines(code, script_path)
      res <- rhea::run_dodo(
        script = script_path,
        workdir = wd,
        ignore_cd = ignore_cd,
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
