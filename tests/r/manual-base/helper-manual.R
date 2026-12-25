# Shared helpers for Base Reference Manual example tests.
#
# Tests in this directory are intentionally independent from the main oracle
# suite in tests/r/testthat/: they encode the examples printed in the Stata 19
# Base Reference Manual and are expected to fail while Dodo lacks the command or
# disagrees with the manual. Nothing here should be weakened to make Dodo pass.

manual_repo_root <- local({
  dir <- normalizePath(getwd(), mustWork = TRUE)
  repeat {
    if (file.exists(file.path(dir, "Cargo.toml"))) {
      break
    }
    parent <- dirname(dir)
    if (identical(parent, dir)) {
      stop("Could not locate repository root (Cargo.toml not found).")
    }
    dir <- parent
  }
  dir
})

source(file.path(manual_repo_root, "tests", "r", "testthat", "helper-dodo.R"))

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

# Load one of the small datasets bundled with the repository.
manual_auto_df <- function() {
  auto_path <- file.path(
    manual_repo_root,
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
# tests/r/manual-base/data/ cache (see data/README.md for provenance).
manual_data_path <- function(name) {
  file_name <- if (grepl("\\.dta$", name)) name else paste0(name, ".dta")
  data_dir <- file.path(manual_repo_root, "tests", "r", "manual-base", "data")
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
    manual_repo_root,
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
  res <- run_dodo(script = script_path, workdir = wd, quiet = quiet)
  res$workdir <- wd
  res
}
