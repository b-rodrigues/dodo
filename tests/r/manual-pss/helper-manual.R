# Shared helpers for Stata 19 Power, Precision, and Sample-Size manual tests.
suppressPackageStartupMessages(library(rhea))

if (!nzchar(Sys.getenv("DODO_NO_PROFILE"))) {
  Sys.setenv(DODO_NO_PROFILE = "1")
}

manual_pss_run <- function(lines, quiet = FALSE, wd = NULL) {
  if (is.null(wd)) {
    wd <- tempfile("dodo-pss-")
    dir.create(wd, recursive = TRUE)
  }
  script <- file.path(wd, "test.do")
  writeLines(lines, script)
  res <- rhea::run_dodo(
    script = script,
    workdir = wd,
    quiet = quiet,
    extra_args = "--allow-gui-noop"
  )
  res$workdir <- wd
  res
}

# Run one or more PSS commands (each element is a complete command line).
run_pss <- function(commands, quiet = FALSE) {
  wd <- tempfile("dodo-pss-")
  dir.create(wd, recursive = TRUE)
  on.exit(unlink(wd, recursive = TRUE), add = TRUE)
  manual_pss_run(commands, quiet = quiet, wd = wd)
}

expect_pss_ok <- function(res) {
  expect_identical(res$status, 0L, info = res$output)
}

expect_pss_output <- function(res, pattern) {
  expect_true(
    any(grepl(pattern, res$lines, perl = TRUE)),
    info = paste(
      "Dodo output did not match manual pattern:", pattern,
      "\n--- Dodo output ---\n", res$output
    )
  )
}

# Extract a numeric scalar reported on a line like `N = 521` or `C*m = 2.0000`.
expect_pss_scalar <- function(res, key, expected, tol = 1e-4) {
  pat <- paste0("^\\s*\\Q", key, "\\E\\s*=\\s*[-0-9.,eE+]+")
  hits <- grep(pat, res$lines, value = TRUE, perl = TRUE)
  expect_true(length(hits) > 0L,
    info = paste("No scalar line for", key, "\n--- Dodo output ---\n", res$output))
  if (length(hits) == 0L) return(invisible(NULL))
  val <- as.numeric(gsub(",", "", sub("^\\s*[^=]+=\\s*", "", hits[[length(hits)]])))
  expect_equal(val, expected, tolerance = tol,
    info = paste("Scalar mismatch for", key, "in output:\n", res$output))
}

# Check a table row containing expected numbers in order (commas stripped).
expect_pss_row <- function(res, row_pattern, expected, tol = 1e-4, rel_tol = 0) {
  hits <- grep(row_pattern, res$lines, value = TRUE, perl = TRUE)
  expect_true(length(hits) > 0L,
    info = paste("No row matched", row_pattern, "\n--- Dodo output ---\n", res$output))
  if (length(hits) == 0L) return(invisible(NULL))
  num_re <- "-?(?:\\d+(?:\\.\\d*)?|\\.\\d+)(?:[eE][+-]?\\d+)?"
  best_ok <- FALSE
  best_msg <- ""
  for (ln in hits) {
    rhs <- sub(row_pattern, "", ln, perl = TRUE)
    rhs <- gsub("(?<=\\d),(?=\\d{3}\\b)", "", rhs, perl = TRUE)
    vals <- as.numeric(regmatches(rhs, gregexpr(num_re, rhs, perl = TRUE))[[1]])
    if (length(vals) < length(expected)) next
    got <- vals[seq_along(expected)]
    diffs <- abs(got - expected)
    limits <- pmax(tol, rel_tol * abs(expected))
    if (all(is.finite(got) & diffs <= limits)) {
      best_ok <- TRUE
      break
    }
    best_msg <- paste("Row mismatch:", ln, "\n got:", paste(got, collapse = ","),
      "\n exp:", paste(expected, collapse = ","))
  }
  expect_true(best_ok, info = paste(best_msg, "\n--- Dodo output ---\n", res$output))
}
