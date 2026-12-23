# Reusable helpers for comparing Dodo outputs against Stata ground truth using
# R + haven (ReadStat) + testthat.

repo_root <- function() {
  # Walk upward from current working directory until Cargo.toml is found.
  dir <- normalizePath(getwd(), mustWork = TRUE)
  repeat {
    if (file.exists(file.path(dir, "Cargo.toml"))) {
      return(dir)
    }
    parent <- dirname(dir)
    if (identical(parent, dir)) {
      stop("Could not locate repository root (Cargo.toml not found).")
    }
    dir <- parent
  }
}

dodo_bin <- function() {
  env_bin <- Sys.getenv("DODO_BIN", unset = "")
  if (nzchar(env_bin)) {
    return(normalizePath(env_bin, mustWork = TRUE))
  }

  root <- repo_root()
  candidates <- c(
    file.path(root, "target", "debug", "dodo"),
    file.path(root, "target", "release", "dodo")
  )
  for (path in candidates) {
    if (file.exists(path)) {
      return(normalizePath(path, mustWork = TRUE))
    }
  }

  stop(
    "dodo binary not found. Build it first with `cargo build -p dodo` ",
    "or set the DODO_BIN environment variable."
  )
}

run_dodo <- function(script,
                     workdir,
                     ignore_cd = TRUE,
                     username = NULL,
                     quiet = TRUE,
                     extra_args = character()) {
  bin <- dodo_bin()
  args <- c("run", shQuote(normalizePath(script, mustWork = TRUE)), "--workdir", shQuote(workdir))
  if (isTRUE(ignore_cd)) {
    args <- c(args, "--ignore-cd")
  }
  if (!is.null(username)) {
    args <- c(args, "--username", username)
  }
  if (isTRUE(quiet)) {
    args <- c(args, "--quiet")
  }
  args <- c(args, extra_args)

  out <- suppressWarnings(
    system2(bin, args = args, stdout = TRUE, stderr = TRUE)
  )
  status <- attr(out, "status")
  if (is.null(status)) {
    status <- 0L
  }
  list(
    status = as.integer(status),
    output = paste(out, collapse = "\n"),
    lines = as.character(out)
  )
}

# Run a command-level oracle fixture directory (tests/<command>/<case>/) in an
# isolated temporary working directory so fixture files are never mutated.
run_oracle_case <- function(case_dir,
                            ignore_cd = TRUE,
                            username = NULL,
                            quiet = TRUE) {
  case_dir <- normalizePath(case_dir, mustWork = TRUE)
  input_do <- file.path(case_dir, "input.do")
  if (!file.exists(input_do)) {
    stop("Oracle case is missing input.do: ", input_do)
  }

  workdir <- tempfile("dodo-oracle-")
  dir.create(workdir, recursive = TRUE)

  input_dta <- file.path(case_dir, "input.dta")
  if (file.exists(input_dta)) {
    file.copy(input_dta, file.path(workdir, "input.dta"))
  }

  res <- run_dodo(
    script = input_do,
    workdir = workdir,
    ignore_cd = ignore_cd,
    username = username,
    quiet = quiet
  )
  res$workdir <- workdir
  res
}

# Run an inline Stata .do script in a fresh temp workdir, optionally seeding
# input.dta from an R data.frame. Returns run_dodo() result plus $workdir.
run_do_string <- function(code,
                          input_df = NULL,
                          input_name = "input.dta",
                          ignore_cd = TRUE,
                          username = "dodo",
                          quiet = TRUE) {
  workdir <- tempfile("dodo-test-")
  dir.create(workdir, recursive = TRUE)

  if (!is.null(input_df)) {
    haven::write_dta(input_df, file.path(workdir, input_name))
  }

  script_path <- file.path(workdir, "test.do")
  writeLines(code, script_path)

  res <- run_dodo(
    script = script_path,
    workdir = workdir,
    ignore_cd = ignore_cd,
    username = username,
    quiet = quiet
  )
  res$workdir <- workdir
  res
}

# Compare an actual .dta file against an expected R data.frame (written via haven).
expect_dta_matches_df <- function(actual_path,
                                  expected_df,
                                  tolerance = 0,
                                  check_labels = TRUE,
                                  check_formats = FALSE) {
  expected_path <- tempfile(fileext = ".dta")
  on.exit(unlink(expected_path), add = TRUE)
  haven::write_dta(expected_df, expected_path)
  expect_dta_equal(
    actual_path = actual_path,
    expected_path = expected_path,
    tolerance = tolerance,
    check_labels = check_labels,
    check_formats = check_formats
  )
}

# Logical comparison of two .dta files read independently via haven (ReadStat).
# Returns a character vector of differences (empty when identical).
compare_dta <- function(actual_path,
                        expected_path,
                        tolerance = 0,
                        check_labels = TRUE,
                        check_formats = TRUE) {
  actual <- haven::read_dta(actual_path)
  expected <- haven::read_dta(expected_path)
  diffs <- character()

  if (!identical(dim(actual), dim(expected))) {
    diffs <- c(
      diffs,
      sprintf(
        "Dataset dimensions differ: actual (%d x %d) vs expected (%d x %d)",
        nrow(actual), ncol(actual), nrow(expected), ncol(expected)
      )
    )
  }

  if (!identical(names(actual), names(expected))) {
    diffs <- c(
      diffs,
      sprintf(
        "Variable names or order differ: actual [%s] vs expected [%s]",
        paste(names(actual), collapse = ", "),
        paste(names(expected), collapse = ", ")
      )
    )
    return(diffs)
  }

  if (isTRUE(check_labels)) {
    a_lab <- attr(actual, "label", exact = TRUE)
    e_lab <- attr(expected, "label", exact = TRUE)
    if (!identical(a_lab, e_lab)) {
      diffs <- c(
        diffs,
        sprintf("Dataset label differs: actual %s vs expected %s", deparse1(a_lab), deparse1(e_lab))
      )
    }
  }

  if (nrow(actual) != nrow(expected)) {
    return(diffs)
  }

  for (col_name in names(expected)) {
    a_col <- actual[[col_name]]
    e_col <- expected[[col_name]]

    if (isTRUE(check_labels)) {
      a_vlab <- attr(a_col, "label", exact = TRUE)
      e_vlab <- attr(e_col, "label", exact = TRUE)
      if (!identical(a_vlab, e_vlab)) {
        diffs <- c(
          diffs,
          sprintf(
            "Variable label differs for '%s': actual %s vs expected %s",
            col_name, deparse1(a_vlab), deparse1(e_vlab)
          )
        )
      }

      a_vallab <- attr(a_col, "labels", exact = TRUE)
      e_vallab <- attr(e_col, "labels", exact = TRUE)
      if (!identical(a_vallab, e_vallab)) {
        diffs <- c(diffs, sprintf("Value labels differ for '%s'", col_name))
      }
    }

    if (isTRUE(check_formats)) {
      a_fmt <- attr(a_col, "format.stata", exact = TRUE)
      e_fmt <- attr(e_col, "format.stata", exact = TRUE)
      if (!identical(a_fmt, e_fmt)) {
        diffs <- c(
          diffs,
          sprintf(
            "Stata display format differs for '%s': actual %s vs expected %s",
            col_name, deparse1(a_fmt), deparse1(e_fmt)
          )
        )
      }
    }

    # Strip haven_labelled class to compare underlying values + tagged NAs cleanly.
    a_raw <- haven::zap_labels(a_col)
    e_raw <- haven::zap_labels(e_col)

    if (!identical(is.na(a_raw), is.na(e_raw))) {
      diffs <- c(diffs, sprintf("Missing value positions differ for '%s'", col_name))
      next
    }

    if (is.numeric(e_raw) && is.numeric(a_raw)) {
      if (!identical(haven::na_tag(a_raw), haven::na_tag(e_raw))) {
        diffs <- c(diffs, sprintf("Extended missing value tags (.a..z) differ for '%s'", col_name))
      }
    }

    non_na <- !is.na(e_raw)
    if (is.numeric(e_raw) && is.numeric(a_raw)) {
      a_vals <- as.numeric(a_raw[non_na])
      e_vals <- as.numeric(e_raw[non_na])
      if (tolerance == 0) {
        if (!identical(a_vals, e_vals)) {
          max_diff <- if (length(a_vals) > 0) max(abs(a_vals - e_vals)) else NA_real_
          diffs <- c(
            diffs,
            sprintf("Numeric values differ (exact) for '%s' (max abs diff = %g)", col_name, max_diff)
          )
        }
      } else {
        cmp <- all.equal(a_vals, e_vals, tolerance = tolerance)
        if (!isTRUE(cmp)) {
          diffs <- c(
            diffs,
            sprintf(
              "Numeric values differ beyond tolerance %g for '%s': %s",
              tolerance, col_name, paste(cmp, collapse = "; ")
            )
          )
        }
      }
    } else if (!identical(as.character(a_raw[non_na]), as.character(e_raw[non_na]))) {
      diffs <- c(diffs, sprintf("String/non-numeric values differ for '%s'", col_name))
    }
  }

  diffs
}

# Single-expectation wrapper around compare_dta() for testthat.
expect_dta_equal <- function(actual_path,
                             expected_path,
                             tolerance = 0,
                             check_labels = TRUE,
                             check_formats = TRUE) {
  diffs <- compare_dta(
    actual_path = actual_path,
    expected_path = expected_path,
    tolerance = tolerance,
    check_labels = check_labels,
    check_formats = check_formats
  )
  testthat::expect(
    length(diffs) == 0L,
    paste(c("DTA datasets differ:", paste0("  - ", diffs)), collapse = "\n")
  )
  invisible(diffs)
}

expect_results_json_equal <- function(actual_path, expected_path, tolerance = 0) {
  actual <- jsonlite::fromJSON(actual_path, simplifyVector = TRUE)
  expected <- jsonlite::fromJSON(expected_path, simplifyVector = TRUE)
  if (tolerance == 0) {
    testthat::expect_identical(actual, expected)
  } else {
    testthat::expect_equal(actual, expected, tolerance = tolerance)
  }
}
