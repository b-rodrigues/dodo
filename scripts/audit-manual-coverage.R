#!/usr/bin/env Rscript
# Audit command-level coverage of Stata 19 Base Reference Manual examples
# in tests/r/manual-base/ against local gitignored references/text/*.txt.
#
# Uses exact normalized command matching (after stripping prompts, harmless
# prefix wrappers like capture/quietly/noisily, and harmless options like
# clear/replace/nolog). Extra substantive options (e.g. `welch`) do NOT count
# as covering the command without that option.
#
# Note: this audits command *invocation*, not full output assertion coverage.
# It also reports how many expect_* assertions each test file contains and
# lists test files skipped due to missing local manual text files.
#
# Usage:
#   Rscript scripts/audit-manual-coverage.R
#   Rscript scripts/audit-manual-coverage.R --show-skipped
#   Rscript scripts/audit-manual-coverage.R --fail-below 35
#   Rscript scripts/audit-manual-coverage.R rttest rlogit rpoisson rregress

raw_args <- commandArgs(trailingOnly = TRUE)
show_skipped <- FALSE
fail_below <- NA_real_
args <- character()
i <- 1L
while (i <= length(raw_args)) {
  a <- raw_args[[i]]
  if (a == "--show-skipped") {
    show_skipped <- TRUE
  } else if (a == "--fail-below" && i + 1L <= length(raw_args)) {
    i <- i + 1L
    fail_below <- as.numeric(raw_args[[i]])
    if (is.na(fail_below)) stop("--fail-below requires a numeric percentage")
  } else if (grepl("^--fail-below=", a)) {
    fail_below <- as.numeric(sub("^--fail-below=", "", a))
    if (is.na(fail_below)) stop("--fail-below requires a numeric percentage")
  } else {
    args <- c(args, a)
  }
  i <- i + 1L
}

ref_dir <- "references/text"
test_dir <- "tests/r/manual-base"

if (!dir.exists(ref_dir)) {
  stop("Missing references/text/ — fetch manuals locally with scripts/fetch-stata-manual.sh")
}

# Normalize a Stata command line for exact comparison:
#   - strip leading `.` / `>` / `+` prompts
#   - strip leading execution-quietness wrappers (`capture`, `quietly`, `noisily`)
#   - replace stata-press URLs with bare dataset name
#   - normalize whitespace around `==`, `=`, `,` and strip quotes / `.dta`
#   - drop harmless option-only flags (`clear`, `replace`, `nolog`) after comma
norm_cmd <- function(s) {
  s <- trimws(s)
  s <- sub("^(\\.|>|\\+)\\s*", "", s)
  s <- tolower(s)
  # Strip repeated prefix wrappers (capture / quietly / noisily)
  repeat {
    s2 <- sub("^(capture|cap|quietly|qui|noisily|noi)\\s+", "", s)
    if (identical(s2, s)) break
    s <- s2
  }
  s <- sub("https?://www\\.stata-press\\.com/data/r\\d+/([a-z0-9_]+)", "\\1", s)
  s <- gsub("[\x27\"“”‘’]", "", s)
  s <- sub("\\.dta\\b", "", s)
  s <- gsub("\\s*==\\s*", "==", s)
  s <- gsub("\\s*=\\s*", "=", s)
  s <- gsub("\\s+", " ", s)
  # Split main part and option part at first top-level comma (simple heuristic)
  if (grepl(",", s, fixed = TRUE)) {
    parts <- strsplit(s, ",", fixed = TRUE)[[1]]
    main_p <- trimws(parts[1])
    opt_raw <- trimws(paste(parts[-1], collapse = ","))
    opt_toks <- unlist(strsplit(opt_raw, "\\s+"))
    opt_toks <- opt_toks[nzchar(opt_toks) & !(opt_toks %in% c("clear", "replace", "nolog"))]
    s <- if (length(opt_toks) > 0L) {
      paste0(main_p, ", ", paste(opt_toks, collapse = " "))
    } else {
      main_p
    }
  }
  trimws(s)
}

# Extract `. cmd` lines (joining `> ` continuations) from the Remarks and examples
# section of a pdftotext -layout manual entry.
extract_manual_cmds <- function(path) {
  lines <- readLines(path, warn = FALSE)
  stop_idx <- which(grepl("^\\s*(Stored results|Methods and formulas|References|Acknowledgments|Also see)\\s*$", lines))
  start_idx <- which(grepl("^\\s*(Remarks and examples|Examples)\\s*$", lines))
  s <- if (length(start_idx) > 0L) start_idx[1] else 1L
  e <- if (any(stop_idx > s)) min(stop_idx[stop_idx > s]) - 1L else length(lines)
  if (e < s) return(character())
  seg <- lines[s:e]
  cmds <- character()
  j <- 1L
  while (j <= length(seg)) {
    ln <- seg[j]
    if (grepl("^\\s{3,16}\\.\\s+[A-Za-z#]", ln)) {
      cmd <- sub("^\\s+\\.\\s+", "", ln)
      while (j + 1L <= length(seg) && grepl("^\\s{3,16}>\\s+", seg[j + 1L])) {
        j <- j + 1L
        cmd <- paste(cmd, sub("^\\s+>\\s+", "", seg[j]))
      }
      if (!grepl("^(\\*|//|\\.\\.\\.|\\(output|use https?://www\\.stata-press\\.com/data/r\\d+/\\w+)", trimws(cmd))) {
        cmds <- c(cmds, trimws(cmd))
      }
    }
    j <- j + 1L
  }
  unique(cmds)
}

# Extract command strings from run_manual_example(c(...)) blocks or *_script helper functions,
# and count expect_* calls.
extract_test_info <- function(path) {
  txt <- readLines(path, warn = FALSE)
  cmds <- character()
  in_block <- FALSE
  depth <- 0L
  for (ln in txt) {
    if (grepl("run_manual_example\\(|run_do_string\\(|_script\\s*<-\\s*function", ln)) {
      in_block <- TRUE
      depth <- 0L
    }
    if (in_block) {
      # Stop when a helper function body closes
      m <- gregexpr("([\"'])(?:\\\\.|(?!\\1).)*\\1", ln, perl = TRUE)
      hits <- regmatches(ln, m)[[1]]
      for (h in hits) {
        val <- substr(h, 2L, nchar(h) - 1L)
        val <- gsub("\\\\\"", "\"", val)
        val <- gsub("\\\\'", "'", val)
        val <- gsub("\\\\\\\\", "\\\\", val)
        if (nzchar(trimws(val))) cmds <- c(cmds, val)
      }
      depth <- depth + lengths(regmatches(ln, gregexpr("[({]", ln))) -
        lengths(regmatches(ln, gregexpr("[)}]", ln)))
      if (depth <= 0L && grepl("[)}]", ln)) in_block <- FALSE
    }
  }
  n_expect <- sum(grepl("\\bexpect_[a-z_]+\\s*\\(", txt, perl = TRUE))
  list(cmds = cmds, n_expect = n_expect)
}

test_files <- sort(list.files(test_dir, pattern = "^test-[0-9]+-.*\\.R$", full.names = TRUE))
rows <- list()
skipped_no_ref <- character()
skipped_no_cmd <- character()

for (tf in test_files) {
  base <- basename(tf)
  entry <- sub("^test-[0-9]+-(.*)\\.R$", "\\1", base)
  if (length(args) > 0L && !(entry %in% args)) next
  rpath <- file.path(ref_dir, paste0(entry, ".txt"))
  if (!file.exists(rpath)) {
    skipped_no_ref <- c(skipped_no_ref, entry)
    next
  }
  mcmds <- extract_manual_cmds(rpath)
  mcmds <- mcmds[!grepl("^(use|clear|exit|help|search|about|update|set more|more)\\b", tolower(mcmds))]
  if (length(mcmds) == 0L) {
    skipped_no_cmd <- c(skipped_no_cmd, entry)
    next
  }
  info <- extract_test_info(tf)
  tcmds_norm <- unique(vapply(info$cmds, norm_cmd, character(1)))
  mcmds_norm <- vapply(mcmds, norm_cmd, character(1))
  covered <- mcmds_norm %in% tcmds_norm
  rows[[length(rows) + 1L]] <- list(
    entry = entry,
    file = base,
    covered = sum(covered),
    total = length(mcmds),
    n_expect = info$n_expect,
    missing = mcmds[!covered]
  )
}

if (length(rows) == 0L) {
  cat("No matching manual entries found.\n")
  if (length(skipped_no_ref) > 0L) {
    cat(sprintf("Skipped (no local ref): %d (%s)\n",
                length(skipped_no_ref), paste(skipped_no_ref, collapse = ", ")))
  }
  quit(status = if (!is.na(fail_below)) 1L else 0L)
}

tot_cov <- sum(vapply(rows, `[[`, integer(1), "covered"))
tot_all <- sum(vapply(rows, `[[`, integer(1), "total"))
pct_all <- 100 * tot_cov / tot_all
zero_expect <- vapply(rows, function(r) r$n_expect == 0L, logical(1))

cat(sprintf(
  "Exact normalized command invocation coverage: %d / %d (%.1f%%) across %d entries with local refs\n",
  tot_cov, tot_all, pct_all, length(rows)
))
cat(sprintf(
  "Skipped: %d without local refs | %d with no extractable example commands\n",
  length(skipped_no_ref), length(skipped_no_cmd)
))
if (any(zero_expect)) {
  cat(sprintf(
    "WARNING: %d entries have 0 expect_* assertions: %s\n",
    sum(zero_expect), paste(vapply(rows[zero_expect], `[[`, character(1), "entry"), collapse = ", ")
  ))
}
if (show_skipped && length(skipped_no_ref) > 0L) {
  cat("Skipped entries (missing references/text/<entry>.txt):\n")
  cat("  ", paste(skipped_no_ref, collapse = ", "), "\n", sep = "")
}

if (length(args) > 0L) {
  for (r in rows) {
    cat(sprintf("\n=== %s (%s): %d / %d (assertions: %d) ===\n",
                r$entry, r$file, r$covered, r$total, r$n_expect))
    if (length(r$missing) > 0L) {
      cat("  Missing:\n")
      for (m in r$missing) cat("    - ", m, "\n", sep = "")
    }
  }
} else {
  pct <- vapply(rows, function(r) r$covered / r$total, numeric(1))
  ord <- order(pct, -vapply(rows, `[[`, integer(1), "total"))
  cat("\nLowest coverage entries (top 25):\n")
  for (idx in head(ord, 25L)) {
    r <- rows[[idx]]
    cat(sprintf("  %-32s %3d / %3d (%5.1f%%)  [expect: %2d]\n",
                r$entry, r$covered, r$total, 100 * r$covered / r$total, r$n_expect))
  }
  full <- sum(pct == 1.0)
  zero <- sum(pct == 0.0)
  cat(sprintf("\nFull (100%%): %d entries | Zero (0%%): %d entries | Partial: %d entries\n",
              full, zero, length(rows) - full - zero))
}

if (!is.na(fail_below) && pct_all < fail_below) {
  cat(sprintf("\nFAIL: coverage %.1f%% is below --fail-below %.1f%%\n", pct_all, fail_below))
  quit(status = 1L)
}
