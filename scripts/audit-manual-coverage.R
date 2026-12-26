#!/usr/bin/env Rscript
# Audit command-level coverage of Stata 19 Base Reference Manual examples
# in tests/r/manual-base/ against local gitignored references/text/*.txt.
#
# Usage:
#   Rscript scripts/audit-manual-coverage.R
#   Rscript scripts/audit-manual-coverage.R rttest rlogit rpoisson rregress

args <- commandArgs(trailingOnly = TRUE)
ref_dir <- "references/text"
test_dir <- "tests/r/manual-base"

if (!dir.exists(ref_dir)) {
  stop("Missing references/text/ — fetch manuals locally with scripts/fetch-stata-manual.sh")
}

# Normalize a Stata command line for fuzzy comparison (collapse whitespace, strip
# leading prompt/continuation, drop stata-press URL prefixes in `use`).
norm_cmd <- function(s) {
  s <- trimws(s)
  s <- sub("^(\\.|>|\\+)\\s*", "", s)
  s <- sub("https?://www\\.stata-press\\.com/data/r\\d+/([A-Za-z0-9_]+)", "\"\\1.dta\"", s)
  s <- gsub(",\\s*", ", ", s)
  s <- gsub("\\s+", " ", s)
  s <- gsub("[\x27\"“”‘’]", "", s)
  s <- sub("\\.dta\\b", "", s)
  tolower(trimws(s))
}

# Extract `. cmd` lines (joining `> ` continuations) from the Remarks and examples
# section of a pdftotext -layout manual entry.
extract_manual_cmds <- function(path) {
  lines <- readLines(path, warn = FALSE)
  # Stop at Stored results / Methods and formulas / References
  stop_idx <- which(grepl("^\\s*(Stored results|Methods and formulas|References|Acknowledgments|Also see)\\s*$", lines))
  start_idx <- which(grepl("^\\s*(Remarks and examples|Examples)\\s*$", lines))
  s <- if (length(start_idx) > 0L) start_idx[1] else 1L
  e <- if (any(stop_idx > s)) min(stop_idx[stop_idx > s]) - 1L else length(lines)
  if (e < s) return(character())
  seg <- lines[s:e]
  cmds <- character()
  i <- 1L
  while (i <= length(seg)) {
    ln <- seg[i]
    # Stata manual example prompts sit indented with `. <cmd>`
    if (grepl("^\\s{3,16}\\.\\s+[A-Za-z#]", ln)) {
      cmd <- sub("^\\s+\\.\\s+", "", ln)
      # Join following `> ` continuation lines
      while (i + 1L <= length(seg) && grepl("^\\s{3,16}>\\s+", seg[i + 1L])) {
        i <- i + 1L
        cmd <- paste(cmd, sub("^\\s+>\\s+", "", seg[i]))
      }
      # Drop pure comment / example placeholder / boilerplate use lines
      if (!grepl("^(\\*|//|\\.\\.\\.|\\(output|use https?://www\\.stata-press\\.com/data/r\\d+/\\w+)", trimws(cmd))) {
        # Keep non-trivial Stata commands
        cmds <- c(cmds, trimws(cmd))
      } else if (grepl("^use https?://", trimws(cmd))) {
        # Keep `use` only as context? Exclude from substantive count below.
      }
    }
    i <- i + 1L
  }
  unique(cmds)
}

# Extract command strings from a test-*.R file.
extract_test_cmds <- function(path) {
  txt <- readLines(path, warn = FALSE)
  # Find quoted strings inside run_manual_example(c(...)) blocks
  cmds <- character()
  in_block <- FALSE
  depth <- 0L
  for (ln in txt) {
    if (grepl("run_manual_example\\(", ln)) {
      in_block <- TRUE
      depth <- 0L
    }
    if (in_block) {
      m <- gregexpr("([\"'])(?:\\\\.|(?!\\1).)*\\1", ln, perl = TRUE)
      hits <- regmatches(ln, m)[[1]]
      for (h in hits) {
        val <- substr(h, 2L, nchar(h) - 1L)
        val <- gsub("\\\\\"", "\"", val)
        val <- gsub("\\\\'", "'", val)
        if (nzchar(trimws(val))) cmds <- c(cmds, val)
      }
      depth <- depth + lengths(regmatches(ln, gregexpr("\\(", ln))) -
        lengths(regmatches(ln, gregexpr("\\)", ln)))
      if (depth <= 0L && grepl("\\)", ln)) in_block <- FALSE
    }
  }
  cmds
}

# Check whether a manual command is matched by any command in the test.
# Compares normalized command head + key tokens (ignoring `, clear` or `saving(...)`).
cmd_is_covered <- function(mcmd, tcmds_norm) {
  mc <- norm_cmd(mcmd)
  mc_head <- sub("\\s.*", "", sub(",.*", "", mc))
  mc_toks <- unique(unlist(strsplit(gsub("[,()=]", " ", mc), "\\s+")))
  mc_toks <- mc_toks[nzchar(mc_toks) & !(mc_toks %in% c("clear", "replace", "nolog", "if"))]
  for (tc in tcmds_norm) {
    tc_head <- sub("\\s.*", "", sub(",.*", "", tc))
    if (tc == mc) return(TRUE)
    # Handle exact prefix match when test adds e.g. `clear` or `saving(...)`
    if (tc_head == mc_head) {
      tc_toks <- unique(unlist(strsplit(gsub("[,()=]", " ", tc), "\\s+")))
      if (length(mc_toks) > 0L && all(mc_toks %in% tc_toks)) return(TRUE)
    }
  }
  FALSE
}

test_files <- sort(list.files(test_dir, pattern = "^test-[0-9]+-.*\\.R$", full.names = TRUE))
rows <- list()

for (tf in test_files) {
  base <- basename(tf)
  entry <- sub("^test-[0-9]+-(.*)\\.R$", "\\1", base)
  if (length(args) > 0L && !(entry %in% args)) next
  rpath <- file.path(ref_dir, paste0(entry, ".txt"))
  if (!file.exists(rpath)) next
  mcmds <- extract_manual_cmds(rpath)
  # Filter out pure `use` and `clear` and output-omitted artifacts
  mcmds <- mcmds[!grepl("^(use|clear|exit|help|search|about|update|set more|more)\\b", tolower(mcmds))]
  if (length(mcmds) == 0L) next
  tcmds <- extract_test_cmds(tf)
  tcmds_norm <- vapply(tcmds, norm_cmd, character(1))
  covered <- vapply(mcmds, cmd_is_covered, logical(1), tcmds_norm = tcmds_norm)
  rows[[length(rows) + 1L]] <- list(
    entry = entry,
    file = base,
    covered = sum(covered),
    total = length(mcmds),
    missing = mcmds[!covered]
  )
}

if (length(rows) == 0L) {
  cat("No matching manual entries found.\n")
  quit(status = 0)
}

tot_cov <- sum(vapply(rows, `[[`, integer(1), "covered"))
tot_all <- sum(vapply(rows, `[[`, integer(1), "total"))
cat(sprintf("Manual command coverage: %d / %d (%.1f%%) across %d entries with local refs\n",
            tot_cov, tot_all, 100 * tot_cov / tot_all, length(rows)))

# If specific entries were requested, print full detail including missing commands.
if (length(args) > 0L) {
  for (r in rows) {
    cat(sprintf("\n=== %s (%s): %d / %d ===\n", r$entry, r$file, r$covered, r$total))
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
    cat(sprintf("  %-32s %3d / %3d (%5.1f%%)\n", r$entry, r$covered, r$total, 100 * r$covered / r$total))
  }
  full <- sum(pct == 1.0)
  zero <- sum(pct == 0.0)
  cat(sprintf("\nFull (100%%): %d entries | Zero (0%%): %d entries | Partial: %d entries\n",
              full, zero, length(rows) - full - zero))
}
