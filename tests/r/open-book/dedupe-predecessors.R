#!/usr/bin/env Rscript
# The open-book package built each continuation script by prepending the *already prepended*
# test.do of its predecessors, so a script such as lmb_9 re-ran its ancestors 2^m times
# (2,985 lines). This rewrites those test.do files so every predecessor's own code appears once,
# in dependency (first-appearance) order. Rewrites in place under
# tests/r/testthat/open-book-oracles. Run once; it refuses to touch already-deduplicated files.
root <- normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])), "..", "..", ".."))
dir <- file.path(root, "tests", "r", "testthat", "open-book-oracles")
pred_re <- "^\\* --- predecessor (\\S+) ---$"
this_re <- "^\\* --- this case (\\S+) ---$"
rd <- function(case) readLines(file.path(dir, case, "test.do"), warn = FALSE)

own_code <- function(case, name) {
  lines <- rd(case)
  m <- grep(this_re, lines); m <- m[sub(this_re, "\\1", lines[m]) == name]
  if (length(m)) return(lines[(max(m) + 1L):length(lines)])
  # base script without predecessors: drop its leading header comments
  start <- which(!grepl("^\\*", lines))[1]
  lines[start:length(lines)]
}
header_of <- function(lines) {
  m <- grep(pred_re, lines)
  if (length(m)) lines[seq_len(m[1] - 1L)] else character()
}

dedupe <- function(group, name) {
  case <- file.path(group, name); lines <- rd(case)
  pm <- grep(pred_re, lines)
  if (!length(pm)) return(invisible(NULL))
  preds <- unique(sub(pred_re, "\\1", lines[pm]))
  if (length(preds) == length(pm)) { cat(sprintf("%-16s already deduplicated\n", name)); return(invisible(NULL)) }
  out <- header_of(lines)
  for (p in c(preds, name)) {
    out <- c(out, sprintf("* --- %s ---", if (p == name) paste(p, "(own code)") else paste("predecessor", p)),
             own_code(file.path(group, p), p))
  }
  writeLines(out, file.path(dir, case, "test.do"))
  cat(sprintf("%-16s %5d -> %4d lines (chain: %s)\n", name, length(lines), length(out), paste(c(preds, name), collapse = " ")))
}

group <- "mixtape_first_edition"
originals <- new.env()
# read all originals first so every case is deduplicated from the untouched chain
targets <- c("castle_3", "lmb_3", "lmb_4", "lmb_5", "lmb_6", "lmb_7", "lmb_8", "lmb_9", "rdd_simulate4")
snap <- lapply(setNames(targets, targets), function(t) rd(file.path(group, t)))
for (t in rev(targets)) dedupe(group, t)  # deepest first so earlier files used as sources stay intact
