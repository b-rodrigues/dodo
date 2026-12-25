# ---------------------------------------------------------------------------
# Drafted by a read-only agent (release C session 10, unit C4, 2026-12-04);
# reviewed and executed by the main session from the repository root, 2026-12-04.
#
# dwlsmv fixture generation -- helper for the single-block ESEM generators
# (gen_esem_data.R, gen_esem_lavaan.R): the closed-class rule of Gate B (ES2,
# docs/notes/esem-release-c/gate-b.md), written independently of any simulation
# or fit, so the same rule judges the DECLARED pattern (tier 1) and lavaan's
# FITTED parameter table (tier 2). Sourced, not run. No package dependencies.
# Its md5 is recorded in both manifests (as 00_common.R's is in
# MANIFEST_rotse_tier1.json); it is not a manifest "file", which are outputs.
# ---------------------------------------------------------------------------
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

# --- class membership, independent of the simulation --------------------------
# pat: m (number of block factors), block_items (item indices), outside (names of
# outside factors), outside_items (named list: factor -> item indices; informational),
# loads (character "y3<-F2", every FITTED free loading of a block item on a block
# factor and of any item on an outside factor), paths ("G<-F1", "G2<-G1"),
# covs (block-outside "F1~~G"), rescovs ("y2~~y5"), fixed_nonzero (character),
# equalities (character).
closed_class <- function(pat) {
  bf <- sprintf("F%d", seq_len(pat$m))
  bi <- sprintf("y%d", pat$block_items)
  of <- pat$outside
  bad <- function(...) stop("closed_class: ", sprintf(...), call. = FALSE)
  ld <- strsplit(pat$loads, "<-", fixed = TRUE)
  ld_item <- vapply(ld, `[`, "", 1); ld_fac <- vapply(ld, `[`, "", 2)
  for (it in bi) {
    k <- sum(ld_item == it & ld_fac %in% bf)
    if (k != pat$m)
      bad("block item %s loads on %d of %d block factors", it, k, pat$m)
  }
  oi <- setdiff(unique(ld_item), bi)
  if (any(ld_item %in% oi & ld_fac %in% bf))
    bad("an outside item loads on a block factor")
  pa <- strsplit(pat$paths, "<-", fixed = TRUE)
  pa_to <- vapply(pa, `[`, "", 1); pa_from <- vapply(pa, `[`, "", 2)
  if (any(pa_to %in% bf)) bad("a path into a block factor (block must be exogenous)")
  cv <- strsplit(pat$covs, "~~", fixed = TRUE)
  cv_a <- vapply(cv, `[`, "", 1); cv_b <- vapply(cv, `[`, "", 2)
  for (g in of) {
    np <- sum(pa_to == g & pa_from %in% bf)
    nc <- sum((cv_a == g & cv_b %in% bf) | (cv_b == g & cv_a %in% bf))
    if (!(np %in% c(0L, pat$m))) bad("outside factor %s has paths from %d of %d block factors", g, np, pat$m)
    if (!(nc %in% c(0L, pat$m))) bad("outside factor %s has covariances with %d of %d block factors", g, nc, pat$m)
    if (np > 0L && nc > 0L) bad("outside factor %s has both paths and covariances with the block (case (e))", g)
  }
  if (length(pat$fixed_nonzero)) bad("block parameter fixed at a nonzero value")
  if (length(pat$equalities))    bad("equality constraint")
  TRUE
}
refused <- function(pat) inherits(try(closed_class(pat), silent = TRUE), "try-error")

# self-test: the rule must refuse each open pattern (a rule that accepts all is no
# rule). Called once by each generator.
esem_selftest_closed_class <- function() {
  base <- list(m = 2, block_items = 1:6, outside = "G",
               loads = c(sprintf("y%d<-F1", 1:6), sprintf("y%d<-F2", 1:6),
                         sprintf("y%d<-G", 7:9)),
               paths = c("G<-F1", "G<-F2"), covs = character(0),
               rescovs = character(0), fixed_nonzero = character(0),
               equalities = character(0))
  stopifnot(isTRUE(closed_class(base)))
  with <- function(...) { x <- base; a <- list(...); x[names(a)] <- a; x }
  stopifnot(
    refused(with(paths = "G<-F1")),                                    # partial paths (b)
    refused(with(covs = c("F1~~G", "F2~~G"))),                         # path and covariance (e)
    refused(with(paths = character(0), covs = "F1~~G")),               # partial covariances (d)
    refused(with(loads = setdiff(base$loads, "y3<-F2"))),              # item on some block factors
    refused(with(paths = c(base$paths, "F1<-G"))),                     # path into the block
    refused(with(fixed_nonzero = "y1<-F1 @ .7")),                      # fixed nonzero
    refused(with(equalities = "G<-F1 == G<-F2")))                      # equality
  invisible(TRUE)
}

# Case names are several characters long, so utf8ToInt() is a vector; the per-case
# seed offset is its SUM. The sums must be distinct or two cases share a seed.
case_sums_distinct <- function(case_names) {
  s <- vapply(case_names, function(nm) sum(utf8ToInt(nm)), numeric(1))
  stopifnot(!anyDuplicated(s))
  invisible(s)
}
