# ---------------------------------------------------------------------------
# dwlsmv fixture generation -- tier 3: Mplus 8.10 references for single-block ordinal
# ESEM (release C, unit C4). Specification, fixed before the first run:
# docs/notes/esem-release-c/c4-mplus/tolerances.md (commit 6fec366); alignment rules:
# docs/notes/esem-release-c/c4-alignment.md.
#
# The same six cases as gen_esem_lavaan.R (esem_i, _ii, _iii, _iv, _sh, _rc), each run
# twice: the original item order and the permuted order of that generator's check 2
# (block items reversed, each outside factor's items reversed, a shared item once).
# This file RECORDS what Mplus produced. Whether it agrees with lavaan is the question
# of docs/notes/esem-release-c/c4-mplus/gate_d_compare.R, not of this generator.
#
# Mplus input (explicit item lists everywhere; c1-mplus/finding.md lines 20-24):
#   ESTIMATOR = WLSMV; PARAMETERIZATION = DELTA; ROTATION = GEOMIN (OBLIQUE eps), eps by
#   lavaan's rule (m = 2: 1e-4, m = 3: 1e-3); ROWSTANDARDIZATION = CORRELATION (written
#   out, as the probe's p3 and the c1 runs wrote it; whether it is also Mplus's default
#   is not established here, and tolerances.md says "defaults"); RSTARTS = 30;
#   CONVERGENCE = 1e-7 (owner G2, chosen after measuring; gate-d.md);
#   block "F1-Fm BY <items> (*1);"; each outside factor "G BY first* others; G@1;"
#   (lavaan's std.lv = TRUE: every loading free, variance, or disturbance variance of an
#   endogenous factor, fixed at 1); paths "G ON F1 F2;"; covariances "G WITH F1 F2;";
#   residual covariances "y2 WITH y5;". OUTPUT: TECH1 TECH3;
#   SAVEDATA: RESULTS ARE x.res; TECH3 IS x.t3.
#
# STOPS (tolerances.md, "Generator stops" and "Outcomes per case"). A stop is PER CASE: the
# case gets the outcome "no reference" (status row with the reason, the measured check rows,
# nothing for est/se/vcov, the verbatim reason in the manifest) and the run goes on. Global:
# the self-tests, a missing Mplus executable and a wrong Mplus version.
#   1  output lacks THE MODEL ESTIMATION TERMINATED NORMALLY, contains the
#      standard-errors-could-not-be-computed text or any *** ERROR / *** FATAL ERROR, or
#      the .res / .t3 file is missing;
#   2  any WARNING in the output;
#   3  TECH1 (rotated solution): every item has its tau entries and the expected number
#      of thresholds (categorical, no free NU); the input lines are <= 90 characters;
#   4  mapping: parameter labels from the ROTATED TECH1 numbering, each saved RESULTS
#      value rounds to the printed three-decimal estimate (and S.E.), the square roots of
#      the rotated TECH3 diagonal equal the saved SEs to 1e-6 relative;
#   5  closed_class() on the declared pattern (esem_common.R); the Mplus label set equals
#      the declared set exactly (nothing extra, nothing missing);
#   6  permuted order: after both fits are canonicalised and expressed in the original
#      labels, every estimate, SE and T3 meets |a - b| <= 1e-4 + 1e-3 |b|, original
#      order as b; df exact.
# Alignment (c4-alignment.md): dwlsmv_canon() (copied verbatim from gen_esem_lavaan.R)
# on Mplus's rotated block loadings; the signed permutation acts on exactly the labels
# of point 3 and on the same rows and columns of the TECH3 covariance. The exhaustive
# signed-permutation search is a cross-check only (against lavaan's block loadings in
# the committed fixture, and original vs permuted Mplus fit); a different pick stops.
#
# Environment:
#   DWLSMV_MPLUS_DIAG=1   run every case, print each outcome, and NEVER write a fixture
#                         (the run ends with an error).
#   DWLSMV_MPLUS_KEEP=dir copy each run's .inp/.out/.res/.t3 to dir (also on a stop).
#   MPLUS_EXE             optional path to the Mplus executable.
#
# Output
#   fixtures/expected/mplus_esem.csv       long: case, quantity, label, value
#     est, se    every free parameter, lavaan's label spelling, canonical column order
#     test       T3 (Mplus's WLSMV chi-square), df
#     fit        rmsea, cfi, tli (diagnostics)
#     rot        eps, Q (geomin criterion at Mplus's canonical block rows, raw), N
#     order      index_F<k>, minabs_over_sqrteps (canonical columns)
#     status     reference = 1, or "no reference: <reason>" = 0 (then no est/se/test rows)
#     check      canon_* (signed permutation, key-1 values, margins), search_* (best and
#                second-best max|dLambda|), order_* (permuted-vs-original ratios),
#                perm_T3, perm_df, tech3_se_maxrel, scope_*, n_free*
#   fixtures/expected/mplus_esem_vcov.csv  long: case, row, col, value; lower triangle
#                (incl. diagonal) of the rotated TECH3 covariance in the canonical frame,
#                in lavaan_esem_vcov.csv's parameter order when that file is present
#   fixtures/MANIFEST_mplus_esem.json      versions, settings, md5 of every .inp/.out
#
# Run from the repository root:  Rscript fixtures/generate/gen_esem_mplus.R
# ---------------------------------------------------------------------------
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

source(file.path("fixtures", "generate", "00_common.R"))
source(file.path("fixtures", "generate", "esem_common.R"))
esem_selftest_closed_class()

OUT <- file.path("fixtures", "expected")
MAN <- file.path("fixtures", "MANIFEST_mplus_esem.json")

MPLUS_BANNER <- "Mplus VERSION 8.10"
RSTARTS  <- 30L
# Quasi-Newton derivative convergence criterion. Owner decision G2 (2026-12-04), CHOSEN AFTER
# MEASURING: at Mplus's default 5e-5 case ii stopped at a different point per item order; from 1e-6
# on every order reached one function value (gate-d.md, G3 result). 1e-7 = one decade of margin.
CONV     <- 1e-7
ROWSTD   <- "CORRELATION"
TOL_ABS  <- 1e-4          # tolerances.md, deciding criterion: |a - b| <= 1e-4 + 1e-3 |b|
TOL_REL  <- 1e-3
TOL_T3SE <- 1e-6          # tolerances.md stop 4: sqrt(diag rotated TECH3) vs saved SE, relative
DIAG <- nzchar(Sys.getenv("DWLSMV_MPLUS_DIAG"))
KEEP <- Sys.getenv("DWLSMV_MPLUS_KEEP")
# A failed condition is a per-case STOP (outcome "no reference", tolerances.md "Outcomes per
# case"); only the self-tests, the Mplus executable and a wrong Mplus version stop the run.
chk <- function(ok, what) {
  if (!isTRUE(ok)) stop(what, call. = FALSE)
  invisible(ok)
}
global_stop <- function(msg) stop(structure(class = c("global_stop", "error", "condition"),
                                            list(message = msg, call = NULL)))
sanitize <- function(s) substr(gsub("[,\"\r\n]+", ";", paste(s, collapse = " / ")), 1, 400)
mkrow <- function(nm, q, lab, v)
  data.frame(case = nm, quantity = q, label = lab, value = as.numeric(v), stringsAsFactors = FALSE)
ratio <- function(a, b) abs(a - b) / (TOL_ABS + TOL_REL * abs(b))

# ---------------------------------------------------------------------------------------
# Restated from fixtures/generate/gen_esem_lavaan.R. The chunks below are COPIED
# VERBATIM (source lines named in each comment) and, when this file is run by Rscript,
# compared at run time with the text of gen_esem_lavaan.R (same_as_lavaan_source below):
# drift in either file stops the run.
# ---------------------------------------------------------------------------------------

# --- gen_esem_lavaan.R line 219
eps_rule <- function(m) if (m == 2) 1e-4 else if (m == 3) 1e-3 else 1e-2

# --- gen_esem_lavaan.R lines 227-247 (case table)
blk_loads <- function(items, m) as.vector(outer(sprintf("y%d", items), sprintf("F%d", seq_len(m)),
                                                function(i, f) paste0(i, "<-", f)))
mkcase <- function(file, m, blk, outs, shared = integer(0), paths = character(0),
                   covs = character(0), rescovs = character(0)) {
  loads <- c(blk_loads(blk, m),
             unlist(lapply(names(outs), function(g) sprintf("y%d<-%s", outs[[g]], g))))
  list(file = file, m = m, blk = blk, outs = outs, shared = shared, rescovs = rescovs,
       pat = list(m = m, block_items = blk, outside = names(outs), loads = loads,
                  paths = paths, covs = covs, rescovs = rescovs,
                  fixed_nonzero = character(0), equalities = character(0)))
}
P_I  <- c("G<-F1", "G<-F2")
CASES <- list(
  i   = mkcase("esem_i.csv",   2, 1:6, list(G = 7:9), paths = P_I),
  ii  = mkcase("esem_ii.csv",  3, 1:9, list(G1 = 10:12, G2 = 13:15),
               paths = c("G1<-F1", "G1<-F2", "G1<-F3", "G2<-F1", "G2<-F2", "G2<-F3", "G2<-G1")),
  iii = mkcase("esem_iii.csv", 2, 1:6, list(G = 7:9), covs = c("F1~~G", "F2~~G")),
  iv  = mkcase("esem_iv.csv",  2, 1:6, list(G = 7:9), paths = P_I),
  sh  = mkcase("esem_sh.csv",  2, 1:6, list(G = c(7:9, 4)), shared = 4L, paths = P_I),
  rc  = mkcase("esem_rc.csv",  2, 1:6, list(G = 7:9), covs = c("F1~~G", "F2~~G"),
               rescovs = c("y2~~y5", "y3~~y8")))

# lavaan syntax from the declaration (gen_esem_lavaan.R builds its model text here; this
# file builds the Mplus input from the same declaration, build_inp below)

# --- gen_esem_lavaan.R lines 273-286 (labels)
make_pos <- function(cs) {
  nm <- c(sprintf("F%d", seq_len(cs$m)), names(cs$outs), sprintf("y%d", seq_len(20)))
  setNames(seq_along(nm), nm)
}
lab_of <- function(op, lhs, rhs, pos) {
  if (op == "|")  return(paste0(lhs, "|", rhs))
  if (op == "=~") return(paste0(lhs, "=~", rhs))
  if (op == "~")  return(paste0(lhs, "~", rhs))
  if (op == "~~") {
    k <- c(lhs, rhs); k <- k[order(-pos[k])]
    return(paste0(k[1], "~~", k[2]))
  }
  stop("unexpected free parameter operator: ", op)
}

# --- gen_esem_lavaan.R line 319 (geomin criterion)
geomin_Q <- function(L, eps) sum(exp(rowSums(log(L^2 + eps)) / ncol(L)))

# --- gen_esem_lavaan.R lines 350-356
perms <- function(n) {
  if (n == 1) return(matrix(1L, 1, 1))
  do.call(rbind, lapply(seq_len(n), function(i) {
    sub <- perms(n - 1); rest <- setdiff(seq_len(n), i)
    cbind(i, matrix(rest[sub], nrow(sub)))
  }))
}
fmt17 <- function(x) sprintf("%.17g", x)

# --- dwlsmv's canonical sign and column order (spec Module 12, "Sign and column order") ---
# gen_esem_lavaan.R lines 359-429, verbatim: dwlsmv_canon() and its self-test
# Lb: the block's loadings, rows in the block's own item-list order (shared items included),
# one column per block factor. Phi_bb is reflected and permuted with it.
#  (1) reflect a column whose loading sum is negative (a sum of exactly 0 is NOT reflected);
#  (2) order the columns by exact keys, a later key consulted only when every earlier one is
#      equal: key 1 the index statistic ascending (mean row index of the loadings with
#      |l| >= 0.8 max|l| in the column); key 2 the sum of squared loadings, descending;
#      key 3 the columns item by item from item 1, the larger loading first;
#      key 4 (identical columns) and Gate C's key 5 are never reached here: stop if a pair
#      is identical.
# Returns perm (canonical column k is old column perm[k]), signs (applied to old column
# perm[k]), decided (the key that decided each adjacent pair of the canonical order), key1
# (in canonical order), sums (column sums BEFORE reflection, in the input order), and the
# canonical Lb and Phi. `.mut` switches a deliberate mutation, for the self-test only.
dwlsmv_canon <- function(Lb, Phi_bb = NULL, .mut = "none") {
  m <- ncol(Lb)
  sums <- colSums(Lb)
  refl <- if (.mut == "sign_ge") sums <= 0 else sums < 0     # mutation: zero sum reflected
  sg   <- ifelse(refl, -1, 1)
  L2   <- sweep(Lb, 2, sg, "*")
  key1 <- vapply(seq_len(m), function(j) mean(which(abs(L2[, j]) >= 0.8 * max(abs(L2[, j])))), numeric(1))
  key2 <- colSums(L2^2)
  # returns c(-1 or +1, deciding key): -1 when column a comes first
  cmp <- function(a, b) {
    k1 <- if (.mut == "key1desc") -1 else 1                   # mutation: key 1 descending
    if (key1[a] != key1[b]) return(c(if (k1 * key1[a] < k1 * key1[b]) -1 else 1, 1))
    if (key2[a] != key2[b]) return(c(if (key2[a] > key2[b]) -1 else 1, 2))
    d <- which(L2[, a] != L2[, b])
    if (length(d)) return(c(if (L2[d[1], a] > L2[d[1], b]) -1 else 1, 3))
    stop("dwlsmv_canon: two block columns are identical (key 4); not reachable here")
  }
  ord <- seq_len(m)                                           # insertion sort with the exact comparator
  if (m > 1) for (i in 2:m) {
    j <- i
    while (j > 1 && cmp(ord[j], ord[j - 1])[1] < 0) { t <- ord[j]; ord[j] <- ord[j - 1]; ord[j - 1] <- t; j <- j - 1 }
  }
  decided <- if (m > 1) vapply(seq_len(m - 1), function(k) cmp(ord[k], ord[k + 1])[2], numeric(1)) else numeric(0)
  signs <- sg[ord]
  list(perm = ord, signs = signs, decided = decided, key1 = key1[ord], sums = sums,
       L = L2[, ord, drop = FALSE],
       Phi = if (is.null(Phi_bb)) NULL else Phi_bb[ord, ord, drop = FALSE] * outer(signs, signs))
}
# self-test: exact expected mappings, and each mutated rule must give a different answer
# on at least one test (so a rule that ignored key 1's direction or the zero-sum case fails)
dwlsmv_canon_selftest <- function() {
  tests <- list(
    # negative-sum column is reflected; key 1 (2 vs 5) keeps the order
    list(L = cbind(c(-.7, -.6, -.1, 0, 0, 0), c(0, 0, 0, .7, .7, .6)), perm = c(1, 2), signs = c(1, 1) * c(-1, 1), by = 1),
    # key 1 ties (1.5 and 1.5), key 2 decides (1.36 < 1.64): the second column first
    list(L = cbind(c(.8, .8, .2, .2), c(.9, .9, .1, .1)), perm = c(2, 1), signs = c(1, 1), by = 2),
    # key 1 and key 2 tie (exactly, binary fractions), key 3 decides at item 3 (.25 > .125)
    list(L = cbind(c(.5, .5, .125, .25), c(.5, .5, .25, .125)), perm = c(2, 1), signs = c(1, 1), by = 3),
    # a column summing to exactly 0 is not reflected
    list(L = cbind(c(.5, -.5, 0, 0), c(0, 0, .5, .5)), perm = c(1, 2), signs = c(1, 1), by = 1),
    # key 1 puts the later-item column second even though it is listed first
    list(L = cbind(c(0, 0, .7, .7), c(.7, .7, 0, 0)), perm = c(2, 1), signs = c(1, 1), by = 1))
  differs <- c(key1desc = FALSE, sign_ge = FALSE)
  for (t in tests) {
    r <- dwlsmv_canon(t$L)
    stopifnot(identical(as.integer(r$perm), as.integer(t$perm)), identical(unname(r$signs), unname(t$signs)),
              all(r$decided == t$by))
    for (mu in names(differs)) {
      rm <- dwlsmv_canon(t$L, .mut = mu)
      if (!identical(as.integer(rm$perm), as.integer(r$perm)) || !identical(unname(rm$signs), unname(r$signs)))
        differs[[mu]] <- TRUE
    }
  }
  stopifnot(all(differs))
  invisible(TRUE)
}
dwlsmv_canon_selftest()

# --- run-time proof that the restated chunks equal gen_esem_lavaan.R's text -----------------
src_chunk <- function(lines, name, nlines = NA) {
  s <- grep(paste0("^", name, " <- function"), lines)
  if (length(s) != 1L) stop("src_chunk: '", name, "' found ", length(s), " times")
  e <- if (!is.na(nlines)) s + nlines - 1L else s - 1L + which(lines[s:length(lines)] == "}")[1]
  lines[s:e]
}
src_between <- function(lines, from_rx, to_rx) {
  s <- grep(from_rx, lines); e <- grep(to_rx, lines)
  if (length(s) != 1L || length(e) != 1L) stop("src_between: anchors not unique")
  z <- lines[s:(e - 1L)]
  z[nzchar(trimws(z))]
}
same_as_lavaan_source <- function() {
  me <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  if (is.na(me) || !file.exists(me)) {
    cat("NOTE: not run by Rscript --file; restated chunks NOT compared with gen_esem_lavaan.R\n")
    return(invisible(FALSE))
  }
  L1 <- readLines(file.path("fixtures", "generate", "gen_esem_lavaan.R"), warn = FALSE)
  L2 <- readLines(me, warn = FALSE)
  nl <- c(eps_rule = 1L, blk_loads = 2L, mkcase = NA, make_pos = NA, lab_of = NA, geomin_Q = 1L,
          perms = NA, dwlsmv_canon = NA, dwlsmv_canon_selftest = NA)
  for (nm in names(nl)) {
    if (!identical(src_chunk(L1, nm, nl[[nm]]), src_chunk(L2, nm, nl[[nm]])))
      stop("restated chunk '", nm, "' differs from gen_esem_lavaan.R; re-copy it verbatim")
  }
  if (!identical(src_between(L1, "^P_I +<-", "^# lavaan syntax from the declaration"),
                 src_between(L2, "^P_I +<-", "^# lavaan syntax from the declaration")))
    stop("the restated case table differs from gen_esem_lavaan.R; re-copy it verbatim")
  invisible(TRUE)
}
same_as_lavaan_source()

# agreement search over all m! x 2^m signed permutations; a CROSS-CHECK only (restated
# from gen_esem_lavaan.R lines 663-673, with m taken from the matrices)
agreement_search <- function(Lr, Lp) {
  m <- ncol(Lr)
  pm <- perms(m); sg <- expand.grid(rep(list(c(1, -1)), m))
  cand <- list(); d <- numeric(0)
  for (ip in seq_len(nrow(pm))) for (is in seq_len(nrow(sg))) {
    prm <- pm[ip, ]; s <- unname(unlist(sg[is, ]))
    d <- c(d, max(abs(Lr - sweep(Lp[, prm, drop = FALSE], 2, s, "*"))))
    cand[[length(d)]] <- list(prm = as.integer(prm), s = s)
  }
  o <- order(d)
  list(best = cand[[o[1]]], d_best = d[o[1]], d_second = d[o[2]])
}

# permuted order of check 2 (gen_esem_lavaan.R lines 558-562)
perm_order <- function(cs, np) {
  blk_p  <- rev(cs$blk)
  outs_p <- lapply(cs$outs, rev)
  ord_p  <- c(blk_p, unlist(outs_p, use.names = FALSE))
  ord_p  <- ord_p[!duplicated(ord_p)]                       # a shared item appears once
  stopifnot(setequal(ord_p, seq_len(np)))
  list(blk = blk_p, outs = outs_p, vo = ord_p)
}

# ---------------------------------------------------------------------------------------
# Mplus input
# ---------------------------------------------------------------------------------------
# a statement that may span lines (Mplus ends it at the semicolon); every line <= 90 chars
wrap_stmt <- function(head, items, final = ";", width = 84) {
  toks <- if (identical(final, ";")) { z <- items; z[length(z)] <- paste0(z[length(z)], ";"); z }
          else c(items, final)
  out <- character(0); cur <- head
  for (tk in toks) {
    if (nchar(cur) + 1L + nchar(tk) > width) { out <- c(out, cur); cur <- paste0("      ", tk) }
    else cur <- paste(cur, tk)
  }
  c(out, cur)
}
# vo: variables in USEVARIABLES order; blk_order / outs_order: the item order inside each BY
build_inp <- function(cs, nm, tag, np, vo, blk_order, outs_order, eps) {
  m <- cs$m; pat <- cs$pat; ys <- function(ix) sprintf("y%d", ix)
  base <- sprintf("esem_%s_%s", nm, tag)
  L <- c(sprintf("TITLE: dwlsmv C4 tier 3 case %s order %s", nm, tag),
         sprintf("DATA: FILE IS esem_%s.dat;", nm),
         "VARIABLE:",
         wrap_stmt("  NAMES =", ys(seq_len(np))),
         wrap_stmt("  USEVARIABLES =", ys(vo)),
         wrap_stmt("  CATEGORICAL =", ys(vo)),
         "ANALYSIS:",
         "  ESTIMATOR = WLSMV;",
         "  PARAMETERIZATION = DELTA;",
         sprintf("  ROTATION = GEOMIN (OBLIQUE %s);", format(eps, scientific = FALSE)),
         sprintf("  ROWSTANDARDIZATION = %s;", ROWSTD),
         sprintf("  RSTARTS = %d;", RSTARTS),
         sprintf("  CONVERGENCE = %s;", format(CONV, scientific = FALSE)),
         "MODEL:",
         wrap_stmt(sprintf("  F1-F%d BY", m), ys(blk_order), final = "(*1);"))
  for (g in names(outs_order)) {
    it <- ys(outs_order[[g]]); it[1] <- paste0(it[1], "*")      # first loading freed
    L <- c(L, wrap_stmt(sprintf("  %s BY", g), it), sprintf("  %s@1;", g))
  }
  if (length(pat$paths)) {
    pa <- strsplit(pat$paths, "<-", fixed = TRUE)
    to <- vapply(pa, `[`, "", 1); fr <- vapply(pa, `[`, "", 2)
    for (g in unique(to)) L <- c(L, wrap_stmt(sprintf("  %s ON", g), fr[to == g]))
  }
  if (length(pat$covs)) {
    cv <- strsplit(pat$covs, "~~", fixed = TRUE)
    a <- vapply(cv, `[`, "", 1); b <- vapply(cv, `[`, "", 2)   # "F1~~G": block first
    for (g in unique(b)) L <- c(L, wrap_stmt(sprintf("  %s WITH", g), a[b == g]))
  }
  for (r in pat$rescovs) {
    z <- strsplit(r, "~~", fixed = TRUE)[[1]]
    L <- c(L, sprintf("  %s WITH %s;", z[1], z[2]))
  }
  L <- c(L, "OUTPUT: TECH1 TECH3;", "SAVEDATA:",
         sprintf("  RESULTS ARE %s.res;", base), sprintf("  TECH3 IS %s.t3;", base))
  if (any(nchar(L) > 90)) stop("Mplus input line longer than 90 characters: ", L[nchar(L) > 90][1])
  list(lines = L, base = base)
}

# ---------------------------------------------------------------------------------------
# Mplus output parsers
# ---------------------------------------------------------------------------------------
kv <- function(lines, key) {
  ix <- grep(paste0("^\\s*", key, "\\s{2,}"), lines)
  if (length(ix) != 1L) stop("output: '", key, "' found ", length(ix), " times in the summary")
  trimws(sub(paste0("^\\s*", key, "\\s+"), "", lines[ix]))
}
num_tok <- function(line, k) as.numeric(sub("\\*$", "", strsplit(trimws(line), "\\s+")[[1]][k]))
printed_fit <- function(lines) {
  i <- grep("^Chi-Square Test of Model Fit\\s*$", lines)[1]
  if (is.na(i)) stop("output: no 'Chi-Square Test of Model Fit' block")
  at <- function(from, rx) from - 1L + grep(rx, lines[from:length(lines)])[1]
  jv <- at(i, "^\\s+Value\\s"); jd <- at(i, "^\\s+Degrees of Freedom\\s")
  jr <- grep("^RMSEA \\(Root Mean Square", lines)[1]
  je <- at(jr, "^\\s+Estimate\\s")
  jc <- at(1L, "^\\s+CFI\\s+[0-9]"); jt <- at(1L, "^\\s+TLI\\s+[0-9]")
  jn <- grep("^Number of Free Parameters\\s", lines)[1]
  list(chi = num_tok(lines[jv], 2), df = num_tok(lines[jd], 4), rmsea = num_tok(lines[je], 2),
       cfi = num_tok(lines[jc], 2), tli = num_tok(lines[jt], 2), nfree = num_tok(lines[jn], 5))
}

# nm_of: Mplus upper-cases names; return lavaan's spelling
make_nm_of <- function(cs) {
  facs <- c(sprintf("F%d", seq_len(cs$m)), names(cs$outs))
  mp <- setNames(facs, toupper(facs))
  function(x) {
    if (grepl("^Y[0-9]+$", x)) return(tolower(x))
    if (x %in% names(mp)) return(unname(mp[x]))
    stop("unrecognised variable name in Mplus output: ", x)
  }
}

# TECH1, ROTATED solution, PARAMETER SPECIFICATION: parameter numbers by matrix element.
# Layout (c1-mplus a_path_all_o1.out, f_shared_cov_o1.out): matrix name alone on a line,
# a header of column names, a line of underscores, then rows "<label> <numbers>" (vector
# matrices TAU, NU, ALPHA: one line of numbers, no label); long matrices repeat in column
# blocks; PSI and THETA print the lower triangle only; 0 = fixed. Numbering runs TAU,
# (NU), LAMBDA, (THETA), (ALPHA), BETA, PSI in the files seen; here every number is
# taken from the file, so the order is not assumed.
tech1_rotated <- function(lines, cs, pos, allow_diag = FALSE) {
  nm_of <- make_nm_of(cs)
  i0 <- grep("TECHNICAL 1 OUTPUT FOR THE ROTATED SOLUTION", lines, fixed = TRUE)
  if (length(i0) != 1L) stop("TECH1: the rotated-solution heading found ", length(i0), " times")
  rest <- lines[(i0 + 1L):length(lines)]
  s <- grep("^\\s+PARAMETER SPECIFICATION\\s*$", rest)[1]
  e <- grep("^\\s+STARTING VALUES\\s*$", rest)[1]
  if (is.na(s) || is.na(e) || e <= s) stop("TECH1: PARAMETER SPECIFICATION / STARTING VALUES not found")
  rest <- rest[(s + 1L):(e - 1L)]
  known <- c("TAU", "NU", "LAMBDA", "THETA", "ALPHA", "BETA", "PSI")
  vec <- c("TAU", "NU", "ALPHA")
  st <- 0L; mn <- NA_character_; cn <- character(0)
  ent <- list(); rown <- NA_character_
  for (L in rest) {
    blank <- !nzchar(trimws(L))
    if (st == 0L) {
      if (blank) next
      mn <- trimws(L)
      if (!(mn %in% known)) stop("TECH1: unrecognised matrix '", mn, "' in the rotated specification")
      st <- 1L; next
    }
    if (st == 1L) { cn <- strsplit(trimws(L), "\\s+")[[1]]; st <- 2L; next }
    if (st == 2L) { if (!grepl("^\\s*_+", L)) stop("TECH1: expected the underscore line after ", mn); st <- 3L; next }
    if (blank) { st <- 0L; next }
    tk <- strsplit(trimws(L), "\\s+")[[1]]
    if (mn %in% vec) { rown <- NA_character_; val <- tk } else { rown <- tk[1]; val <- tk[-1] }
    if (length(val) > length(cn)) stop("TECH1: row with more numbers than columns in ", mn)
    v <- suppressWarnings(as.numeric(val))
    if (anyNA(v)) stop("TECH1: non-numeric entry in ", mn, ": ", L)
    for (j in seq_along(v)) ent[[length(ent) + 1L]] <- list(mn = mn, row = rown, col = cn[j], num = v[j])
  }
  if (st == 1L || st == 2L) stop("TECH1: truncated matrix ", mn)
  d <- data.frame(mn = vapply(ent, `[[`, "", "mn"), row = vapply(ent, function(z) z$row, ""),
                  col = vapply(ent, `[[`, "", "col"), num = vapply(ent, `[[`, 0, "num"),
                  stringsAsFactors = FALSE)
  d <- d[d$num != 0, , drop = FALSE]
  if (any(d$num != round(d$num)) || anyDuplicated(d$num))
    stop("TECH1: parameter numbers are not distinct integers (an equality or tie?)")
  if (any(d$mn %in% c("NU", "ALPHA"))) stop("TECH1: a free NU or ALPHA (item or factor mean) in the rotated solution")
  op <- lhs <- rhs <- character(nrow(d))
  for (i in seq_len(nrow(d))) {
    z <- d[i, ]
    if (z$mn == "TAU") {
      mt <- regmatches(z$col, regexec("^(Y[0-9]+)\\$([0-9]+)$", z$col))[[1]]
      if (length(mt) != 3L) stop("TECH1: unreadable threshold name ", z$col)
      op[i] <- "|"; lhs[i] <- nm_of(mt[2]); rhs[i] <- paste0("t", mt[3])
    } else if (z$mn == "LAMBDA") {
      op[i] <- "=~"; lhs[i] <- nm_of(z$col); rhs[i] <- nm_of(z$row)          # factor =~ item
    } else if (z$mn == "BETA") {
      op[i] <- "~"; lhs[i] <- nm_of(z$row); rhs[i] <- nm_of(z$col)           # outcome ~ predictor
    } else if (z$mn %in% c("PSI", "THETA")) {
      if (z$row == z$col && !allow_diag) stop("TECH1: a free diagonal element of ", z$mn, " (", z$row,
                               "); the declared pattern has none")
      op[i] <- "~~"; lhs[i] <- nm_of(z$row); rhs[i] <- nm_of(z$col)
    }
  }
  d$op <- op; d$lhs <- lhs; d$rhs <- rhs
  d$label <- unname(mapply(lab_of, d$op, d$lhs, d$rhs, MoreArgs = list(pos = pos)))
  d <- d[order(d$num), , drop = FALSE]; rownames(d) <- NULL
  if (!identical(as.numeric(d$num), as.numeric(seq_len(nrow(d)))))
    stop("TECH1: parameter numbers 1..", nrow(d), " are not contiguous in the rotated solution")
  if (anyDuplicated(d$label)) stop("TECH1: duplicated label ", d$label[anyDuplicated(d$label)])
  d[, c("num", "mn", "op", "lhs", "rhs", "label")]
}

# MODEL RESULTS as printed (three decimals): label, estimate, S.E. of every free parameter
printed_results <- function(lines, cs, pos, skip_fixed = FALSE) {
  nm_of <- make_nm_of(cs)
  i0 <- grep("^MODEL RESULTS\\s*$", lines)
  if (length(i0) != 1L) stop("output: MODEL RESULTS found ", length(i0), " times")
  k <- grep("^(QUALITY OF NUMERICAL RESULTS|R-SQUARE|TECHNICAL|STANDARDIZED)", lines[(i0 + 1L):length(lines)])[1]
  seg <- lines[(i0 + 1L):(i0 + k - 1L)]
  num <- "(-?[0-9]+\\.[0-9]+)"
  rx_data <- paste0("^\\s+(\\S+)\\s+", num, "\\s+", num, "\\s+", num, "\\s+", num, "\\s*$")
  sec <- NA_character_; hl <- NA_character_
  labs <- character(0); est <- numeric(0); se <- numeric(0)
  for (L in seg) {
    if (!nzchar(trimws(L)) || grepl("Two-Tailed|Estimate\\s+S\\.E\\.", L)) next
    h <- regmatches(L, regexec("^\\s*(\\S+)\\s+(BY|ON|WITH)\\s*$", L))[[1]]
    if (length(h) == 3L) { sec <- h[3]; hl <- h[2]; next }
    if (grepl("^\\s*Thresholds\\s*$", L)) { sec <- "THR"; next }
    if (grepl("^\\s*(Residual )?Variances\\s*$", L)) { sec <- "VAR"; next }
    d <- regmatches(L, regexec(rx_data, L))[[1]]
    if (length(d) != 6L) stop("MODEL RESULTS: unrecognised line: ", L)
    if (is.na(sec)) stop("MODEL RESULTS: data line before any section: ", L)
    e <- as.numeric(d[3]); s <- as.numeric(d[4]); tt <- as.numeric(d[5])
    fixed <- (tt == 999 && s == 0)
    if (sec == "VAR") { if (!fixed && !skip_fixed) stop("MODEL RESULTS: a free variance is printed: ", L); next }
    if (fixed && skip_fixed) next
    if (fixed) stop("MODEL RESULTS: a fixed parameter in section ", sec, ": ", L)
    lab <- switch(sec,
      THR  = { mt <- regmatches(d[2], regexec("^(Y[0-9]+)\\$([0-9]+)$", d[2]))[[1]]
               paste0(nm_of(mt[2]), "|t", mt[3]) },
      BY   = paste0(nm_of(hl), "=~", nm_of(d[2])),
      ON   = paste0(nm_of(hl), "~", nm_of(d[2])),
      WITH = lab_of("~~", nm_of(hl), nm_of(d[2]), pos))
    labs <- c(labs, lab); est <- c(est, e); se <- c(se, s)
  }
  if (anyDuplicated(labs)) stop("MODEL RESULTS: duplicated label ", labs[anyDuplicated(labs)])
  data.frame(label = labs, est = est, se = se, stringsAsFactors = FALSE)
}

# lower triangle stored row-wise (main_compare.R, from the probe): matrix from a vector
lt_matrix <- function(v, n) {
  stopifnot(length(v) == n * (n + 1) / 2)
  M <- matrix(0, n, n); M[upper.tri(M, diag = TRUE)] <- v
  M <- t(M); M[upper.tri(M)] <- t(M)[upper.tri(M)]
  M
}

# ---------------------------------------------------------------------------------------
# Running Mplus
# ---------------------------------------------------------------------------------------
mplus_exe <- Sys.getenv("MPLUS_EXE")
if (!nzchar(mplus_exe)) mplus_exe <- Sys.which("Mplus")
if (!nzchar(mplus_exe)) {
  cand <- "C:/Program Files/Mplus/Mplus.exe"
  if (file.exists(cand)) mplus_exe <- cand
}
if (!nzchar(mplus_exe) || !file.exists(mplus_exe))
  stop("Mplus executable not found (set MPLUS_EXE). Tier 3 is optional; tiers 1 and 2 do not need it.")
WORK <- file.path(tempdir(), "dwlsmv_mplus_esem")
dir.create(WORK, showWarnings = FALSE, recursive = TRUE)
KEEP_ABS <- ""
if (nzchar(KEEP)) {
  dir.create(KEEP, showWarnings = FALSE, recursive = TRUE)
  KEEP_ABS <- normalizePath(KEEP)
}

run_mplus <- function(base) {
  owd <- setwd(WORK); on.exit(setwd(owd), add = TRUE)
  unlink(paste0(base, c(".out", ".res", ".t3")))                # never read a stale output
  status <- system2(mplus_exe, paste0(base, ".inp"), stdout = TRUE, stderr = TRUE)
  if (nzchar(KEEP_ABS))
    for (x in c(".inp", ".out", ".res", ".t3"))
      if (file.exists(paste0(base, x))) file.copy(paste0(base, x), file.path(KEEP_ABS, paste0(base, x)), overwrite = TRUE)
  invisible(status)
}

# One Mplus run, with stops 1-4. Returns the parsed solution in Mplus's own frame.
run_one <- function(cs, nm, tag, dat, vo, blk_order, outs_order, eps, decl) {
  m <- cs$m; N <- nrow(dat); np <- ncol(dat); pos <- make_pos(cs)
  nthr <- vapply(dat, function(v) length(unique(v)) - 1L, integer(1))
  inp <- build_inp(cs, nm, tag, np, vo, blk_order, outs_order, eps)
  writeLines(inp$lines, file.path(WORK, paste0(inp$base, ".inp")))
  status <- run_mplus(inp$base)
  fo <- file.path(WORK, paste0(inp$base, ".out")); fr <- file.path(WORK, paste0(inp$base, ".res"))
  f3 <- file.path(WORK, paste0(inp$base, ".t3"))
  if (!file.exists(fo))
    stop("Mplus produced no output for ", inp$base, ". Console tail:\n", paste(utils::tail(status, 10), collapse = "\n"))
  lines <- readLines(fo, warn = FALSE)
  txt <- gsub("\\s+", " ", paste(lines, collapse = " "))
  tag_ <- sprintf("case %s order %s: ", nm, tag)
  # stop 1
  if (!identical(trimws(lines[1]), MPLUS_BANNER)) global_stop(paste0(tag_, "banner is '", lines[1], "', expected '", MPLUS_BANNER, "'"))
  if (!grepl("THE MODEL ESTIMATION TERMINATED NORMALLY", txt, fixed = TRUE)) stop(tag_, "estimation did not terminate normally")
  if (grepl("STANDARD ERRORS OF THE MODEL PARAMETER ESTIMATES COULD NOT BE COMPUTED", txt, fixed = TRUE))
    stop(tag_, "Mplus could not compute standard errors (non-identified?)")
  if (grepl("\\*\\*\\* (FATAL )?ERROR", txt)) stop(tag_, "the output contains an ERROR: ", grep("\\*\\*\\* (FATAL )?ERROR", lines, value = TRUE)[1])
  if (!file.exists(fr) || !file.exists(f3)) stop(tag_, "the saved RESULTS or TECH3 file is missing")
  # stop 2
  if (any(grepl("WARNING", lines, ignore.case = TRUE)))
    stop(tag_, "the output contains a WARNING: ", paste(grep("WARNING", lines, ignore.case = TRUE, value = TRUE), collapse = " | "))
  # settings as printed
  stopifnot(identical(kv(lines, "Estimator"), "WLSMV"), identical(kv(lines, "Rotation"), "GEOMIN"),
            identical(kv(lines, "Type of rotation"), "OBLIQUE"),
            identical(kv(lines, "Row standardization"), ROWSTD),
            identical(kv(lines, "Parameterization"), "DELTA"),
            as.integer(kv(lines, "Number of observations")) == N,
            as.integer(kv(lines, "Number of random starts")) == RSTARTS)
  conv_p <- as.numeric(sub("D", "E", kv(lines, "Convergence criterion"), fixed = TRUE))
  stopifnot(abs(conv_p - CONV) <= 1e-9 * CONV)
  eps_p <- as.numeric(sub("D", "E", kv(lines, "Epsilon value"), fixed = TRUE))
  stopifnot(abs(eps_p - eps) <= 1e-9 * eps)
  summ <- paste(trimws(gsub("\\s+", " ", lines[grep("^Estimator\\s", lines):grep("^Link\\s", lines)])), collapse = " | ")
  # stop 3 and stop 4: rotated TECH1 numbering
  par <- tech1_rotated(lines, cs, pos)
  tau <- par[par$op == "|", ]
  per_item <- table(factor(tau$lhs, levels = sprintf("y%d", seq_len(np))))
  stopifnot(identical(as.integer(per_item), as.integer(nthr)))            # every item categorical, expected thresholds
  n <- nrow(par)
  stopifnot(setequal(par$label, decl), n == length(decl))                  # stop 5: label set = declared set
  res <- scan(fr, quiet = TRUE)
  stopifnot(length(res) == 2 * n + 13)
  pf <- printed_fit(lines)
  tail_ <- res[(2 * n + 1):length(res)]
  hit <- which(abs(tail_ - pf$chi) <= 5e-4 + 1e-9)
  if (!identical(hit, 2L)) stop(tag_, "could not locate the chi-square at its expected place in the RESULTS tail (candidates ",
                                paste(hit, collapse = ","), ")")
  stopifnot(tail_[1] == pf$nfree, tail_[3] == pf$df,
            abs(tail_[5] - pf$cfi) <= 5e-4 + 1e-9, abs(tail_[6] - pf$tli) <= 5e-4 + 1e-9,
            abs(tail_[7] - pf$rmsea) <= 5e-4 + 1e-9)
  est <- res[par$num]; se <- res[n + par$num]; names(est) <- names(se) <- par$label
  pr <- printed_results(lines, cs, pos)
  stopifnot(setequal(pr$label, par$label), nrow(pr) == n)
  k <- match(pr$label, par$label)
  bad <- which(abs(est[k] - pr$est) > 0.5e-3 + 1e-9 | abs(se[k] - pr$se) > 0.5e-3 + 1e-9)
  if (length(bad)) stop(tag_, "RESULTS position does not round to the printed estimate/S.E. for: ",
                        paste(pr$label[bad], collapse = ", "))
  t3 <- scan(f3, quiet = TRUE); nu <- pf$nfree
  if (length(t3) != nu * (nu + 1) / 2 + n * (n + 1) / 2)
    stop(tag_, "TECH3 file length ", length(t3), " is not unrotated (", nu, ") plus rotated (", n, ") lower triangles")
  V <- lt_matrix(t3[(nu * (nu + 1) / 2 + 1):length(t3)], n)
  dimnames(V) <- list(par$label, par$label)
  t3se <- max(abs(sqrt(diag(V)) - se) / se)
  if (!isTRUE(t3se < TOL_T3SE)) stop(tag_, "sqrt(diag(rotated TECH3)) differs from the saved SE by ", t3se, " (relative)")
  list(par = par, est = est, se = se, V = V, T3 = tail_[2], df = tail_[3], rmsea = tail_[7],
       cfi = tail_[5], tli = tail_[6], nfree_unrot = nu, t3se = t3se, summary = summ,
       md5 = c(inp = unname(tools::md5sum(file.path(WORK, paste0(inp$base, ".inp")))),
               out = unname(tools::md5sum(fo))), base = inp$base)
}

# ---------------------------------------------------------------------------------------
# Alignment (c4-alignment.md points 1, 3, 4, 5)
# ---------------------------------------------------------------------------------------
blk_L <- function(est, cs) {
  bn <- sprintf("y%d", cs$blk); fn <- sprintf("F%d", seq_len(cs$m))
  L <- matrix(NA_real_, length(bn), cs$m, dimnames = list(bn, fn))
  for (k in seq_len(cs$m)) for (i in seq_along(bn)) L[i, k] <- unname(est[paste0(fn[k], "=~", bn[i])])
  stopifnot(!anyNA(L)); L
}
blk_Phi <- function(est, cs, pos) {
  fn <- sprintf("F%d", seq_len(cs$m)); P <- diag(cs$m)
  if (cs$m > 1) for (k in 2:cs$m) for (l in 1:(k - 1))
    P[k, l] <- P[l, k] <- unname(est[lab_of("~~", fn[k], fn[l], pos)])
  P
}
# relabel the labels of one fit into the canonical frame: the signed permutation acts on
# EXACTLY the parameters that involve a block factor; every other label maps to itself,
# sign +1 (asserted). Restated from gen_esem_lavaan.R lines 696-722 (map_params).
map_params <- function(par, prm, s, cs, pos) {
  m <- cs$m; fn <- sprintf("F%d", seq_len(m)); bn <- sprintf("y%d", cs$blk)
  is_blk <- function(v) grepl("^F[0-9]+$", v)
  map_name <- function(v) if (is_blk(v)) sprintf("F%d", prm[as.integer(sub("^F", "", v))]) else v
  sign_of <- function(nms) { z <- 1; for (v in nms) if (is_blk(v)) z <- z * s[as.integer(sub("^F", "", v))]; z }
  involved <- mapply(function(l, r) is_blk(l) || is_blk(r), par$lhs, par$rhs)
  idx <- integer(nrow(par)); sgn <- numeric(nrow(par))
  for (i in seq_len(nrow(par))) {
    pl <- lab_of(par$op[i], map_name(par$lhs[i]), map_name(par$rhs[i]), pos)
    idx[i] <- match(pl, par$label)
    sgn[i] <- if (par$op[i] == "|") 1 else sign_of(c(par$lhs[i], par$rhs[i]))
    if (!involved[i]) stopifnot(pl == par$label[i], sgn[i] == 1)
  }
  stopifnot(!anyNA(idx), !anyDuplicated(idx))
  pa <- strsplit(cs$pat$paths, "<-", fixed = TRUE)
  pa_blk <- cs$pat$paths[vapply(pa, function(z) z[2] %in% fn, logical(1))]
  exp_inv <- c(as.vector(outer(fn, bn, function(f, y) paste0(f, "=~", y))),
               if (m > 1) vapply(combn(fn, 2, simplify = FALSE), function(z) lab_of("~~", z[1], z[2], pos), "") else character(0),
               sub("^(.*)<-(.*)$", "\\1~\\2", pa_blk),
               vapply(strsplit(cs$pat$covs, "~~", fixed = TRUE), function(z) lab_of("~~", z[1], z[2], pos), ""))
  stopifnot(setequal(par$label[involved], exp_inv), sum(involved) == length(exp_inv))
  list(idx = idx, sgn = sgn, n_involved = sum(involved), n_identity = sum(!involved))
}
# canonical frame of one run: values and covariance relabelled through dwlsmv_canon
canon_run <- function(r, cs, pos) {
  Lb <- blk_L(r$est, cs); cn <- dwlsmv_canon(Lb, blk_Phi(r$est, cs, pos))
  mp <- map_params(r$par, cn$perm, cn$signs, cs, pos)
  list(est = setNames(mp$sgn * r$est[mp$idx], r$par$label), se = setNames(r$se[mp$idx], r$par$label),
       V = { Vc <- r$V[mp$idx, mp$idx] * outer(mp$sgn, mp$sgn); dimnames(Vc) <- list(r$par$label, r$par$label); Vc },
       cn = cn, mp = mp, Lraw = Lb)
}

# ---------------------------------------------------------------------------------------
# lavaan reference labels and block loadings (committed tier-2 fixture): used ONLY for the
# parameter order of the output files and for the alignment cross-check
# ---------------------------------------------------------------------------------------
LAVP <- file.path(OUT, "lavaan_esem.csv")
if (!file.exists(LAVP)) stop("the tier-2 fixture ", LAVP, " is missing; the alignment cross-check needs it")
LAV <- read.csv(LAVP, colClasses = "character", quote = "")

# ===== MAIN =====
rows <- list(); vrows <- list(); man_lines <- character(0)
do_case <- function(nm, X) {
  cs <- CASES[[nm]]; m <- cs$m; eps <- eps_rule(m); pos <- make_pos(cs)
  dat <- read.csv(file.path("fixtures", "data", cs$file))
  stopifnot(!anyNA(dat), identical(names(dat), sprintf("y%d", seq_len(ncol(dat)))))
  N <- nrow(dat); np <- ncol(dat); fn <- sprintf("F%d", seq_len(m)); bn <- sprintf("y%d", cs$blk)
  write.table(dat, file.path(WORK, sprintf("esem_%s.dat", nm)), row.names = FALSE, col.names = FALSE,
              quote = FALSE, sep = " ")
  stopifnot(isTRUE(closed_class(cs$pat)))                                    # stop 5, declared pattern
  nthr <- vapply(dat, function(v) length(unique(v)) - 1L, integer(1))
  decl <- c(unlist(lapply(seq_len(np), function(j) sprintf("y%d|t%d", j, seq_len(nthr[j])))),
            sprintf("%s=~%s", rep(fn, each = length(cs$blk)), bn),
            unlist(lapply(names(cs$outs), function(g) sprintf("%s=~y%d", g, cs$outs[[g]]))),
            sub("^(.*)<-(.*)$", "\\1~\\2", cs$pat$paths),
            vapply(strsplit(cs$pat$covs, "~~", fixed = TRUE), function(z) lab_of("~~", z[1], z[2], pos), ""),
            vapply(strsplit(cs$pat$rescovs, "~~", fixed = TRUE), function(z) lab_of("~~", z[1], z[2], pos), ""),
            vapply(combn(fn, 2, simplify = FALSE), function(z) lab_of("~~", z[1], z[2], pos), ""))
  stopifnot(!anyDuplicated(decl))

  po <- perm_order(cs, np)
  ro <- run_one(cs, nm, "orig", dat, seq_len(np), cs$blk, cs$outs, eps, decl)
  rp <- run_one(cs, nm, "perm", dat, po$vo, po$blk, po$outs, eps, decl)
  co <- canon_run(ro, cs, pos); cp <- canon_run(rp, cs, pos)
  n <- nrow(ro$par)

  # ---- cross-checks of the rule's alignment (never used to choose it) ------------------
  setx <- function(k, v) X$xr[[k]] <- v
  # (a) Mplus original vs lavaan's block loadings (lavaan's posted solution is canonical, asserted
  #     by gen_esem_lavaan.R; re-asserted here on the fixture's values)
  if (!is.null(LAV)) {
    lv <- LAV[LAV$case == nm & LAV$quantity == "est", ]
    lvest <- setNames(as.numeric(lv$value), lv$label)
    Ll <- blk_L(lvest, cs); cl <- dwlsmv_canon(Ll)
    chk(identical(as.integer(cl$perm), seq_len(m)) && all(cl$signs == 1),
        sprintf("case %s: lavaan's fixture solution is not canonical", nm))
    ag <- agreement_search(Ll, co$Lraw)
    chk(identical(ag$best$prm, as.integer(co$cn$perm)) && identical(ag$best$s, unname(co$cn$signs)),
        sprintf("case %s: the exhaustive search (vs lavaan) picks a different signed permutation than the rule", nm))
    setx("lav_search_best", ag$d_best); setx("lav_search_second", ag$d_second)
    setx("lav_rule_maxabs_lambda", max(abs(Ll - co$cn$L)))
  }
  # (b) Mplus original vs Mplus permuted (both in original item order): composed alignment
  cr <- dwlsmv_canon(co$Lraw, blk_Phi(ro$est, cs, pos)); cpp <- dwlsmv_canon(cp$Lraw, blk_Phi(rp$est, cs, pos))
  prm <- integer(m); s <- numeric(m)
  prm[cr$perm] <- cpp$perm; s[cr$perm] <- cr$signs * cpp$signs
  stopifnot(identical(sort(prm), seq_len(m)), all(s %in% c(-1, 1)))          # a signed permutation
  ag2 <- agreement_search(co$Lraw, cp$Lraw)
  chk(identical(ag2$best$prm, as.integer(prm)) && identical(ag2$best$s, unname(s)),
      sprintf("case %s: the exhaustive search (orig vs perm) picks a different signed permutation than the rule", nm))
  setx("orderpair_search_best", ag2$d_best); setx("orderpair_search_second", ag2$d_second)
  setx("orderpair_rule_maxabs_lambda", max(abs(co$cn$L - cp$cn$L)))
  # margins (point 4), for the original-order Mplus solution
  Lc <- co$cn$L
  for (k in seq_len(m)) {
    setx(paste0("canon_perm_", fn[k]), co$cn$perm[k]); setx(paste0("canon_sign_", fn[k]), co$cn$signs[k])
    setx(paste0("canon_key1_", fn[k]), co$cn$key1[k])
  }
  setx("canon_key1_mingap", if (m > 1) min(diff(co$cn$key1)) else NA_real_)
  setx("canon_decided_maxkey", if (m > 1) max(co$cn$decided) else NA_real_)
  setx("canon_signmargin_minsum", min(co$cn$sums))
  setx("canon_membership_margin", min(abs(sweep(abs(Lc), 2, apply(abs(Lc), 2, max), "/") - 0.8)))
  setx("scope_n_involved", co$mp$n_involved); setx("scope_n_identity", co$mp$n_identity)
  setx("tech3_se_maxrel", ro$t3se); setx("perm_tech3_se_maxrel", rp$t3se)

  # ---- stop 6: permuted order, both canonical, original order as b -----------------------
  oo <- match(names(co$est), names(cp$est))
  stopifnot(!anyNA(oo), length(oo) == length(cp$est))
  cp$est <- cp$est[oo]; cp$se <- cp$se[oo]; cp$V <- cp$V[oo, oo]
  stopifnot(identical(names(co$est), names(cp$est)), identical(rownames(co$V), rownames(cp$V)))
  r_est <- ratio(cp$est, co$est); r_se <- ratio(cp$se, co$se); r_T3 <- ratio(rp$T3, ro$T3)
  r_V <- ratio(cp$V, co$V)
  setx("order_est_maxratio", max(r_est)); setx("order_se_maxratio", max(r_se))
  setx("order_T3_ratio", r_T3); setx("order_vcov_maxratio_diag", max(r_V))
  setx("order_est_maxabsdiff", max(abs(cp$est - co$est))); setx("order_T3_absdiff", abs(rp$T3 - ro$T3))
  setx("perm_T3", rp$T3); setx("perm_df", rp$df)
  setx("n_free_expected", length(decl)); setx("n_free", n); setx("n_free_unrotated", ro$nfree_unrot)
  # largest ratios are recorded whether the check passes or stops; the stop message names them
  msg <- sprintf("order check: largest ratios est %.3f (%s), se %.3f (%s), T3 %.3f (%.6f vs %.6f), df %g vs %g",
                 max(r_est), names(r_est)[which.max(r_est)], max(r_se), names(r_se)[which.max(r_se)],
                 r_T3, rp$T3, ro$T3, rp$df, ro$df)
  chk(all(r_est <= 1) && all(r_se <= 1) && r_T3 <= 1 && rp$df == ro$df, msg)
  xr <- X$xr

  # ---- records: fixture values from the ORIGINAL-order fit, canonical frame -------------
  lo <- names(co$est)
  if (!is.null(LAV)) {
    ll_lab <- LAV$label[LAV$case == nm & LAV$quantity == "est"]
    if (setequal(ll_lab, lo)) lo <- ll_lab
    else cat("NOTE: case ", nm, ": label sets differ from lavaan_esem.csv; own order used for the files\n", sep = "")
  }
  idx_c <- match(lo, names(co$est))
  Vo <- co$V[idx_c, idx_c]; dimnames(Vo) <- list(lo, lo)
  ll <- which(lower.tri(Vo, diag = TRUE), arr.ind = TRUE)
  index <- vapply(seq_len(m), function(k) mean(which(abs(Lc[, k]) >= 0.8 * max(abs(Lc[, k])))), numeric(1))
  mk <- function(q, lab, v) mkrow(nm, q, lab, v)
  rws <- rbind(
    mk("status", "reference", 1),
    mk("test", c("T3", "df"), c(ro$T3, ro$df)),
    mk("fit", c("rmsea", "cfi", "tli"), c(ro$rmsea, ro$cfi, ro$tli)),
    mk("rot", c("eps", "Q", "N"), c(eps, geomin_Q(Lc, eps), N)),
    mk("est", lo, co$est[lo]), mk("se", lo, co$se[lo]),
    mk("order", c(paste0("index_", fn), "minabs_over_sqrteps"), c(index, min(abs(Lc)) / sqrt(eps))),
    mk("check", names(xr), unlist(xr)))
  vr <- data.frame(case = nm, row = lo[ll[, 1]], col = lo[ll[, 2]], value = Vo[ll], stringsAsFactors = FALSE)
  cat(sprintf("case %-3s T3 %.4f df %d | order check max ratio est %.3f se %.3f T3 %.3f | canon perm %s sign %s | free %d\n",
              nm, ro$T3, ro$df, max(r_est), max(r_se), r_T3, paste(co$cn$perm, collapse = ""),
              paste(ifelse(co$cn$signs > 0, "+", "-"), collapse = ""), n))
  list(rows = rws, vrows = vr,
       man = c(sprintf("case %s Mplus summary (orig): %s", nm, ro$summary),
               sprintf("case %s md5 %s.inp %s", nm, ro$base, ro$md5[["inp"]]),
               sprintf("case %s md5 %s.out %s", nm, ro$base, ro$md5[["out"]]),
               sprintf("case %s md5 %s.inp %s", nm, rp$base, rp$md5[["inp"]]),
               sprintf("case %s md5 %s.out %s", nm, rp$base, rp$md5[["out"]])))
}

outcome <- character(0)
for (nm in names(CASES)) {
  X <- new.env(); X$xr <- list()
  r <- tryCatch(do_case(nm, X),
                global_stop = function(e) stop(e),
                error = function(e) structure(list(reason = conditionMessage(e)), class = "noref"))
  if (inherits(r, "noref")) {
    cat(sprintf("case %-3s NO REFERENCE: %s\n", nm, r$reason))
    outcome[nm] <- "no reference"
    xx <- X$xr[!vapply(X$xr, function(v) length(v) != 1L || is.na(v), logical(1))]
    rows[[nm]] <- rbind(mkrow(nm, "status", paste0("no reference: ", sanitize(r$reason)), 0),
                        if (length(xx)) mkrow(nm, "check", names(xx), unlist(xx)))
    man_lines <- c(man_lines, paste0("case ", nm, ": NO REFERENCE (stop reason, verbatim): ", r$reason))
    for (b in sprintf("esem_%s_%s", nm, c("orig", "perm"))) for (ex in c(".inp", ".out")) {
      pth <- file.path(WORK, paste0(b, ex))
      if (file.exists(pth)) man_lines <- c(man_lines, sprintf("case %s md5 %s%s %s", nm, b, ex, unname(tools::md5sum(pth))))
    }
  } else {
    outcome[nm] <- "reference written"
    rows[[nm]] <- r$rows; vrows[[nm]] <- r$vrows; man_lines <- c(man_lines, r$man)
  }
}
cat("\nPer-case outcome:\n", paste0("  ", names(outcome), ": ", outcome, collapse = "\n"), "\n", sep = "")

if (DIAG) stop("diagnostic mode (DWLSMV_MPLUS_DIAG): nothing written")
out  <- do.call(rbind, rows);  rownames(out)  <- NULL
vout <- if (length(vrows)) do.call(rbind, vrows) else data.frame(case = character(0), row = character(0), col = character(0), value = numeric(0))
rownames(vout) <- NULL
stopifnot(!anyNA(out$value), !anyNA(vout$value), !anyDuplicated(out[, c("case", "quantity", "label")]))
f1p <- file.path(OUT, "mplus_esem.csv")
f2p <- file.path(OUT, "mplus_esem_vcov.csv")
write_csv_lf(transform(out,  value = fmt17(value)), f1p)
write_csv_lf(transform(vout, value = fmt17(value)), f2p)

write_manifest(MAN, c(f1p, f2p),
  seeds = "no seed option set; Mplus default random-start sequence (RSTARTS = 30), one run per case and order",
  extra = list(packages = c(
    paste("Mplus", sub("^Mplus VERSION ", "", MPLUS_BANNER), "(banner asserted on every output)"),
    "ESTIMATOR = WLSMV; PARAMETERIZATION = DELTA; ROTATION = GEOMIN (OBLIQUE eps), eps by lavaan's rule (m = 2 .0001, m = 3 .001)",
    paste0("CONVERGENCE = ", format(CONV, scientific = FALSE), " (owner G2, 2026-12-04, chosen after measuring: gate-d.md G3 result)"),
    paste0("ROWSTANDARDIZATION = ", ROWSTD, " (written out, as the probe p3 and the c1 runs); RSTARTS = ", RSTARTS,
           "; every other rotation and convergence setting at Mplus's default (printed in each .out, summarised below)"),
    "model: block F1-Fm BY <items> (*1); outside factors G BY first* others, G@1 (lavaan std.lv TRUE); paths ON; covariances WITH; residual covariances WITH; OUTPUT TECH1 TECH3; SAVEDATA RESULTS, TECH3",
    "inputs: fixtures/data/esem_{i,ii,iii,iv,sh,rc}.csv written headerless; each case run in the original and the permuted item order",
    "specification: docs/notes/esem-release-c/c4-mplus/tolerances.md; alignment: docs/notes/esem-release-c/c4-alignment.md",
    paste("helper md5 fixtures/generate/esem_common.R", unname(tools::md5sum(file.path("fixtures", "generate", "esem_common.R")))),
    "dwlsmv_canon, geomin_Q, case table, lab_of, make_pos, perms restated verbatim from gen_esem_lavaan.R and compared with its text at run time",
    "a stop is per case (outcome no reference, reason verbatim below); only self-tests, a missing executable and a wrong Mplus version stop the run",
    "order check (stop 6): both runs canonicalised in the original labels, |a - b| <= 1e-4 + 1e-3 |b| on est, se, T3, original order as b, df exact; measured ratios are check rows order_*",
    "est/se/T3 are the RESULTS values (8 significant digits), each asserted to round to the printed three-decimal MODEL RESULTS value; the covariance is the rotated block of the saved TECH3 file, asserted against the saved SEs to 1e-6 relative",
    man_lines,
    R.version.string)))

cat("mplus_esem.csv, mplus_esem_vcov.csv and", MAN, "written.\n")
