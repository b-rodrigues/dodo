# ---------------------------------------------------------------------------
# v2 (2026-12-04, owner request): rule-based column alignment, drafted by the agent and
# executed by the main session from the repository root. Every assertion held; the fixture
# values (non-check rows of both CSVs) are byte-identical to v1; verify.R clean.
# Drafted by a read-only agent (release C, session 10, unit C4, 2026-12-04);
# reviewed by the main session, which widened the stop-on-any-warning rule to
# every raw-data fit. Executed by the main session from the repository root
# 2026-12-04 (R 4.6.0, lavaan 0.7-3 from LAVAAN_LIB), after gen_esem_data.R:
# every check passed in all six cases (P2, P3, checks 1, 3, 4, 5); the only
# warnings are the class-(B) route warnings described below; verify.R clean.
#
# dwlsmv fixture generation -- tier 2: lavaan 0.7-3 references for single-block
# ordinal ESEM (release C, unit C4; spec Modules 11 and 12;
# docs/notes/esem-release-c/gate-b.md, c1-facts-lavaan.md)
#
# lavaan's sem() with ONE efa() block (oblique geomin) and outside CFA factors,
# on the six tier-1 cases of gen_esem_data.R (esem_i, _ii, _iii, _iv, _sh, _rc).
# Options are the pinned tier-2 settings of 99p_lavaan_efa_se.R, unchanged:
# lavaan 0.7-3 from LAVAAN_LIB; estimator WLSMV, parameterization delta, test
# scaled.shifted, zero.add c(.5, 0), zero.keep.margins TRUE, information.bread
# "expected", std.lv TRUE; rotation geomin, geomin_epsilon by Mplus's rule (m = 2
# .0001, m = 3 .001), rstarts 30 seeded per case, row_weights "none", std_ov FALSE
# (a COMPARATOR setting, and under gate-b.md point 3 decision I1 also the
# convention: the criterion sees every block item's raw block row, shared items
# included), gpa_tol 1e-12, gpa_algorithm "bb", max_iter 10000, order_lv_by
# "index", orthogonal FALSE, rotation.se bordered.
#
# Declared patterns (the SAME declaration drives the lavaan syntax, the closure
# assertions and the expected free-parameter count; a block item is listed under
# efa() with every block factor; a shared item is also listed under its outside
# factor; block-outside covariances are written explicitly where declared and
# asserted absent everywhere else):
#   i, iv  G ~ F1 + F2           ii  G1 ~ F1 + F2 + F3, G2 ~ F1 + F2 + F3 + G1
#   iii    G ~~ F1 + F2          sh  as i, y4 also under G
#   rc     as iii, y2 ~~ y5 and y3 ~~ y8
#
# CHECKS. Every tolerance below was fixed by the main session before any run,
# EXCEPT those marked "decided by the owner 2026-12-04 AFTER measuring" (check 2)
# and those listed under "Chosen in drafting". If one fails the generator STOPS; nothing is loosened here (report instead).
#   1  Closed class on the FITTED model: closed_class() (the same independent
#      ES2 rule, fixtures/generate/esem_common.R, shared with gen_esem_data.R) is applied to lavaan's rotated
#      parTable; a block item loading on only some block factors fails.
#   2  Permuted item order (Gate A point 3), three properties, never merged, each with its
#      own check rows. Block items reversed, the items of each outside factor reversed,
#      variables reordered likewise. ALIGNMENT is rule-based, never chosen from agreement
#      (docs/notes/esem-release-c/c4-alignment.md): (1) both fits' block rows are taken by
#      item label in the ORIGINAL item order; (2) each is put in dwlsmv's canonical form,
#      dwlsmv_canon() (spec Module 12 'Sign and column order': reflect a column whose loading
#      sum is negative, a sum of exactly 0 not reflected; order by key 1 the index statistic
#      ascending, key 2 the sum of squares descending, key 3 the columns item by item, larger
#      first; identical columns stop the run), self-tested on constructed inputs and under two
#      mutated rules; (3) the two signed permutations are composed and asserted a bijection
#      with signs +-1; (4) the exhaustive search over m! x 2^m signed permutations is kept as a
#      CROSS-CHECK (it must pick the same one, else stop), with its best and second-best
#      max|dLambda| recorded as diagnostics; (5) the signed permutation acts on exactly the
#      parameters that involve a block factor (Fk=~y for every block item, shared included;
#      Fk~~Fl; G~Fk; G~~Fk) and on their vcov rows and columns, with sign products; every other
#      label (thresholds, outside loadings incl. a shared item's, outside-outside paths,
#      outside psi, rescovs) maps to itself with sign +1 (asserted). lavaan's posted solution
#      is asserted canonical in its own item order for f1, fS, fPa and fp, and key 1 is
#      asserted to decide every adjacent pair of f1; key-1 values, their smallest gap, the sign
#      margin (smallest column sum) and the membership margin (min | |l|/max|l| - 0.8 |) are
#      recorded as check rows. Alignment rules are separate from numerical tolerances: no
#      bound below was changed by this.
#      P1  Raw-data polychoric order dependence. DIAGNOSTIC, never asserted, never a
#          numerical reference: the permuted raw-data refit vs the original raw-data fit
#          (rows p1_diag_*, p1_stage1_*). lavaan's Stage 1 moves by up to 3.5e-8 with
#          column order.
#      P2  Numerical reproducibility given IDENTICAL Stage-1 statistics. SANITY: the
#          original-order model fitted from the original raw fit's Stage-1 statistics
#          (thresholds, polychoric matrix, NACOV, WLS.V; wls.obs holds thresholds and
#          correlations) through sem()'s sample.cov / sample.mean / sample.th (th.idx
#          attribute) / sample.nobs / nacov / wls.v route, start = "simple" (the default
#          start stops on this route in lavaan 0.7.3), against the original raw-data fit.
#          Required: the statistics lavaan holds are EXACTLY equal to the originals
#          (asserted for every route fit, permuted ones after undoing the permutation),
#          df exactly equal, fmin within 1e-7 relative, estimates within 1e-5 absolute.
#      P3  Recovery of the same fitted solution under item permutation. DECIDING: the
#          permuted Stage-1-statistics route (same statistics reordered consistently
#          with lavaan's ordering: thresholds by variable, then correlations in
#          column-major lower-triangle order; the labels lavaan reports are asserted
#          equal) against the ORIGINAL-ORDER route (same route, same start = "simple"),
#          so that only the permutation differs. Bounds, as fixed before any run:
#          fmin and T3 within 1e-7 relative, df exact, estimates within 1e-5 absolute,
#          SEs within 1e-4 relative, scale-free fit indices (cfi, tli, rmsea, df,
#          baseline.df, ntotal) within 1e-7 absolute. ONE CHANGE, decided by the owner
#          2026-12-04 AFTER measuring: chi-square-type fit-index rows (chisq.scaled,
#          baseline.chisq, baseline.chisq.scaled) are compared at 1e-7 RELATIVE,
#          matching T3. P3 against the raw-data fit is also recorded (p3raw_diag_*),
#          never asserted.
#      PASSING P2 DOES NOT ESTABLISH P3.
#      Decided by the owner 2026-12-04 AFTER measuring: the switch to Stage-1-statistics
#      comparison, the P2 sanity bounds (1e-7 relative, 1e-5 absolute) and the relative
#      chi-square criterion. Every other check-2 bound was fixed before any run and is
#      unchanged.
#      Fixture values (est, se, vcov, test, fit) come from the original raw-data fit only.
#   3  I1 check, every case (decisive for sh): at lavaan's rotated estimate the
#      oblique geomin criterion is evaluated on the RAW block rows (shared item's
#      block row included, epsilon as fitted) and its stationarity measure (the
#      Frobenius norm of the projected gradient of GPA for oblique rotation,
#      written here in base R from the formulas, not GPArotation) is asserted
#      <= 1e-6. DIAGNOSTIC ONLY, never asserted: the same norm with rows scaled
#      as lavaan's std_ov = TRUE input (block part plus residual, c1 Q4).
#   4  Constraint residual of the bordered rotation system at lavaan's own
#      estimate (as 99p_), recorded.
#   5  A block with a shared item or block rescovs was not run in lavaan before
#      (C1: NE). Any error, any warning, or a declared parameter that is missing,
#      fixed or dropped in sh or rc STOPS the generator (the free-parameter count
#      and every declared row are asserted).
#
#   Diagnostic mode: DWLSMV_ESEM_DIAG=1 lets the run continue past a failed check and
#   print every one; it NEVER writes a fixture, whatever the outcome. OPTIM_EXTRA (lavaan
#   optimizer settings added to every fit) is empty.
#
#   Warnings. ANY warning on a raw-data fit (the original fits, which supply the fixture
#   values, and the permuted raw-data refit) stops the generator, in every case (check 5
#   for sh and rc; widened to all cases at the main session's review, 2026-12-04). Warnings on the sample-statistics ROUTE fits are recorded verbatim in the
#   manifest and are not fatal: lavaan 0.7.3 emits 'some estimated ov variances are
#   negative' from post-fit calls (fitMeasures) on route fits of some cases, although the
#   estimated residual variances are positive and the raw-data fits do not warn.
#   Classification (B), investigated 2026-12-04 in scratch for cases ii and sh: the warning does
#   not test the fitted Theta. It is raised inside fitMeasures() by lav_fit_catml_dwls() ->
#   lav_object_catml() (the cat-ML refit behind the .robust fit measures), whose INNER lavaan()
#   object (lav_object_catml L88) is built from a partable whose item-variance 'est' rows hold
#   placeholder values (0.51 / 0.02 / -0.47 on the route fits, instead of the fitted 0.2-0.6);
#   lav_object_post_check() (L23-32: partable est of '~~' rows of ov variances < 0) then fires on
#   that inner object. The outer route fits' Theta is positive and equal to the raw fits'
#   (min 0.3958 for ii, 0.2286 for sh); the raw fits' inner objects are correct. Check rows
#   min_resid_var_*_diag record the minimum. It feeds only cat-ML (robust) measures, which no
#   check-2 row or fixture value uses; fmin, T3 and the chisq/baseline/cfi/tli/rmsea.scaled
#   rows are computed from the outer fit.
#
#   Chosen in drafting, before any run of the final file (not fixed by the main session):
#   1e-10 for "rotated factor variances are 1", 1e-6 for the analytic-gradient self-test,
#   (the statistics-exactness test has no tolerance: it is exact). DWLSMV_ESEM_DIAG never
#   writes a fixture, whatever the outcome. Warnings from post-fit calls on the
#   sample-statistics route are recorded verbatim (manifest), not fatal; any warning on
#   a raw-data fit stops the generator.
#
# Output
#   fixtures/expected/lavaan_esem.csv       long: case, quantity, label, value
#     test    T (= (N-1) F), df, trM, trM2, a, b, T3 (99p_/20_ record T, df, T3;
#             a, b, traces are 20_'s lavaan_t3.csv pieces)
#     fit     fitMeasures rows of 99f_ (chisq.scaled, df, baseline.chisq,
#             baseline.chisq.scaled, baseline.df, rmsea.scaled, cfi.scaled,
#             tli.scaled, ntotal) and fmin
#     rot     eps, Q (raw block rows), N, gpa_tol, r1, r2, ... (constraint residuals)
#     est, se every free parameter, lavaan's rotated table order; labels
#             "y1|t1", "F1=~y1", "G=~y7", "G~F1" (outcome ~ predictor), "F2~~F1",
#             "G~~F1", "y5~~y2" (higher index first, as 99p_)
#     order   index_F<k> (mean position, in the block's item order, of |loading|
#             >= .8 max in the column) and minabs_over_sqrteps (block rows)
#     check   see above; every measured value
#   fixtures/expected/lavaan_esem_vcov.csv  long: case, row, col, value; lower
#             triangle (incl. diagonal) of vcov(fit) over every free parameter in
#             lavaan's free-parameter order; singular by construction, not
#             regularised
#   fixtures/MANIFEST_lavaan_esem.json      versions, options, seeds, warnings
#             verbatim, measured checks
#
# Read with stringcols(_all) and strtoreal(), delimiters(",") (CLAUDE.md). Values
# are written with 17 significant digits.
# Run from the repository root:  Rscript fixtures/generate/gen_esem_lavaan.R
# ---------------------------------------------------------------------------
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

source(file.path("fixtures", "generate", "00_common.R"))

LAVAAN_LIB <- Sys.getenv("DWLSMV_LAVAAN_LIB",
                         file.path(Sys.getenv("LOCALAPPDATA"), "R", "lib-lavaan-0.7-3"))
stopifnot(dir.exists(LAVAAN_LIB),
          as.character(packageVersion("lavaan", lib.loc = LAVAAN_LIB)) == "0.7.3")
# lavaan comes from LAVAAN_LIB only. 99p_ calls requireNamespace("lavaan") first, which
# loads whatever copy the default library holds (here also 0.7.3, so the path assertion
# below would fail); loading from lib.loc first avoids that.
if (isNamespaceLoaded("lavaan"))
  stop("lavaan is already loaded from another library; start a fresh R session.")
library(lavaan, lib.loc = LAVAAN_LIB)
stopifnot(as.character(packageVersion("lavaan")) == "0.7.3",
          normalizePath(find.package("lavaan")) ==
            normalizePath(file.path(LAVAAN_LIB, "lavaan")))

OUT  <- file.path("fixtures", "expected")
MAN  <- file.path("fixtures", "MANIFEST_lavaan_esem.json")
SEED <- 20261204

GPA_TOL  <- 1e-12
GPA_ALG  <- "bb"
MAX_ITER <- 10000L
STD_OV   <- FALSE
BREAD    <- "expected"
RSTARTS  <- 30L

# tolerances fixed BEFORE any run (see header)
TOL_FMIN <- 1e-7; TOL_T3 <- 1e-7; TOL_FIT <- 1e-7; TOL_EST <- 1e-5; TOL_SE <- 1e-4
TOL_I1   <- 1e-6
# check 2 P2 sanity bounds and the relative chi-square criterion TOL_CHI: decided by the owner 2026-12-04 AFTER measuring
SAN_FMIN <- 1e-7; SAN_EST <- 1e-5; TOL_CHI <- 1e-7
# lavaan optimizer settings added to every fit (empty = lavaan defaults); see the header
OPTIM_EXTRA <- list()
# DWLSMV_ESEM_DIAG=1 lets the run continue past a failed check, to measure every check in
# one pass; it NEVER writes a file (the generator stops at the end). Without it, the first
# failed check stops the run.
DIAG  <- nzchar(Sys.getenv("DWLSMV_ESEM_DIAG"))
FAILS <- character(0)
chk <- function(ok, what) {
  if (!isTRUE(ok)) {
    if (!DIAG) stop("check failed: ", what, call. = FALSE)
    FAILS <<- c(FAILS, what)
  }
  invisible(ok)
}

FM <- c("chisq.scaled", "df", "baseline.chisq", "baseline.chisq.scaled", "baseline.df",
        "rmsea.scaled", "cfi.scaled", "tli.scaled", "ntotal")

eps_rule <- function(m) if (m == 2) 1e-4 else if (m == 3) 1e-3 else 1e-2
case_seed <- function(nm) SEED + sum(utf8ToInt(nm))
# --- the independent class rule: fixtures/generate/esem_common.R (shared with gen_esem_data.R)
source(file.path("fixtures", "generate", "esem_common.R"))
esem_selftest_closed_class()
case_sums_distinct(c("i", "ii", "iii", "iv", "sh", "rc"))

# --- declared cases -------------------------------------------------------------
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

# lavaan syntax from the declaration; blk_order / outs_order give the item order
model_syntax <- function(cs, blk_order, outs_order) {
  m <- cs$m; pat <- cs$pat
  lines <- paste(paste(sprintf('efa("b")*F%d', seq_len(m)), collapse = " + "), "=~",
                 paste(sprintf("y%d", blk_order), collapse = " + "))
  for (g in names(outs_order))
    lines <- c(lines, paste(g, "=~", paste(sprintf("y%d", outs_order[[g]]), collapse = " + ")))
  if (length(pat$paths)) {
    pa <- strsplit(pat$paths, "<-", fixed = TRUE)
    to <- vapply(pa, `[`, "", 1); fr <- vapply(pa, `[`, "", 2)
    for (g in unique(to)) lines <- c(lines, paste(g, "~", paste(fr[to == g], collapse = " + ")))
  }
  if (length(pat$covs)) {
    cv <- strsplit(pat$covs, "~~", fixed = TRUE)
    a <- vapply(cv, `[`, "", 1); b <- vapply(cv, `[`, "", 2)   # "F1~~G": block first
    for (g in unique(b)) lines <- c(lines, paste(g, "~~", paste(a[b == g], collapse = " + ")))
  }
  for (r in pat$rescovs) lines <- c(lines, gsub("~~", " ~~ ", r, fixed = TRUE))
  paste(lines, collapse = "\n")
}

# --- labels ----------------------------------------------------------------------
# canonical label of a free parameter; "~~" puts the HIGHER-positioned name first
# (block factors, then outside factors, then items by index), as 99p_'s k > l.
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
free_table <- function(fit, cs) {
  pt  <- parTable(fit)
  fi  <- which(pt$free > 0); fi <- fi[order(pt$free[fi])]
  pos <- make_pos(cs)
  d <- data.frame(op = pt$op[fi], lhs = pt$lhs[fi], rhs = pt$rhs[fi],
                  est = pt$est[fi], se = pt$se[fi], stringsAsFactors = FALSE)
  d$label <- mapply(lab_of, d$op, d$lhs, d$rhs, MoreArgs = list(pos = pos))
  stopifnot(!anyDuplicated(d$label), !anyNA(d$est), !anyNA(d$se))
  d
}

# --- fitting -----------------------------------------------------------------------
fit_one <- function(dat, cs, blk_order, outs_order, rot, eps, wrn_env) {
  yn <- names(dat)
  mod <- model_syntax(cs, blk_order, outs_order)
  args <- list(model = mod, data = dat, ordered = yn, estimator = "WLSMV",
               parameterization = "delta", test = "scaled.shifted",
               zero.add = c(0.5, 0.0), zero.keep.margins = TRUE, std.lv = TRUE,
               information.bread = BREAD, rotation = rot)
  args <- c(args, OPTIM_EXTRA)
  if (rot == "geomin")
    args$rotation.args <- list(geomin_epsilon = eps, rstarts = RSTARTS,
                               row_weights = "none", std_ov = STD_OV,
                               gpa_tol = GPA_TOL, gpa_algorithm = GPA_ALG,
                               max_iter = MAX_ITER, order_lv_by = "index",
                               orthogonal = FALSE)
  withCallingHandlers(do.call(lavaan::sem, args),
    warning = function(w) { wrn_env$w <- c(wrn_env$w, conditionMessage(w))
                            invokeRestart("muffleWarning") })
}

# --- geomin criterion and the oblique GPA stationarity measure (base R) ------------
geomin_Q <- function(L, eps) sum(exp(rowSums(log(L^2 + eps)) / ncol(L)))
geomin_Gq <- function(L, eps) {                      # dQ/dL
  m <- ncol(L)
  (2 * L / (m * (L^2 + eps))) * exp(rowSums(log(L^2 + eps)) / m)
}
# GPA, oblique (GPArotation's GPFoblq, written from its formulas): L = A (T')^-1 with
# the columns of T of unit length, T'T = Phi (the factor correlation matrix). Given the
# rotated L and its Phi, take T = chol(Phi) and A = L T'; then
#   G  = -(L' Gq T^-1)',  Gp = G - T diag(colSums(T * G)),  measure = ||Gp||_F.
# Re-centering at T = I would be wrong: the oblique manifold keeps diag(T'T) = 1, so the
# point must be written with its own T, else the measure is nonzero even at a true
# stationary point.
gpa_oblq_norm <- function(L, Phi, eps) {
  Tm <- chol(Phi)
  G  <- -t(t(L) %*% geomin_Gq(L, eps) %*% solve(Tm))
  Gp <- G - Tm %*% diag(c(rep(1, nrow(Tm)) %*% (Tm * G)), nrow(Tm))
  sqrt(sum(diag(crossprod(Gp))))
}
# self-tests, run once: the analytic gradient equals a central difference, and the measure
# is NOT zero at a random (non-stationary) point, so check 3 can fire. Verified in scratch
# against GPArotation::GPFoblq: 6e-15 at its solution, 0.2 at its start (not run by this file).
{
  set.seed(1)
  L0 <- matrix(runif(12, -.8, .8), 6, 2); e0 <- 1e-3; h <- 1e-6
  Gn <- L0
  for (i in seq_along(L0)) { Lp <- L0; Lm <- L0; Lp[i] <- Lp[i] + h; Lm[i] <- Lm[i] - h
                             Gn[i] <- (geomin_Q(Lp, e0) - geomin_Q(Lm, e0)) / (2 * h) }
  P0 <- matrix(c(1, .3, .3, 1), 2)
  stopifnot(max(abs(Gn - geomin_Gq(L0, e0))) < 1e-6, gpa_oblq_norm(L0, P0, e0) > 1e-3)
}

perms <- function(n) {
  if (n == 1) return(matrix(1L, 1, 1))
  do.call(rbind, lapply(seq_len(n), function(i) {
    sub <- perms(n - 1); rest <- setdiff(seq_len(n), i)
    cbind(i, matrix(rest[sub], nrow(sub)))
  }))
}
fmt17 <- function(x) sprintf("%.17g", x)

# --- dwlsmv's canonical sign and column order (spec Module 12, "Sign and column order") ---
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

# smallest estimated item residual variance (diagonal of Theta) of a fit; diagnostic record only
minrv <- function(fit) min(diag(lavInspect(fit, "est")$theta))

rows <- list(); vrows <- list(); seeds <- numeric(0); wrn_log <- character(0)
chk_log <- character(0)
for (nm in names(CASES)) {
  cs  <- CASES[[nm]]; m <- cs$m; eps <- eps_rule(m)
  dat <- read.csv(file.path("fixtures", "data", cs$file)); dat[] <- lapply(dat, ordered)
  N   <- nrow(dat); yn <- names(dat); bn <- sprintf("y%d", cs$blk); fn <- sprintf("F%d", seq_len(m))
  pos <- make_pos(cs)
  wenv <- new.env(); wenv$w <- character(0)

  # declared pattern is closed (before anything is fitted)
  stopifnot(isTRUE(closed_class(cs$pat)))

  # ---- fits ------------------------------------------------------------------------
  f0 <- fit_one(dat, cs, cs$blk, cs$outs, "none", eps, wenv)
  seeds[nm] <- case_seed(nm)
  set.seed(seeds[[nm]])
  f1 <- fit_one(dat, cs, cs$blk, cs$outs, "geomin", eps, wenv)
  stopifnot(lavInspect(f0, "converged"), lavInspect(f1, "converged"))
  if (length(wenv$w)) wrn_log <- c(wrn_log, paste0("case ", nm, " (main fits): ", wenv$w))
  stopifnot(!any(grepl("GP rotation|half-stepping|converge", wenv$w)))
  # check 5 (sh, rc: first runs in lavaan) and, by the main session's review 2026-12-04,
  # every case: ANY warning on the raw-data fits, which supply the fixture values, stops
  if (length(wenv$w))
    stop("check 5: lavaan warned for case ", nm, ": ", paste(wenv$w, collapse = " | "))
  op <- lavInspect(f1, "options"); ra <- op$rotation.args
  stopifnot(ra$geomin_epsilon == eps, ra$rstarts == RSTARTS, ra$row_weights == "none",
            isFALSE(ra$std_ov), ra$gpa_tol == GPA_TOL, ra$gpa_algorithm == GPA_ALG,
            ra$max_iter == MAX_ITER, ra$order_lv_by == "index", isFALSE(ra$orthogonal),
            identical(op$rotation.se, "bordered"), isTRUE(op$std.lv),
            identical(op$information.bread, BREAD), identical(op$rotation, "geomin"))

  # ---- check 5 and the declared parameters: nothing silently dropped or fixed -------
  ft <- free_table(f1, cs); pt <- parTable(f1)
  n_thr <- sum(vapply(yn, function(v) nlevels(dat[[v]]) - 1L, integer(1)))
  n_exp <- n_thr + length(cs$blk) * m +
           sum(vapply(cs$outs, length, integer(1))) + length(cs$pat$paths) +
           m * (m - 1) / 2 + length(cs$pat$covs) + length(cs$pat$rescovs)
  stopifnot(nrow(ft) == n_exp, sum(pt$free > 0) == n_exp)
  decl <- c(sprintf("%s=~%s", rep(fn, each = length(cs$blk)), bn),
            unlist(lapply(names(cs$outs), function(g) sprintf("%s=~y%d", g, cs$outs[[g]]))),
            sub("^(.*)<-(.*)$", "\\1~\\2", cs$pat$paths),
            vapply(strsplit(cs$pat$covs, "~~", fixed = TRUE),
                   function(z) lab_of("~~", z[1], z[2], pos), ""),
            vapply(strsplit(cs$pat$rescovs, "~~", fixed = TRUE),
                   function(z) lab_of("~~", z[1], z[2], pos), ""),
            vapply(combn(fn, 2, simplify = FALSE), function(z) lab_of("~~", z[1], z[2], pos), ""))
  stopifnot(all(decl %in% ft$label), nrow(ft) - n_thr == length(decl))
  # an item's declared loading on the outside factor and its own rotated block row coexist
  if (length(cs$shared)) stopifnot(all(sprintf("G=~y%d", cs$shared) %in% ft$label),
                                   all(sprintf("F%d=~y%d", 1:m, cs$shared[1]) %in% ft$label))
  # block-outside covariances: exactly the declared ones are free (iii, rc), none elsewhere
  bo <- ft$label[ft$op == "~~" & ((ft$lhs %in% fn & ft$rhs %in% names(cs$outs)) |
                                  (ft$rhs %in% fn & ft$lhs %in% names(cs$outs)))]
  stopifnot(setequal(bo, vapply(strsplit(cs$pat$covs, "~~", fixed = TRUE),
                                function(z) lab_of("~~", z[1], z[2], pos), "")))
  stopifnot(identical(length(bo), length(cs$pat$covs)))
  # no free variance or fixed-nonzero structural entry inside the closed class beyond the
  # normalization: a block factor variance is fixed 1, nothing else with a block factor fixed
  fx <- pt[pt$free == 0 & (pt$lhs %in% fn | pt$rhs %in% fn) & pt$op %in% c("=~", "~", "~~"), ]
  if (!all(fx$op == "~~" & fx$lhs == fx$rhs & abs(fx$est - 1) < 1e-10)) { print(fx[, c("lhs","op","rhs","free","user","est")]); stop("fixed block entries") }

  # ---- check 1: closure on the FITTED table ------------------------------------------
  fr <- ft[ft$op %in% c("=~", "~", "~~"), ]
  fit_pat <- list(
    m = m, block_items = cs$blk, outside = names(cs$outs),
    loads = sprintf("%s<-%s", fr$rhs[fr$op == "=~"], fr$lhs[fr$op == "=~"]),
    paths = sprintf("%s<-%s", fr$lhs[fr$op == "~"], fr$rhs[fr$op == "~"]),
    covs  = unlist(lapply(which(fr$op == "~~" & ((fr$lhs %in% fn & fr$rhs %in% names(cs$outs)) |
                                                 (fr$rhs %in% fn & fr$lhs %in% names(cs$outs)))),
                          function(i) { a <- c(fr$lhs[i], fr$rhs[i]); a <- a[a %in% fn]
                                        b <- setdiff(c(fr$lhs[i], fr$rhs[i]), a)
                                        paste0(a, "~~", b) })),
    rescovs = vapply(which(fr$op == "~~" & grepl("^y", fr$lhs) & grepl("^y", fr$rhs)),
                     function(i) paste0(fr$lhs[i], "~~", fr$rhs[i]), ""),
    fixed_nonzero = if (nrow(fx) > sum(fx$op == "~~" & fx$lhs == fx$rhs)) "fixed nonzero" else character(0),
    equalities = if (any(pt$op == "==") || anyDuplicated(pt$label[nzchar(pt$label) & pt$free > 0]) > 0)
                   "equality" else character(0))
  if (is.null(fit_pat$covs)) fit_pat$covs <- character(0)
  stopifnot(isTRUE(closed_class(fit_pat)))
  stopifnot(setequal(fit_pat$paths, cs$pat$paths), setequal(fit_pat$covs, cs$pat$covs))

  # ---- extract ---------------------------------------------------------------------
  e1 <- lavInspect(f1, "est"); e0 <- lavInspect(f0, "est")
  Lb <- e1$lambda[bn, fn, drop = FALSE]
  Phi_bb <- e1$psi[fn, fn, drop = FALSE]
  th <- diag(e1$theta)[bn]; names(th) <- bn
  stopifnot(max(abs(diag(Phi_bb) - 1)) < 1e-12, !anyNA(Lb))
  V <- vcov(f1); stopifnot(nrow(V) == nrow(ft), !anyNA(V),
                           max(abs(sqrt(diag(V)) - ft$se)) < 1e-12)
  dimnames(V) <- list(ft$label, ft$label)
  ll <- which(lower.tri(V, diag = TRUE), arr.ind = TRUE)
  # diagnostic (not asserted): Lambda (I-B)^-1 Psi (I-B)^-T Lambda' + Theta, built from the estimate matrices (lavaan's own
  # stored implied matrix is not recomputed after rotation), is unchanged by the rotation
  impl <- function(e) { lv <- colnames(e$lambda); q <- length(lv)
    B <- if (is.null(e$beta)) matrix(0, q, q) else e$beta[lv, lv, drop = FALSE]
    IB <- solve(diag(q) - B)
    e$lambda %*% IB %*% e$psi[lv, lv, drop = FALSE] %*% t(IB) %*% t(e$lambda) + e$theta[yn, yn] }
  imp1 <- impl(e1); imp0 <- impl(e0)
  d_imp <- max(abs(imp1 - imp0))

  # ---- check 4: constraint residual ---------------------------------------------------
  mod <- f1@Model
  xr  <- lavaan:::lav_model_get_parameters(mod)
  rr  <- lavaan:::lav_model_efa_rotate_border_x(xr, lavmodel = mod,
           lavoptions = f1@Options, lavpartable = f1@ParTable)

  # ---- check 3: I1, raw block rows ----------------------------------------------------
  Q_raw  <- geomin_Q(Lb, eps)
  s_i1   <- gpa_oblq_norm(Lb, Phi_bb, eps)
  s_stdov_j <- sqrt(diag(Lb %*% Phi_bb %*% t(Lb)) + th)      # block part + residual (c1 Q4)
  Lb_std <- Lb / s_stdov_j
  s_std  <- gpa_oblq_norm(Lb_std, Phi_bb, eps)
  chk(s_i1 <= TOL_I1, sprintf("case %s check 3: I1 stationarity %.3e > %.0e", nm, s_i1, TOL_I1))

  # ---- check 2: permuted item order ---------------------------------------------------
  # Item order and variable order are permuted (block items reversed, the items of each
  # outside factor reversed, a shared item once). Three properties (header, check 2):
  #  P2 SANITY   original-order statistics route fS vs the raw-data fit f1;
  #  P3 DECIDING permuted statistics route fPa vs the original-order route fS
  #              (same route, same start; only the permutation differs);
  #  P1 DIAGNOSTIC raw-data permuted refit fp vs f1, never asserted, never a reference.
  # Alignment: RULE-BASED (dwlsmv_canon on both fits in the original item order, signed permutations composed); the
  # exhaustive search over m! x 2^m signed permutations is a cross-check only; the same signed permutation is applied
  # to paths from block factors, block-outside covariances, block Phi and the vcov.
  blk_p  <- rev(cs$blk)
  outs_p <- lapply(cs$outs, rev)
  ord_p  <- c(blk_p, unlist(outs_p, use.names = FALSE))
  ord_p  <- ord_p[!duplicated(ord_p)]                       # a shared item appears once
  stopifnot(setequal(ord_p, seq_along(yn)))
  vp <- sprintf("y%d", ord_p); np <- length(yn)

  # Stage-1 statistics of the ORIGINAL raw-data fit, in its internal order
  sa1  <- lavInspect(f1, "sampstat")
  S0   <- matrix(as.numeric(sa1$cov), np, np, dimnames = dimnames(sa1$cov))
  th0  <- as.numeric(sa1$th); names(th0) <- names(sa1$th)
  mn0  <- setNames(rep(0, np), yn)                          # ordered items: no means
  wo0  <- lavInspect(f1, "wls.obs"); wl0 <- names(wo0)
  nw   <- length(wl0)
  Gam0 <- matrix(as.numeric(lavInspect(f1, "gamma")), nw, nw)
  Wv0  <- matrix(as.numeric(lavInspect(f1, "wls.v")), nw, nw)
  stopifnot(nw == length(th0) + np * (np - 1) / 2, identical(wl0[seq_along(th0)], names(th0)),
            max(abs(as.numeric(wo0)[seq_along(th0)] - th0)) < 1e-14)

  # statistics reordered to variable order `vo`: thresholds by variable in `vo`, then the
  # correlations in lavaan's order (column-major lower triangle, label "col~~row")
  stats_for_order <- function(vo) {
    thn <- unlist(lapply(vo, function(v) names(th0)[startsWith(names(th0), paste0(v, "|"))]))
    cn  <- character(0)
    for (j in seq_len(np - 1)) for (i in (j + 1):np) cn <- c(cn, paste0(vo[j], "~~", vo[i]))
    lab <- c(thn, cn)
    ol  <- vapply(lab, function(z) {
             if (z %in% wl0) return(z)
             q <- strsplit(z, "~~", fixed = TRUE)[[1]]; paste0(q[2], "~~", q[1]) }, "")
    ix  <- match(ol, wl0)
    stopifnot(!anyNA(ix), !anyDuplicated(ix), length(ix) == nw)
    th  <- th0[thn]
    attr(th, "th.idx") <- rep(seq_along(vo), times = vapply(vo, function(v)
      sum(startsWith(names(th0), paste0(v, "|"))), integer(1)))
    list(S = S0[vo, vo], mean = mn0[vo], th = th, nacov = Gam0[ix, ix], wls.v = Wv0[ix, ix], ix = ix,
         labels = lab, wls_obs = c(th0[thn], vapply(cn, function(z) {
           q <- strsplit(z, "~~", fixed = TRUE)[[1]]; S0[q[1], q[2]] }, numeric(1))))
  }
  # largest absolute difference between the original Stage-1 statistics (wls.obs, which holds the
  # thresholds, NACOV, WLS.V) and those lavaan holds in `fit`, mapped back through st$ix. Must be 0.
  stat_diff <- function(fit, st) {
    wf <- as.numeric(lavInspect(fit, "wls.obs"))
    gf <- matrix(as.numeric(lavInspect(fit, "gamma")), nw, nw)
    vf <- matrix(as.numeric(lavInspect(fit, "wls.v")), nw, nw)
    wb <- numeric(nw); wb[st$ix] <- wf
    gb <- matrix(0, nw, nw); gb[st$ix, st$ix] <- gf
    vb <- matrix(0, nw, nw); vb[st$ix, st$ix] <- vf
    max(abs(wb - as.numeric(wo0)), abs(gb - Gam0), abs(vb - Wv0))
  }
  # the sample-statistics route. start = "simple" is REQUIRED: with the default start,
  # lavaan 0.7.3 stops ("missing value where TRUE/FALSE needed" in lav_start) when given
  # sample statistics for ordered items.
  fit_from_stats <- function(st, vo, blk_order, outs_order, wenv) {
    args <- list(model = model_syntax(cs, blk_order, outs_order),
                 sample.cov = st$S, sample.mean = st$mean, sample.th = st$th,
                 sample.nobs = as.integer(N), nacov = st$nacov, wls.v = st$wls.v,
                 ordered = vo, estimator = "WLSMV", parameterization = "delta",
                 test = "scaled.shifted", std.lv = TRUE, information.bread = BREAD,
                 rotation = "geomin", start = "simple",
                 rotation.args = list(geomin_epsilon = eps, rstarts = RSTARTS,
                                      row_weights = "none", std_ov = STD_OV,
                                      gpa_tol = GPA_TOL, gpa_algorithm = GPA_ALG,
                                      max_iter = MAX_ITER, order_lv_by = "index",
                                      orthogonal = FALSE))
    args <- c(args, OPTIM_EXTRA)
    fit <- withCallingHandlers({
      fit <- do.call(lavaan::sem, args)
      stopifnot(lavInspect(fit, "converged"),
                identical(names(lavInspect(fit, "wls.obs")), st$labels),                 # ordering assumption
                stat_diff(fit, st) == 0)                                              # statistics reached lavaan EXACTLY (mapped back)
      fit
    }, warning = function(w) { wenv$w <- c(wenv$w, trimws(conditionMessage(w))); invokeRestart("muffleWarning") })
    fit
  }
  # warnings raised by post-fit calls (vcov, parameter table, fit measures) are recorded too.
  # Check 5's stop-on-any-warning applies to the raw-data fits (above, and the permuted raw-data refit);
  # warnings of the sample-statistics route are RECORDED verbatim, not fatal: lavaan 0.7.3 emits
  # 'some estimated ov variances are negative' from fitMeasures() on route fits of some cases (the
  # estimated residual variances are positive; the raw-data fits do not warn). Reported to the main session.
  nwarn_extra <- 0L
  with_wrn <- function(expr, what) {
    w <- character(0)
    r <- withCallingHandlers(expr, warning = function(z) {
      w <<- c(w, trimws(conditionMessage(z))); invokeRestart("muffleWarning") })
    if (length(w)) {
      wrn_log <<- c(wrn_log, paste0("case ", nm, " (", what, "): ", w))
      nwarn_extra <<- nwarn_extra + length(w)
    }
    r
  }
  warn_gate <- function(wenv, what) {
    if (length(wenv$w)) wrn_log <<- c(wrn_log, paste0("case ", nm, " (", what, "): ", wenv$w))
    stopifnot(!any(grepl("GP rotation|half-stepping|converge", wenv$w)))
    if (length(wenv$w) && what == "permuted raw-data refit")
      stop("check 5: lavaan warned in the ", what, " of case ", nm, ": ", paste(wenv$w, collapse = " | "))
  }

  # ---- canonical form and rule-based alignment (spec Module 12, "Sign and column order") ----
  # Alignment between two fits is NEVER chosen from agreement: both fits' block rows are taken
  # by item label in the ORIGINAL item order, each is put in dwlsmv's canonical form
  # (dwlsmv_canon), and the two signed permutations are composed. The exhaustive search over
  # m! x 2^m signed permutations is kept only as a CROSS-CHECK (it must pick the same one) and
  # for its best and second-best max|Lambda difference, recorded as diagnostics.
  blk_lambda <- function(fit, rows) lavInspect(fit, "est")$lambda[rows, fn, drop = FALSE]
  blk_phi    <- function(fit) lavInspect(fit, "est")$psi[fn, fn, drop = FALSE]
  agreement_search <- function(Lr, Lp) {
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
  # alignment of `fp` to `ref`: Lambda_ref[, j] ~ s[j] * Lambda_fp[, prm[j]]
  rule_align <- function(ref, fp) {
    Lr <- blk_lambda(ref, bn); Lp <- blk_lambda(fp, bn)
    cr <- dwlsmv_canon(Lr, blk_phi(ref)); cp <- dwlsmv_canon(Lp, blk_phi(fp))
    prm <- integer(m); s <- numeric(m)
    prm[cr$perm] <- cp$perm; s[cr$perm] <- cr$signs * cp$signs
    stopifnot(identical(sort(prm), seq_len(m)), all(s %in% c(-1, 1)))   # a signed permutation
    ag <- agreement_search(Lr, Lp)
    stopifnot(identical(ag$best$prm, as.integer(prm)), identical(ag$best$s, unname(s)))  # cross-check
    list(prm = prm, s = s, d_rule = max(abs(Lr - sweep(Lp[, prm, drop = FALSE], 2, s, "*"))),
         d_best = ag$d_best, d_second = ag$d_second)
  }
  # a fit, in ITS OWN block item order, is already in canonical form (identity, all +)
  canon_identity <- function(fit, rows, what) {
    cn <- dwlsmv_canon(blk_lambda(fit, rows), blk_phi(fit))
    if (!identical(as.integer(cn$perm), seq_len(m)) || any(cn$signs != 1))
      stop("canonical form: ", what, " of case ", nm, " is not canonical in its own item order (perm ",
           paste(cn$perm, collapse = ""), ", signs ", paste(cn$signs, collapse = " "), ")")
    cn
  }
  # relabel `fp`'s parameters to `ref`'s through the alignment. The signed permutation acts on
  # EXACTLY the parameters that involve a block factor; every other label maps to itself, sign +1.
  map_params <- function(ref, fp, al) {
    ftr <- free_table(ref, cs); fpt <- free_table(fp, cs)
    stopifnot(setequal(fpt$label, ftr$label))
    prm <- al$prm; s <- al$s
    is_blk <- function(v) grepl("^F[0-9]+$", v)
    map_name <- function(v) if (is_blk(v)) sprintf("F%d", prm[as.integer(sub("^F", "", v))]) else v
    sign_of <- function(nms) { z <- 1; for (v in nms) if (is_blk(v)) z <- z * s[as.integer(sub("^F", "", v))]; z }
    involved <- mapply(function(l, r) is_blk(l) || is_blk(r), ftr$lhs, ftr$rhs)
    idx_p <- integer(nrow(ftr)); sgn <- numeric(nrow(ftr))
    for (i in seq_len(nrow(ftr))) {
      pl <- lab_of(ftr$op[i], map_name(ftr$lhs[i]), map_name(ftr$rhs[i]), pos)
      idx_p[i] <- match(pl, fpt$label)
      sgn[i] <- if (ftr$op[i] == "|") 1 else sign_of(c(ftr$lhs[i], ftr$rhs[i]))
      if (!involved[i]) stopifnot(pl == ftr$label[i], sgn[i] == 1)         # identity outside the block
    }
    stopifnot(!anyNA(idx_p), !anyDuplicated(idx_p))
    # the set that must be transformed, from the declaration: Fk=~y for every block item (shared
    # included), Fk~~Fl, G~Fk (paths from block factors), G~~Fk (block-outside covariances)
    pa <- strsplit(cs$pat$paths, "<-", fixed = TRUE)
    pa_blk <- cs$pat$paths[vapply(pa, function(z) z[2] %in% fn, logical(1))]
    exp_inv <- c(as.vector(outer(fn, bn, function(f, y) paste0(f, "=~", y))),
                 if (m > 1) vapply(combn(fn, 2, simplify = FALSE), function(z) lab_of("~~", z[1], z[2], pos), "") else character(0),
                 sub("^(.*)<-(.*)$", "\\1~\\2", pa_blk),
                 vapply(strsplit(cs$pat$covs, "~~", fixed = TRUE), function(z) lab_of("~~", z[1], z[2], pos), ""))
    stopifnot(setequal(ftr$label[involved], exp_inv), sum(involved) == length(exp_inv))
    list(ftr = ftr, fpt = fpt, idx = idx_p, sgn = sgn, n_involved = sum(involved), n_identity = sum(!involved))
  }
  xr <- numeric(0)                         # extra check rows of this case (diagnostics, canonical-form record)

  # f1, the fit that supplies every fixture value, is already canonical in its own item order,
  # and key 1 decides every adjacent pair of its columns
  cn1 <- canon_identity(f1, bn, "the raw-data fit f1")
  if (m > 1 && any(cn1$decided != 1))
    stop("canonical form: key 1 does not decide every adjacent pair in f1 of case ", nm,
         " (deciding keys ", paste(cn1$decided, collapse = " "), ")")
  for (k in seq_len(m)) xr[[paste0("canon_key1_", fn[k])]] <- cn1$key1[k]
  xr[["canon_key1_mingap"]]  <- if (m > 1) min(diff(cn1$key1)) else NA_real_
  xr[["canon_decided_maxkey_f1"]] <- if (m > 1) max(cn1$decided) else NA_real_
  xr[["canon_signmargin_minsum"]] <- min(cn1$sums)
  xr[["canon_membership_margin"]] <- min(abs(sweep(abs(Lb), 2, apply(abs(Lb), 2, max), "/") - 0.8))
  xr[["canon_identity_f1"]] <- 1

  # P2 (sanity): the ORIGINAL-order model fitted from the original Stage-1 statistics
  # through the sample-statistics route vs the original raw-data fit f1. Same statistics
  # (asserted EXACTLY equal inside fit_from_stats), different start (simple vs default).
  wenv_s <- new.env(); wenv_s$w <- character(0)
  st_o <- stats_for_order(yn)
  set.seed(seeds[[nm]])
  fS <- fit_from_stats(st_o, yn, cs$blk, cs$outs, wenv_s)
  warn_gate(wenv_s, "P2 fit from statistics")
  p2_stat <- stat_diff(fS, st_o)
  fSt <- with_wrn(free_table(fS, cs), "P2 fit, parameter table")
  stopifnot(identical(fSt$label, ft$label))
  f1min <- unname(fitMeasures(f1, "fmin"))
  p2_fmin <- abs(unname(with_wrn(fitMeasures(fS, "fmin"), "P2 fit, fit measures")) - f1min) / abs(f1min)
  al2 <- rule_align(f1, fS); map2 <- map_params(f1, fS, al2)
  p2_est  <- max(abs(map2$ftr$est - map2$sgn * map2$fpt$est[map2$idx]))
  canon_identity(fS, bn, "the original-order statistics-route fit fS")
  xr[["canon_identity_fS"]] <- 1
  xr[["p2_align_best"]] <- al2$d_best; xr[["p2_align_second"]] <- al2$d_second; xr[["p2_align_rule"]] <- al2$d_rule
  p2_df   <- abs(fS@test$scaled.shifted$df - f1@test$scaled.shifted$df)
  cat(sprintf("case %-3s P2 sanity (original order, statistics route vs raw data): stats maxdiff %g  fmin rel %.2e (<= %.0e)  est abs %.2e (<= %.0e)  df diff %g\n",
              nm, p2_stat, p2_fmin, SAN_FMIN, p2_est, SAN_EST, p2_df))
  chk(p2_fmin <= SAN_FMIN, sprintf("case %s P2: fmin rel %.3e > %.0e", nm, p2_fmin, SAN_FMIN))
  chk(p2_est  <= SAN_EST,  sprintf("case %s P2: estimate abs %.3e > %.0e", nm, p2_est, SAN_EST))
  chk(p2_df == 0,          sprintf("case %s P2: df differs by %g", nm, p2_df))

  # comparison of a permuted fit `fp` with a reference fit `ref` through the RULE-BASED alignment.
  # Chi-square-type rows are compared RELATIVELY, every other fit index absolutely.
  chi_rows <- c("chisq.scaled", "baseline.chisq", "baseline.chisq.scaled")
  compare_perm <- function(fp, ref) {
    al  <- rule_align(ref, fp)
    mpp <- map_params(ref, fp, al)
    ftr <- mpp$ftr; fpt <- mpp$fpt; idx_p <- mpp$idx; sgn <- mpp$sgn
    Vr  <- vcov(ref); dimnames(Vr) <- list(ftr$label, ftr$label)
    Vp  <- vcov(fp); dimnames(Vp) <- list(fpt$label, fpt$label)
    Vm  <- Vp[idx_p, idx_p] * outer(sgn, sgn)
    sdv <- sqrt(diag(Vr))
    fr  <- unname(fitMeasures(ref, "fmin")); ssr <- ref@test$scaled.shifted; ssp <- fp@test$scaled.shifted
    fmr <- fitMeasures(ref, FM); fmp <- fitMeasures(fp, FM)
    ci  <- FM %in% chi_rows
    list(align = al$d_rule, second = al$d_second, prm = al$prm, s = al$s,
         est = max(abs(ftr$est - sgn * fpt$est[idx_p])),
         se  = max(abs(ftr$se - fpt$se[idx_p]) / ftr$se),
         V   = max(abs(Vr - Vm)), Vc = max(abs((Vr - Vm) / outer(sdv, sdv))),
         fmin = abs(fr - unname(fitMeasures(fp, "fmin"))) / abs(fr),
         T3  = abs(ssr$stat - ssp$stat) / abs(ssr$stat),
         df  = abs(ssr$df - ssp$df),
         chi = max(abs(fmp[ci] - fmr[ci]) / abs(fmr[ci])),
         sf  = max(abs(fmp[!ci] - fmr[!ci])),
         chiv = abs(fmp[ci] - fmr[ci]) / abs(fmr[ci]), sfv = abs(fmp[!ci] - fmr[!ci]),
         n_involved = mpp$n_involved, n_identity = mpp$n_identity)
  }
  ss1 <- f1@test$scaled.shifted
  fm1 <- fitMeasures(f1, FM)

  # P3 (DECIDING): the permuted statistics route vs the ORIGINAL-ORDER statistics route
  # (same route, same start = simple; only the permutation differs)
  wenv_a <- new.env(); wenv_a$w <- character(0)
  st_p <- stats_for_order(vp)
  set.seed(seeds[[nm]])
  fPa <- fit_from_stats(st_p, vp, blk_p, outs_p, wenv_a)
  warn_gate(wenv_a, "P3 permuted fit from statistics")
  p3_stat <- stat_diff(fPa, st_p)
  canon_identity(fPa, sprintf("y%d", blk_p), "the permuted statistics-route fit fPa")
  xr[["canon_identity_fPa"]] <- 1
  mp <- with_wrn(compare_perm(fPa, fS), "P3 comparison, post-fit calls")
  cat(sprintf("case %-3s P3 DECIDING (permuted route vs original-order route): stats maxdiff %g  align max|dL| %.2e perm %s sign %s | fmin %.2e T3 %.2e df %g chi-rel %.2e scalefree %.2e est %.2e se %.2e vcov %.2e (corr %.2e)\n",
              nm, p3_stat, mp$align, paste(mp$prm, collapse = ""), paste(ifelse(mp$s > 0, "+", "-"), collapse = ""),
              mp$fmin, mp$T3, mp$df, mp$chi, mp$sf, mp$est, mp$se, mp$V, mp$Vc))
  chk(mp$fmin <= TOL_FMIN, sprintf("case %s P3: fmin rel diff %.3e > %.0e", nm, mp$fmin, TOL_FMIN))
  chk(mp$T3   <= TOL_T3,   sprintf("case %s P3: T3 rel diff %.3e > %.0e", nm, mp$T3, TOL_T3))
  chk(mp$df == 0,          sprintf("case %s P3: df differs by %g", nm, mp$df))
  chk(mp$chi  <= TOL_CHI,  sprintf("case %s P3: chi-square-type fit index REL diff %.3e > %.0e (%s)", nm, mp$chi, TOL_CHI,
                                   paste(sprintf("%s %.2e", FM[FM %in% chi_rows], mp$chiv), collapse = ", ")))
  chk(mp$sf   <= TOL_FIT,  sprintf("case %s P3: scale-free fit index abs diff %.3e > %.0e (%s)", nm, mp$sf, TOL_FIT,
                                   paste(sprintf("%s %.2e", FM[!(FM %in% chi_rows)], mp$sfv), collapse = ", ")))
  chk(mp$est  <= TOL_EST,  sprintf("case %s P3: estimate abs diff %.3e > %.0e", nm, mp$est, TOL_EST))
  chk(mp$se   <= TOL_SE,   sprintf("case %s P3: SE rel diff %.3e > %.0e", nm, mp$se, TOL_SE))

  # P3 vs the original RAW-data fit: diagnostic, never asserted
  m3 <- with_wrn(compare_perm(fPa, f1), "P3-vs-raw comparison, post-fit calls")

  # P1 (DIAGNOSTIC): raw-data permuted refit vs the original raw-data fit; never asserted,
  # never a numerical reference
  datp <- dat[, vp]
  wenv_p <- new.env(); wenv_p$w <- character(0)
  set.seed(seeds[[nm]])
  fp <- fit_one(datp, cs, blk_p, outs_p, "geomin", eps, wenv_p)
  stopifnot(lavInspect(fp, "converged"))
  warn_gate(wenv_p, "permuted raw-data refit")
  canon_identity(fp, sprintf("y%d", blk_p), "the permuted raw-data refit fp")
  xr[["canon_identity_fp"]] <- 1
  md <- with_wrn(compare_perm(fp, f1), "P1 comparison, post-fit calls")
  sap <- lavInspect(fp, "sampstat")
  d_s1cov <- max(abs(sa1$cov - sap$cov[rownames(sa1$cov), colnames(sa1$cov)]))
  d_s1th  <- max(abs(sa1$th - sap$th[names(sa1$th)]))
  cat(sprintf("case %-3s P3-vs-raw diagnostic: fmin %.2e T3 %.2e chi-rel %.2e scalefree %.2e est %.2e se %.2e\n",
              nm, m3$fmin, m3$T3, m3$chi, m3$sf, m3$est, m3$se))
  cat(sprintf("case %-3s P1 diagnostic (raw-data permuted refit vs raw): fmin %.2e T3 %.2e chi-rel %.2e scalefree %.2e est %.2e se %.2e | stage-1 cov %.2e th %.2e\n",
              nm, md$fmin, md$T3, md$chi, md$sf, md$est, md$se, d_s1cov, d_s1th))

  for (z in list(list("p3", mp), list("p3raw", m3), list("p1", md))) {
    xr[[paste0(z[[1]], "_align_best")]] <- z[[2]]$align       # equals the rule-based alignment's max|dLambda| (asserted)
    xr[[paste0(z[[1]], "_align_second")]] <- z[[2]]$second
  }
  xr[["scope_n_involved"]] <- mp$n_involved; xr[["scope_n_identity"]] <- mp$n_identity

  # ---- records (fixture values come from the ORIGINAL raw-data fit f1 only) ---------------
  idx <- sapply(seq_len(m), function(k) mean(which(abs(Lb[, k]) >= 0.8 * max(abs(Lb[, k])))))
  names(idx) <- fn
  fm1v <- unname(fm1); fmin1 <- unname(fitMeasures(f1, "fmin"))
  nwarn <- length(wenv$w) + length(wenv_s$w) + length(wenv_a$w) + length(wenv_p$w) + nwarn_extra
  rows[[nm]] <- rbind(
    data.frame(case = nm, quantity = "test",
               label = c("T", "df", "trM", "trM2", "a", "b", "T3"),
               value = c(f1@test$standard$stat, ss1$df, ss1$trace.UGamma, ss1$trace.UGamma2,
                         1 / ss1$scaling.factor, ss1$shift.parameter, ss1$stat)),
    data.frame(case = nm, quantity = "fit", label = c(FM, "fmin"), value = c(fm1v, fmin1)),
    data.frame(case = nm, quantity = "rot",
               label = c("eps", "Q", "N", "gpa_tol", paste0("r", seq_along(rr))),
               value = c(eps, Q_raw, N, GPA_TOL, rr)),
    data.frame(case = nm, quantity = "est", label = ft$label, value = ft$est),
    data.frame(case = nm, quantity = "se",  label = ft$label, value = ft$se),
    data.frame(case = nm, quantity = "order",
               label = c(paste0("index_", fn), "minabs_over_sqrteps"),
               value = c(idx, min(abs(Lb)) / sqrt(eps))),
    data.frame(case = nm, quantity = "check",
               label = c("closed_class_declared", "closed_class_fitted", "n_free_expected", "n_free",
                         "p2_stats_maxabsdiff", "p2_fmin_reldiff", "p2_est_maxabsdiff", "p2_df_absdiff",
                         "p3_stats_maxabsdiff", "p3_align_maxabs_lambda", "p3_fmin_reldiff", "p3_T3_reldiff",
                         "p3_df_absdiff", "p3_chi_maxreldiff", "p3_scalefree_fit_maxabsdiff",
                         "p3_est_maxabsdiff", "p3_se_maxreldiff", "p3_vcov_maxabsdiff", "p3_vcov_corrscale_maxabsdiff",
                         "p3raw_diag_fmin_reldiff", "p3raw_diag_T3_reldiff", "p3raw_diag_df_absdiff",
                         "p3raw_diag_chi_maxreldiff", "p3raw_diag_scalefree_fit_maxabsdiff",
                         "p3raw_diag_est_maxabsdiff", "p3raw_diag_se_maxreldiff",
                         "p1_diag_fmin_reldiff", "p1_diag_T3_reldiff", "p1_diag_df_absdiff",
                         "p1_diag_chi_maxreldiff", "p1_diag_scalefree_fit_maxabsdiff",
                         "p1_diag_est_maxabsdiff", "p1_diag_se_maxreldiff",
                         "p1_stage1_cov_maxabs_diag", "p1_stage1_th_maxabs_diag",
                         "i1_stationarity_raw", "i1_stationarity_stdov_diag",
                         "i1_Q_raw", "i1_Q_stdov_diag", "stdov_scale_min", "stdov_scale_max",
                         "constraint_maxabs", "implied_cov_rot_vs_unrot_maxabs_diag", "min_resid_var_raw_diag",
                         "min_resid_var_p2route_diag", "min_resid_var_p3route_diag", "n_warnings"),
               value = c(1, 1, n_exp, nrow(ft),
                         p2_stat, p2_fmin, p2_est, p2_df,
                         p3_stat, mp$align, mp$fmin, mp$T3, mp$df, mp$chi, mp$sf, mp$est, mp$se, mp$V, mp$Vc,
                         m3$fmin, m3$T3, m3$df, m3$chi, m3$sf, m3$est, m3$se,
                         md$fmin, md$T3, md$df, md$chi, md$sf, md$est, md$se,
                         d_s1cov, d_s1th,
                         s_i1, s_std, Q_raw, geomin_Q(Lb_std, eps),
                         min(s_stdov_j), max(s_stdov_j), max(abs(rr)), d_imp, minrv(f1), minrv(fS), minrv(fPa), nwarn)))
  rows[[nm]] <- rbind(rows[[nm]], data.frame(case = nm, quantity = "check", label = names(xr), value = unname(xr)))
  vrows[[nm]] <- data.frame(case = nm, row = ft$label[ll[, 1]], col = ft$label[ll[, 2]],
                            value = V[ll])
  chk_log <- c(chk_log, sprintf(
    "case %s: I1 stationarity raw %.3e (tol %.0e), std_ov diagnostic %.3e; P2 fmin rel %.2e est abs %.2e; P3 fmin %.2e T3 %.2e chi-rel %.2e scalefree %.2e est %.2e se %.2e; P3-vs-raw diag chi-rel %.2e est %.2e; P1 diag chi-rel %.2e est %.2e; constraint max|r| %.2e",
    nm, s_i1, TOL_I1, s_std, p2_fmin, p2_est, mp$fmin, mp$T3, mp$chi, mp$sf, mp$est, mp$se,
    m3$chi, m3$est, md$chi, md$est, max(abs(rr))))
  cat(sprintf(paste0("case %-3s m=%d eps=%g N=%d  T3 %.4f df %d  Q %.10f  max|r| %.2e  ",
                     "I1 norm raw %.2e / std_ov diag %.2e  index %s  free %d  warnings %d\n"),
              nm, m, eps, N, ss1$stat, ss1$df, Q_raw, max(abs(rr)), s_i1, s_std,
              paste(sprintf("%.3f", idx), collapse = "/"), nrow(ft), nwarn))
}

if (DIAG || length(FAILS)) {
  cat("\nDIAGNOSTIC MODE (DWLSMV_ESEM_DIAG): NOTHING IS EVER WRITTEN IN THIS MODE; failed checks:\n")
  cat(paste0("  ", FAILS), sep = "\n")
  stop("diagnostic mode: nothing written")
}
out  <- do.call(rbind, rows);  rownames(out)  <- NULL
vout <- do.call(rbind, vrows); rownames(vout) <- NULL
stopifnot(!anyNA(out$value), !anyNA(vout$value))
f1p <- file.path(OUT, "lavaan_esem.csv")
f2p <- file.path(OUT, "lavaan_esem_vcov.csv")
write_csv_lf(transform(out,  value = fmt17(value)), f1p)
write_csv_lf(transform(vout, value = fmt17(value)), f2p)

write_manifest(MAN, c(f1p, f2p),
  seeds = as.list(seeds),
  extra = list(packages = c(
    paste("lavaan", as.character(packageVersion("lavaan")), "from separate library",
          if (nzchar(Sys.getenv("DWLSMV_LAVAAN_LIB"))) "DWLSMV_LAVAAN_LIB" else "%LOCALAPPDATA%/R/lib-lavaan-0.7-3",
          "(as 99p_)"),
    "estimator WLSMV, parameterization delta, test scaled.shifted, std.lv TRUE",
    "zero.add c(0.5, 0), zero.keep.margins TRUE (as 99g_, 99h_, 99p_)",
    "se robust.sem; information expected; information.bread expected; vcov(fit) singular by construction (rank n_u), not regularised",
    "rotation geomin, oblique, one efa('b') block of m factors inside sem(); geomin_epsilon by Mplus's rule (m = 2 .0001, m = 3 .001)",
    paste0("rotation.args: rstarts ", RSTARTS, " (seeded per case: ", SEED, " + sum(utf8ToInt(case))), row_weights none, ",
           "std_ov FALSE (comparator setting and, by Gate B point 3 decision I1, the convention), ",
           "gpa_tol ", format(GPA_TOL), ", gpa_algorithm ", GPA_ALG, ", max_iter ", MAX_ITER,
           ", order_lv_by index, orthogonal FALSE; rotation.se bordered"),
    "inputs: fixtures/data/esem_{i,ii,iii,iv,sh,rc}.csv (gen_esem_data.R)",
    paste("helper md5 fixtures/generate/esem_common.R", unname(tools::md5sum(file.path("fixtures", "generate", "esem_common.R")))),
    "check 2 (three properties, owner decision 2026-12-04 after measuring): P1 raw-data permuted refit, diagnostic only (p1_diag_*); P2 sanity, original-order Stage-1-statistics route vs raw-data fit (statistics exactly equal, df exact, fmin rel 1e-7, est abs 1e-5); P3 deciding, permuted statistics route vs original-order statistics route, same start = simple (fmin and T3 rel 1e-7, df exact, est abs 1e-5, SE rel 1e-4, scale-free fit indices abs 1e-7, chi-square-type rows rel 1e-7). Route: sem(sample.cov, sample.mean, sample.th with th.idx attribute, sample.nobs, nacov, wls.v), start = simple. Passing P2 does not establish P3.",
    "check 2's comparison design was changed after measuring (2026-12-04): the raw-data permuted refit showed lavaan Stage-1 polychoric order noise up to 3.5e-8, which breaks the 1e-7 criteria on large fit indices and on case ii's fmin/T3; the owner decided P1/P2/P3 and the relative chi-square criterion; all other bounds unchanged. Warnings on route fits are recorded verbatim, not fatal.",
    sprintf("tolerances fixed by the main session before any run: fmin rel %.0e, T3 rel %.0e, fit indices abs %.0e, estimates abs %.0e, SE rel %.0e, I1 stationarity %.0e",
            TOL_FMIN, TOL_T3, TOL_FIT, TOL_EST, TOL_SE, TOL_I1),
    "measured check values (also in lavaan_esem.csv, quantity check):", chk_log,
    if (length(wrn_log)) c("lavaan warnings, verbatim:", wrn_log) else "lavaan warnings: none in any fit",
    R.version.string)))

cat("lavaan_esem.csv, lavaan_esem_vcov.csv and", MAN, "written.\n")
