# ---------------------------------------------------------------------------
# Drafted by a read-only agent (release C, session 20, unit C8, 2026-12-10) from the
# main session's brief. EXECUTED by the main session 2026-12-10 from the repository root
# (R 4.6.0, lavaan 0.7-3), first run, unchanged: all checks c1-c7 held, every measured
# value 0 (reproduction of lavaan_esem.csv exact; vcov symmetric; free block equal to
# lavInspect; sqrt(diag) equal to se).
#
# dwlsmv fixture generation -- tier 2: lavaan 0.7-3 STANDARDIZED references for
# single-block ordinal ESEM (release C, unit C8, Gate H; derivation @sec-esem-std,
# ESS4; spec Module 12 and D7)
#
# The six tier-2 cases of gen_esem_lavaan.R (esem_i, _ii, _iii, _iv, _sh, _rc) are fitted
# EXACTLY as gen_esem_lavaan.R fits them: same data files, same declarations, same lavaan
# syntax (copied: CASES, mkcase, model_syntax, make_pos, lab_of, free_table, fit_one),
# same options, same per-case seed set immediately before the rotated fit (SEED
# 20261204 + sum(utf8ToInt(case))), same alignment rule (dwlsmv_canon, copied verbatim
# with its self-test). The unrotated fit f0 of gen_esem_lavaan.R is not refitted: it has
# no influence on f1 (set.seed overwrites the RNG state, derivation ESS4 states it), and
# REPRODUCTION is asserted instead: f1's est and se rows equal the committed
# fixtures/expected/lavaan_esem.csv rows for the same labels (est 1e-8 absolute, se 1e-6
# relative; chosen in drafting, before any run). If either fails the generator stops: the
# fit is not the fit the raw fixture came from, and nothing is loosened here.
#
# ALIGNMENT. f1, the fit that supplies every value, is already in dwlsmv's canonical sign
# and column order in its own item order (gen_esem_lavaan.R asserts it and so does this
# file: canon_identity()); lavaan_esem.csv's est rows are in that form and the existing
# tests compare dwlsmv's e(b) against them directly. The standardized rows and the
# standardized vcov are functions of f1's rotated coordinates, so they carry the same
# signs and column order; no further signed permutation is applied. A sign flip of a block
# factor would flip the sign of its rows' covariances and would be caught by the canon
# assertion, not repaired here.
#
# What is written (long form, as lavaan_esem.csv / lavaan_esem_vcov.csv)
#   fixtures/expected/lavaan_esem_std.csv       case, quantity, label, value
#     est_std  standardizedSolution(f1, type = "std.all")$est.std, every row of lavaan's
#              parameter table with operator =~, ~, ~~ or | (fixed rows included: the
#              fixed block-factor variances F1~~F1 (value 1), an endogenous outside
#              factor's fixed disturbance variance G~~G (a disturbance share, not 1), and
#              the Theta rows y~~y, which lavaan prints as std.all residual variances)
#     se_std   the matching se column
#     check    measured consistency values (see CHECKS)
#     Labels follow lavaan_esem.csv's convention (lab_of()): "F1=~y1", "G~F1", "F2~~F1",
#     "G~~F1", "y5~~y2" (the higher-positioned name first), "y1|t1", plus the two kinds
#     lavaan_esem.csv has no rows for: variances "F1~~F1", "G~~G" and Theta "y1~~y1".
#   fixtures/expected/lavaan_esem_std_vcov.csv  case, row, col, value
#     lower triangle (incl. diagonal) of lavaan's covariance matrix of those same
#     standardized rows, in parameter-table order, from lavaan:::lav_inspect_vcov(f1,
#     standardized = TRUE, type = "std.all", free_only = FALSE): the delta-method
#     Jacobian of lavaan's std.all map (complex step, lav_standardize_all_x) applied to
#     vcov(f1), the bordered, singular vcov of the rotated solution. free_only = TRUE
#     (what lavInspect(f1, "vcov.std.all") returns) would drop the fixed rows that still
#     have a standardized variance (G~~G, the Theta rows); it is the documented route and
#     is asserted equal to the free sub-block of the full matrix. Rows are keyed by label,
#     not by position, so dwlsmv's e(b) order (spec 4.8) does not enter.
#   fixtures/MANIFEST_lavaan_esem_std.json      versions, options, seeds, warnings,
#     md5 of the data files, of the fixtures this reproduces and of the helper files,
#     measured checks, and the standardizedSolution rows NOT written (operators ~*~ and
#     ~1 only; any other operator stops the run).
#
# WHAT THIS FIXTURE CERTIFIES. That lavaan 0.7-3's std.all solution and its delta-method
# covariance, at the rotated geomin solution of each of the six cases, are the values a
# dwlsmv standardized fit should reproduce: an independent implementation (lavaan's
# lav_standardize_all_x with a complex-step Jacobian, against dwlsmv's analytic J_g) of
# the map g and its Jacobian, combined with V_rot.
# WHAT IT SHARES (derivation ESS4, last paragraph). lavaan's bordered vcov is the input
# V on lavaan's side and dwlsmv's e(V) (J ACOV_u J') on the other, so the comparison is
# by construction a check of the V convention shared with lavaan_esem_vcov.csv, not of
# V_rot (that is the existing lavaan_esem_vcov comparison, ESS3(b) and C6). It shares the
# convention (std.all, delta parameterization, the disturbance-correlation rule for
# off-diagonal psi, lavaan's residual-correlation rule for rescov), the data, and the
# rotation criterion (I1, std_ov FALSE). It is one dataset per case at lavaan's estimate.
# It does not certify the sign-and-order rule applied to V_std, m >= 4, I2, an endogenous
# block, several groups or blocks, or the calibration of the standard errors.
#
# CHECKS (stop on failure; nothing is loosened). Fixed before the first run of this file
# unless marked "after probe" or "chosen in drafting":
#   c1  warnings: ANY warning in the fit of f1 stops the run (as gen_esem_lavaan.R);
#       warnings raised by the post-fit calls (standardizedSolution, the vcov calls) are
#       recorded verbatim in the manifest, not fatal.
#   c2  options of f1 as gen_esem_lavaan.R asserts them; se.delta.second.order must be
#       FALSE (the first-order delta method, so the comparison with dwlsmv's J_g V J_g'
#       is like with like).
#   c3  canon_identity(f1): the block is in dwlsmv's canonical sign and column order in
#       its own item order, key 1 deciding every adjacent pair (copied from
#       gen_esem_lavaan.R).
#   c4  reproduction of lavaan_esem.csv (est 1e-8 abs, se 1e-6 rel; chosen in drafting).
#   c5  rows: standardizedSolution and parTable have the same rows by (lhs op rhs); the
#       only operators other than =~ ~ ~~ | are ~*~ and ~1 (as ESS4); labels unique; no
#       missing est.std or se among the written rows.
#   c6  vcov: the full matrix is nrow(parTable) square and symmetric to 1e-12 relative to
#       max|V| (it is symmetrized by lavaan); its free sub-block equals
#       lavInspect(f1, "vcov.std.all") (1e-12 absolute, chosen in drafting); the free
#       parameters are in increasing parTable order (so the sub-block is in free order).
#   c7  sqrt(diag(V_std)) equals standardizedSolution's se on the written rows within
#       1e-10 absolute + 1e-10 relative (after probe: case i gave exactly 0; both come
#       from the same Jacobian).
#   Measured values of c4, c6, c7 are check rows in the CSV and the manifest.
#
# Read with stringcols(_all) and strtoreal(), delimiters(",") (a project rule). Values are
# written with 17 significant digits. Run from the repository root, after
# gen_esem_data.R and gen_esem_lavaan.R have produced the inputs:
#     Rscript fixtures/generate/gen_esem_std_lavaan.R
# fixtures/verify.R needs a line for MANIFEST_lavaan_esem_std.json (main session).
# ---------------------------------------------------------------------------
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

source(file.path("fixtures", "generate", "00_common.R"))

LAVAAN_LIB <- Sys.getenv("DWLSMV_LAVAAN_LIB",
                         file.path(Sys.getenv("LOCALAPPDATA"), "R", "lib-lavaan-0.7-3"))
stopifnot(dir.exists(LAVAAN_LIB),
          as.character(packageVersion("lavaan", lib.loc = LAVAAN_LIB)) == "0.7.3")
if (isNamespaceLoaded("lavaan"))
  stop("lavaan is already loaded from another library; start a fresh R session.")
library(lavaan, lib.loc = LAVAAN_LIB)
stopifnot(as.character(packageVersion("lavaan")) == "0.7.3",
          normalizePath(find.package("lavaan")) ==
            normalizePath(file.path(LAVAAN_LIB, "lavaan")))

OUT  <- file.path("fixtures", "expected")
MAN  <- file.path("fixtures", "MANIFEST_lavaan_esem_std.json")
SEED <- 20261204

GPA_TOL  <- 1e-12
GPA_ALG  <- "bb"
MAX_ITER <- 10000L
STD_OV   <- FALSE
BREAD    <- "expected"
RSTARTS  <- 30L

# check tolerances (see the header): c4 chosen in drafting; c6, c7 as stated there
TOL_REP_EST <- 1e-8; TOL_REP_SE <- 1e-6
TOL_SYM <- 1e-12; TOL_SUB <- 1e-12
TOL_SEV_ABS <- 1e-10; TOL_SEV_REL <- 1e-10

eps_rule <- function(m) if (m == 2) 1e-4 else if (m == 3) 1e-3 else 1e-2
case_seed <- function(nm) SEED + sum(utf8ToInt(nm))
source(file.path("fixtures", "generate", "esem_common.R"))
esem_selftest_closed_class()
case_sums_distinct(c("i", "ii", "iii", "iv", "sh", "rc"))

# --- declared cases (copied from gen_esem_lavaan.R) -----------------------------------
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

# --- labels (copied) --------------------------------------------------------------------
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
  stop("unexpected operator: ", op)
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

# --- fitting (copied; rotation geomin only) --------------------------------------------
fit_one <- function(dat, cs, blk_order, outs_order, rot, eps, wrn_env) {
  yn <- names(dat)
  mod <- model_syntax(cs, blk_order, outs_order)
  args <- list(model = mod, data = dat, ordered = yn, estimator = "WLSMV",
               parameterization = "delta", test = "scaled.shifted",
               zero.add = c(0.5, 0.0), zero.keep.margins = TRUE, std.lv = TRUE,
               information.bread = BREAD, rotation = rot)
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

fmt17 <- function(x) sprintf("%.17g", x)

# --- dwlsmv's canonical sign and column order (copied VERBATIM from gen_esem_lavaan.R;
# spec Module 12, "Sign and column order"; see that file for the rule's statement) -------
dwlsmv_canon <- function(Lb, Phi_bb = NULL, .mut = "none") {
  m <- ncol(Lb)
  sums <- colSums(Lb)
  refl <- if (.mut == "sign_ge") sums <= 0 else sums < 0     # mutation: zero sum reflected
  sg   <- ifelse(refl, -1, 1)
  L2   <- sweep(Lb, 2, sg, "*")
  key1 <- vapply(seq_len(m), function(j) mean(which(abs(L2[, j]) >= 0.8 * max(abs(L2[, j])))), numeric(1))
  key2 <- colSums(L2^2)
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
dwlsmv_canon_selftest <- function() {
  tests <- list(
    list(L = cbind(c(-.7, -.6, -.1, 0, 0, 0), c(0, 0, 0, .7, .7, .6)), perm = c(1, 2), signs = c(1, 1) * c(-1, 1), by = 1),
    list(L = cbind(c(.8, .8, .2, .2), c(.9, .9, .1, .1)), perm = c(2, 1), signs = c(1, 1), by = 2),
    list(L = cbind(c(.5, .5, .125, .25), c(.5, .5, .25, .125)), perm = c(2, 1), signs = c(1, 1), by = 3),
    list(L = cbind(c(.5, -.5, 0, 0), c(0, 0, .5, .5)), perm = c(1, 2), signs = c(1, 1), by = 1),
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

# a fit's block, in ITS OWN item order, must already be canonical (identity, all +)
canon_identity <- function(fit, rows, fn, m, nm) {
  e <- lavInspect(fit, "est")
  cn <- dwlsmv_canon(e$lambda[rows, fn, drop = FALSE], e$psi[fn, fn, drop = FALSE])
  if (!identical(as.integer(cn$perm), seq_len(m)) || any(cn$signs != 1))
    stop("canonical form: the fit of case ", nm, " is not canonical in its own item order (perm ",
         paste(cn$perm, collapse = ""), ", signs ", paste(cn$signs, collapse = " "), ")")
  if (m > 1 && any(cn$decided != 1))
    stop("canonical form: key 1 does not decide every adjacent pair in case ", nm,
         " (deciding keys ", paste(cn$decided, collapse = " "), ")")
  cn
}

# --- the committed raw fixtures this must reproduce ----------------------------------------
ref_est <- read.csv(file.path(OUT, "lavaan_esem.csv"), stringsAsFactors = FALSE)
ref_est <- ref_est[ref_est$quantity %in% c("est", "se"), ]
OPS <- c("=~", "~", "~~", "|")

rows <- list(); vrows <- list(); seeds <- numeric(0)
wrn_log <- character(0); notwritten <- character(0); chk_log <- character(0)
for (nm in names(CASES)) {
  cs  <- CASES[[nm]]; m <- cs$m; eps <- eps_rule(m)
  dat <- read.csv(file.path("fixtures", "data", cs$file)); dat[] <- lapply(dat, ordered)
  N   <- nrow(dat); yn <- names(dat); bn <- sprintf("y%d", cs$blk); fn <- sprintf("F%d", seq_len(m))
  pos <- make_pos(cs)
  stopifnot(isTRUE(closed_class(cs$pat)))

  # ---- the fit: gen_esem_lavaan.R's f1, same seed immediately before ------------------
  wenv <- new.env(); wenv$w <- character(0)
  seeds[nm] <- case_seed(nm)
  set.seed(seeds[[nm]])
  f1 <- fit_one(dat, cs, cs$blk, cs$outs, "geomin", eps, wenv)
  stopifnot(lavInspect(f1, "converged"))
  if (length(wenv$w))                                                    # c1
    stop("lavaan warned in the fit of case ", nm, ": ", paste(wenv$w, collapse = " | "))
  op <- lavInspect(f1, "options"); ra <- op$rotation.args               # c2
  stopifnot(ra$geomin_epsilon == eps, ra$rstarts == RSTARTS, ra$row_weights == "none",
            isFALSE(ra$std_ov), ra$gpa_tol == GPA_TOL, ra$gpa_algorithm == GPA_ALG,
            ra$max_iter == MAX_ITER, ra$order_lv_by == "index", isFALSE(ra$orthogonal),
            identical(op$rotation.se, "bordered"), isTRUE(op$std.lv),
            identical(op$information.bread, BREAD), identical(op$rotation, "geomin"),
            !isTRUE(op$se.delta.second.order))
  canon_identity(f1, bn, fn, m, nm)                                      # c3

  # ---- c4 reproduction of lavaan_esem.csv ------------------------------------------------
  ft <- free_table(f1, cs)
  rc <- ref_est[ref_est$case == nm, ]
  re <- setNames(rc$value[rc$quantity == "est"], rc$label[rc$quantity == "est"])
  rs <- setNames(rc$value[rc$quantity == "se"],  rc$label[rc$quantity == "se"])
  stopifnot(setequal(names(re), ft$label), setequal(names(rs), ft$label))
  rep_est <- max(abs(re[ft$label] - ft$est))
  rep_se  <- max(abs(rs[ft$label] - ft$se) / abs(rs[ft$label]))
  if (!(rep_est <= TOL_REP_EST))
    stop(sprintf("case %s c4: est differs from lavaan_esem.csv by %.3e > %.0e", nm, rep_est, TOL_REP_EST))
  if (!(rep_se <= TOL_REP_SE))
    stop(sprintf("case %s c4: se differs from lavaan_esem.csv by %.3e relative > %.0e", nm, rep_se, TOL_REP_SE))

  # ---- post-fit calls: warnings recorded, not fatal --------------------------------------
  with_wrn <- function(expr, what) {
    w <- character(0)
    r <- withCallingHandlers(expr, warning = function(z) {
      w <<- c(w, trimws(conditionMessage(z))); invokeRestart("muffleWarning") })
    if (length(w)) wrn_log <<- c(wrn_log, paste0("case ", nm, " (", what, "): ", w))
    r
  }
  pt <- parTable(f1)
  ss <- with_wrn(standardizedSolution(f1, type = "std.all"), "standardizedSolution")
  Vfull <- with_wrn(lavaan:::lav_inspect_vcov(f1, standardized = TRUE, type = "std.all",
                                              free_only = FALSE), "vcov.std.all, all rows")
  Vfree <- with_wrn(lavInspect(f1, "vcov.std.all"), "lavInspect vcov.std.all")

  # ---- c5 rows -----------------------------------------------------------------------------
  ptkey <- paste(pt$lhs, pt$op, pt$rhs); sskey <- paste(ss$lhs, ss$op, ss$rhs)
  stopifnot(nrow(ss) == nrow(pt), !anyDuplicated(ptkey), !anyDuplicated(sskey),
            setequal(ptkey, sskey))
  ss <- ss[match(ptkey, sskey), ]                       # parameter-table order
  stopifnot(identical(paste(ss$lhs, ss$op, ss$rhs), ptkey))
  keep <- pt$op %in% OPS
  other <- pt$op[!keep]
  stopifnot(all(other %in% c("~*~", "~1")))
  notwritten <- c(notwritten, sprintf("case %s: %d rows not written (%s): %s", nm, sum(!keep),
                                      paste(sprintf("%s x%d", names(table(other)), as.integer(table(other))), collapse = ", "),
                                      paste(ptkey[!keep], collapse = "; ")))
  lab <- mapply(lab_of, pt$op[keep], pt$lhs[keep], pt$rhs[keep], MoreArgs = list(pos = pos))
  lab <- unname(lab)
  stopifnot(!anyDuplicated(lab), !anyNA(ss$est.std[keep]), !anyNA(ss$se[keep]))

  # ---- c6 the covariance matrix ----------------------------------------------------------
  stopifnot(nrow(Vfull) == nrow(pt), ncol(Vfull) == nrow(pt), !anyNA(Vfull))
  sym <- max(abs(Vfull - t(Vfull))) / max(abs(Vfull))
  fi  <- which(pt$free > 0)
  stopifnot(identical(as.integer(pt$free[fi]), seq_along(fi)))          # free order = table order
  sub <- max(abs(Vfull[fi, fi] - Vfree))
  chk_ok <- sym <= TOL_SYM && sub <= TOL_SUB
  if (!chk_ok)
    stop(sprintf("case %s c6: symmetry %.3e (tol %.0e), free sub-block vs lavInspect %.3e (tol %.0e)",
                 nm, sym, TOL_SYM, sub, TOL_SUB))
  Vk <- Vfull[keep, keep, drop = FALSE]; Vk <- (Vk + t(Vk)) / 2
  dimnames(Vk) <- list(lab, lab)

  # ---- c7 sqrt(diag) against standardizedSolution's se -------------------------------------
  sev <- sqrt(pmax(diag(Vk), 0)); sel <- ss$se[keep]
  dse <- max(abs(sev - sel) - TOL_SEV_REL * abs(sel))
  dse_abs <- max(abs(sev - sel))
  if (!(dse <= TOL_SEV_ABS))
    stop(sprintf("case %s c7: sqrt(diag(V_std)) vs se: max |diff| %.3e", nm, dse_abs))

  # ---- records -------------------------------------------------------------------------------
  est_std <- ss$est.std[keep]
  chk <- data.frame(case = nm, quantity = "check",
                    label = c("n_written_rows", "n_not_written_rows", "n_free", "reproduce_est_maxabs",
                              "reproduce_se_maxrel", "vcov_symmetry_rel", "vcov_free_block_vs_lavInspect_maxabs",
                              "sqrt_diag_vs_se_maxabs", "min_est_std_theta_diag", "n_warnings_post_fit"),
                    value = c(sum(keep), sum(!keep), length(fi), rep_est, rep_se, sym, sub, dse_abs,
                              min(est_std[pt$lhs[keep] == pt$rhs[keep] & pt$op[keep] == "~~" &
                                          pt$lhs[keep] %in% yn]),
                              sum(grepl(paste0("^case ", nm, " "), wrn_log))))
  rows[[nm]] <- rbind(
    data.frame(case = nm, quantity = "est_std", label = lab, value = est_std),
    data.frame(case = nm, quantity = "se_std",  label = lab, value = sel),
    chk)
  ll <- which(lower.tri(Vk, diag = TRUE), arr.ind = TRUE)
  vrows[[nm]] <- data.frame(case = nm, row = lab[ll[, 1]], col = lab[ll[, 2]], value = Vk[ll])
  chk_log <- c(chk_log, sprintf(
    "case %s: %d rows written, %d not (%s); reproduce est %.2e abs, se %.2e rel; vcov symmetry %.2e, free block vs lavInspect %.2e, sqrt(diag) vs se %.2e",
    nm, sum(keep), sum(!keep), paste(unique(other), collapse = " "), rep_est, rep_se, sym, sub, dse_abs))
  cat(sprintf("case %-3s rows %d (not written %d)  reproduce est %.2e se %.2e  sym %.2e  freeblock %.2e  sqrt(diag) vs se %.2e\n",
              nm, sum(keep), sum(!keep), rep_est, rep_se, sym, sub, dse_abs))
}

out  <- do.call(rbind, rows);  rownames(out)  <- NULL
vout <- do.call(rbind, vrows); rownames(vout) <- NULL
stopifnot(!anyNA(out$value), !anyNA(vout$value))
f1p <- file.path(OUT, "lavaan_esem_std.csv")
f2p <- file.path(OUT, "lavaan_esem_std_vcov.csv")
write_csv_lf(transform(out,  value = fmt17(value)), f1p)
write_csv_lf(transform(vout, value = fmt17(value)), f2p)

datf <- file.path("fixtures", "data", sprintf("esem_%s.csv", names(CASES)))
write_manifest(MAN, c(f1p, f2p),
  seeds = as.list(seeds),
  extra = list(packages = c(
    paste("lavaan", as.character(packageVersion("lavaan")), "from separate library",
          if (nzchar(Sys.getenv("DWLSMV_LAVAAN_LIB"))) "DWLSMV_LAVAAN_LIB" else "%LOCALAPPDATA%/R/lib-lavaan-0.7-3",
          "(as gen_esem_lavaan.R)"),
    "the fits are gen_esem_lavaan.R's f1 (same data, declarations, syntax, options, per-case seed); the unrotated fit f0 is not refitted (it does not influence f1); reproduction of lavaan_esem.csv est and se is asserted",
    "estimator WLSMV, parameterization delta, test scaled.shifted, std.lv TRUE, zero.add c(0.5, 0), zero.keep.margins TRUE, information.bread expected, se.delta.second.order FALSE",
    paste0("rotation geomin oblique, one efa('b') block; rotation.args: rstarts ", RSTARTS, " (seeded per case: ", SEED,
           " + sum(utf8ToInt(case))), row_weights none, std_ov FALSE, gpa_tol ", format(GPA_TOL),
           ", gpa_algorithm ", GPA_ALG, ", max_iter ", MAX_ITER, ", order_lv_by index, orthogonal FALSE; rotation.se bordered"),
    "est_std, se_std: standardizedSolution(fit, type = 'std.all'), every row with operator =~ ~ ~~ | (fixed rows included)",
    "vcov: lavaan:::lav_inspect_vcov(fit, standardized = TRUE, type = 'std.all', free_only = FALSE), the delta method on vcov(fit) (bordered, singular); its free sub-block equals lavInspect(fit, 'vcov.std.all')",
    "the sign-and-order rule: f1 is canonical in its own item order (asserted, as gen_esem_lavaan.R); no further alignment",
    paste("inputs md5:", paste(sprintf("%s %s", basename(datf), unname(tools::md5sum(datf))), collapse = "; ")),
    paste("reproduces fixtures/expected/lavaan_esem.csv md5", unname(tools::md5sum(file.path(OUT, "lavaan_esem.csv")))),
    paste("helper md5 fixtures/generate/esem_common.R", unname(tools::md5sum(file.path("fixtures", "generate", "esem_common.R")))),
    paste("declarations and dwlsmv_canon copied from fixtures/generate/gen_esem_lavaan.R md5",
          unname(tools::md5sum(file.path("fixtures", "generate", "gen_esem_lavaan.R")))),
    sprintf("tolerances: c4 est %.0e abs, se %.0e rel (chosen in drafting); c6 symmetry %.0e, free sub-block %.0e; c7 %.0e abs + %.0e rel (after a case i probe)",
            TOL_REP_EST, TOL_REP_SE, TOL_SYM, TOL_SUB, TOL_SEV_ABS, TOL_SEV_REL),
    "standardizedSolution rows NOT written (operators ~*~ and ~1 only; any other operator stops the run), listed per case:", notwritten,
    "measured check values (also in lavaan_esem_std.csv, quantity check):", chk_log,
    if (length(wrn_log)) c("lavaan warnings from post-fit calls, verbatim:", wrn_log) else "lavaan warnings: none in any call",
    R.version.string)))

cat("lavaan_esem_std.csv, lavaan_esem_std_vcov.csv and", MAN, "written.\n")
