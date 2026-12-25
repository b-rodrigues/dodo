# ---------------------------------------------------------------------------
# Executed by the main session from the repository root 2026-12-02 (R 4.6.0, lavaan
# 0.7.3); a second run reproduced every file byte for byte. Drafted by a read-only agent;
# the main session corrected the category counts of case_D and case_I. The FIRST real run
# failed four [l] checks (E1, E2: RS vs X2.scaled where RS ~ 8e-7) and wrote nothing; the
# check was then changed as the owner decided (see [l]). Nothing here was run under Stata.
#
# dwlsmv fixture generation -- modification indices (Module 12): tier-1 base-R
# reference and tier-2 lavaan values (package step 3; derivation @sec-mi, MI5,
# MI9 chunk mi-lavaan, MI10-MI12 chunk mi-lavaan-epc, MI13, MI14, MI16-MI18).
#
# WHAT THIS CERTIFIES (docs/prereg-template.md 3a)
#   Tier 1, cells D1 E0 E1 E2 I1 R4 X1 (below): for every candidate the
#   spec's generator emits (class 1, 3, 2, 10, then row, col): the rank class
#   (ratio) of the FULL [Delta_theta Delta_omega], MI0, RS (n = N-1), p, q,
#   EPC, sEPC, and diagnostics from a full refit. Inputs are lavaan's s and
#   NACOV (Gamma). The DWLS problem is re-solved here by Gauss-Newton to the
#   exact first-order condition, so theta-hat is R's own. sigma is the closed
#   form, Delta is complex step (thresholds included in s), W = 1/diag(Gamma).
#   Comparator differs from production in code, optimizer and Delta (complex
#   step, not production's central difference) and SHARES the formulas
#   MI0-MI5, MI10, MI11 and lavaan's s and Gamma.
#   Tier 2, lavaan 0.7.3: modindices() mi, epc, sepc.all and lavTestScore(add =
#   one candidate, univariate) X2, X2.scaled, epc, with the conversions of MI7,
#   MI9 and MI10 (below). lavaan 0.7.3 is asserted; it was chosen because
#   {#sec-mi} was re-read and run against 0.7-3, and 0.7.2 is no longer
#   installed.
# WHAT IT DOES NOT CERTIFY
#   That lavaan's NACOV is production's Gamma-hat (repaired pairs, normalizer);
#   production's Delta; the finite-sample size of RS (package section 7);
#   completeness of the inadmissible patterns; the admission CUTOFF (none is
#   chosen: ratios are written, see below); G > 1, invariance, efa(), a
#   rotated block, joint tests; a covariate sEPC (missing by MI18); anything
#   about lavaan's own optimizer beyond the comparison below.
#
# CELLS (all one group, WLSMV, delta, scaled.shifted, zero.add c(0.5, 0),
# zero.keep.margins TRUE, auto.cov.y FALSE: else sem() frees psi_3_2 in I1)
#   D1 case_D  f1 =~ y1-y4, marker metric (std.lv FALSE)
#   E0 case_E  f1 =~ y1-y3, f2 =~ y4-y6, std.lv, f1 ~~ 0*f2 written
#   E1 case_E  same, f1 ~~ f2 free
#   E2 case_E  same factors, f2 ~ f1, marker metric
#   I1 case_I  f1 =~ y1-y3, f2 =~ y4-y6, f3 =~ y7-y9, f2 ~ f1, f3 ~ f1, std.lv
#   R4 rescov_long  f1 =~ y1-y3, f2 =~ y4-y6, std.lv, f1 ~~ f2, y4 ~~ y1,
#      y5 ~~ y2 free
#   X1 condx_A  f1 =~ y1-y3, f1 ~ x, conditional.x, std.lv
#
# CANDIDATES (spec 4.8 table and the surface rule, owner 2026-12-02)
#   loading: absent indicator-factor pair; path: ordered factor pair not
#   closing a cycle; psi: unordered factor pair, row > col; rescov: unordered
#   indicator pair, row > col. A written fixed-0 row is a candidate once (the
#   row is flipped to free in place). Fixed nonzero rows (markers, psi = 1),
#   psi diagonals, thresholds and gamma are never candidates. A path or psi is
#   a candidate only if the table with it freed has no free or nonzero-fixed
#   psi between an exogenous and an endogenous factor (endogenous = has a
#   free or nonzero-fixed beta row, the candidate's included).
#
# STOP-THE-LINE CHECKS (all tolerances written before the first run; nothing
# is written if one fails; none is a criterion on an estimator)
#   [d]  data complete, integer, every category occupied; real mode: md5 equals
#        the committed manifest's
#   [v]  lavaan 0.7.3, information expected
#   [o]  lavaan's wls.obs equals its sampstat pieces (1e-15, as 99h) and its
#        names equal this file's labels
#   [t]  this file's parameter table equals lavaan's parTable: every row's
#        free status and fixed value (1e-12), nothing else free; npar and df
#   [c]  lavaan converged; Gamma symmetric (1e-12 relative); WLS.VD times
#        diag(Gamma) is 1 (1e-10, MI9); N equals the data's
#   [s]  sigma (closed form) at lavaan's estimates equals lavaan's wls.est
#        (1e-10): proves the model map and the s order
#   [g]  Gauss-Newton converged, max|Delta' W e| < 1e-12; Delta_theta ratio
#        > 1e-8 (identified); this file's Delta and lavaan's Delta, both at
#        lavaan's estimates, span the same space (1e-8 relative). Changed after
#        the first smoke run: it was first written at R's theta-hat and failed on
#        lavaan's optimizer residue (1.6e-7); tolerance unchanged
#   [u]  threshold block of Delta_theta is the identity and rescov columns are
#        unit vectors (1e-14, unconditional cells); d has zero threshold rows
#        (1e-10 relative, unconditional cells)
#   [r]  rank classes: every ratio of [Delta_theta Delta_omega] (padded with
#        zero rows to at least npar+1 rows, then sigma_(npar+1)/sigma_1) is
#        > 1e-4 (admissible) or < 1e-11 (inadmissible); anything between stops
#        the line (a bookkeeping gap, not production's cutoff)
#   [l]  tier 1 against tier 2 (lavaan's own theta-hat, e, W, Gamma on both
#        sides, MI9 and MI12 tolerances, none loosened):
#          RS(n = N-1) + q term, at lavaan's theta-hat, vs X2.scaled * N/(N-1)  1e-6
#            q term = (N-1) c_omega g'(Dth'W Dth)^-1 g, g = Dth'We: MI9's derived
#            residue of lavaan's incomplete first-order condition. CHANGED AFTER
#            THE FIRST REAL RUN (owner, 2026-12-02): without it the check failed
#            at RS ~ 8e-7 (E1, E2; lambda_3_2, rescov_2_1). Tolerance unchanged.
#            The gap without it (gap_rs_raw_b) and score.robust, which equals RS
#            with no q (gap_rob_b), are recorded and never gate
#          MI0 with the unresidualized numerator (n = N-1) vs mi * N/(N-1) 1e-8
#          d'We/d'Wd vs lavTestScore epc * N/(N-1)                     1e-8
#          Delta_omega'We/d'Wd vs modindices epc * N/(N-1)             1e-6
#          Delta_omega'We/d'Wd * s vs sepc.all * N/(N-1)               1e-8
#        The modindices rows use Delta_omega'We, lavaan's numerator, so the
#        numerator gap is allowed by construction, not by a looser tolerance.
#   PRINTED, RECORDED, NEVER GATING: tier 1 (R's theta-hat) against the
#   converted lavaan values (these differ by lavaan's optimizer residue and
#   are NOT expected to meet 1e-6; written as gap_*_a); R's theta-hat against
#   lavaan's; complex step against central difference; the refit columns.
#
# FILES (fixtures/expected/, first column the key, header row, empty field =
# missing, no comma in any label, numbers "%.17g")
#   mi_fits.csv       cell N m npar df F T          (F = e'We at R's theta-hat,
#                     T = (N-1) F; W = 1/diag(Gamma))
#   mi_theta.csv      cell ptype name row col free idx value  (fitted table, theta
#                     order, fixed rows included; ptype 1 lambda, 2 psi, 3 beta,
#                     4 tau, 8 gamma, 10 rescov)
#   mi_s.csv          cell label value        (lavaan's wls.obs)
#   mi_gamma.csv      cell row col value      (lavaan's NACOV, dense, long)
#   mi_tier1.csv      cell cand class row col written admissible ratio mi0 rs p q
#                     guard den_missing epc sepc pair_empty refit_ok refit_omega
#                     refit_nF
#   lavaan_mi.csv     cell cand class ... (see the column list in the code)
#   lavaan_mi_outcomes.txt  plain text, LF: skipped candidates and lavaan's
#                     messages verbatim; not read by Stata
#   fixtures/MANIFEST_mi.json
#   fixtures/verify.R needs an entry (the main session adds it).
#
# RUN (repository root)
#   Rscript fixtures/generate/gen_mi.R                  # real fixtures
#   Rscript fixtures/generate/gen_mi.R smoke <outdir>   # simulated data of the
#       same layout, written under <outdir>; the real data are never read, no
#       md5 check and no comparison with committed files is made; an <outdir>
#       inside fixtures/ is refused.
# ---------------------------------------------------------------------------
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

source(file.path("fixtures", "generate", "00_common.R"))

if (!requireNamespace("lavaan", quietly = TRUE))
  stop("lavaan is required for tier-2 fixtures.")
suppressWarnings(suppressPackageStartupMessages(library(lavaan)))
stopifnot(as.character(packageVersion("lavaan")) == "0.7.3")                      # [v]
LAVAAN_VER <- as.character(packageVersion("lavaan"))

# --- mode ----------------------------------------------------------------------
args <- commandArgs(TRUE)
SMOKE <- length(args) >= 1 && identical(args[1], "smoke")
SMOKE_SEED <- 20261300L          # smoke only; each simulated dataset adds its own offset
if (SMOKE) {
  if (length(args) != 2) stop("usage: gen_mi.R [smoke <outdir>]")
  root <- args[2]
  if (startsWith(tolower(normalizePath(root, winslash = "/", mustWork = FALSE)),
                 tolower(normalizePath("fixtures", winslash = "/", mustWork = TRUE))))
    stop("smoke outdir must not be inside fixtures/")
  dir.create(file.path(root, "fixtures", "expected"), recursive = TRUE, showWarnings = FALSE)
} else {
  if (length(args) != 0) stop("usage: gen_mi.R [smoke <outdir>]")
  if (!requireNamespace("jsonlite", quietly = TRUE)) stop("jsonlite is required to read the manifests.")
  root <- NA_character_
}
under_root <- function(...) if (is.na(root)) file.path(...) else file.path(root, ...)
OUT_EXP <- under_root("fixtures", "expected")
MAN     <- under_root("fixtures", "MANIFEST_mi.json")

f17 <- function(x) ifelse(is.finite(x), sprintf("%.17g", x), "")
write_lines_lf <- function(x, path) {
  con <- file(path, open = "wb"); on.exit(close(con))
  writeLines(x, con, sep = "\n"); invisible(path)
}
fails <- character(0)                                       # deferred stop-the-line failures
chk  <- function(label, ok) { if (!isTRUE(ok)) fails <<- c(fails, label); invisible(isTRUE(ok)) }
must <- function(label, ok) if (!isTRUE(ok)) stop("stop the line: ", label, call. = FALSE)
gap_ok <- function(a, b, tol) is.finite(a) && is.finite(b) && abs(a - b) <= tol * abs(b)
relgap <- function(a, b) ifelse(is.finite(a) & is.finite(b) & b != 0, a / b - 1, NA_real_)

capture_all <- function(expr) {                             # as gen_rescov.R
  warns <- character(0); msgs <- character(0); err <- NA_character_
  val <- tryCatch(withCallingHandlers(expr,
           warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") },
           message = function(m) { msgs  <<- c(msgs,  conditionMessage(m)); invokeRestart("muffleMessage") }),
         error = function(e) { err <<- conditionMessage(e); NULL })
  list(value = val, warnings = warns, messages = msgs, error = err)
}

# =============================================================================
# 1. DATA: committed files (real) or simulated data of the same layout (smoke)
# =============================================================================
sig_from <- function(Lam, Phi, extra = list()) {            # unit-diagonal Sigma* = Lam Phi Lam' + Theta
  Th <- diag(1 - rowSums((Lam %*% Phi) * Lam))
  for (e in extra) { Th[e[1], e[2]] <- e[3]; Th[e[2], e[1]] <- e[3] }
  S <- Lam %*% Phi %*% t(Lam) + Th
  stopifnot(all(abs(diag(S) - 1) < 1e-12), min(eigen(S, symmetric = TRUE, only.values = TRUE)$values) > 0)
  S
}
sim_ord <- function(seed, N, Sigma, thr, base, cols) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(seed)
  Z <- matrix(rnorm(N * ncol(Sigma)), N, ncol(Sigma)); Y <- Z %*% chol(Sigma)
  out <- vapply(seq_len(ncol(Sigma)), function(j) findInterval(Y[, j], thr[[j]]) + base, integer(N))
  colnames(out) <- cols; as.data.frame(out)
}
lam_mat <- function(p, m, ent) { L <- matrix(0, p, m); for (e in ent) L[e[1], e[2]] <- e[3]; L }

sim_D <- function(seed) sim_ord(seed, 5000L,
  sig_from(lam_mat(4, 1, list(c(1, 1, .7), c(2, 1, .6), c(3, 1, .8), c(4, 1, .5))), matrix(1)),
  list(c(-1, 0, .8), c(-.8, .2, 1), c(-.4, .6), c(-.5, .7)), 0L, sprintf("y%d", 1:4))
sim_E <- function(seed) sim_ord(seed, 5000L,
  sig_from(lam_mat(6, 2, list(c(1, 1, .7), c(2, 1, .6), c(3, 1, .75), c(4, 2, .65), c(5, 2, .7), c(6, 2, .6), c(4, 1, .2))),
           matrix(c(1, .4, .4, 1), 2), list(c(5, 2, .15))),
  list(c(-.6, .5), c(-.4, .7), c(-.7, .3), c(-.5, .6), c(-.3, .8), c(-.6, .4)), 0L, sprintf("y%d", 1:6))
sim_I <- function(seed) {                                    # three factors, F2 = .5 F1 + z, F3 = .3 F1 + .35 F2 + z (as MI9's L2)
  B <- matrix(0, 3, 3); B[2, 1] <- .5; B[3, 1] <- .3; B[3, 2] <- .35
  Ps <- diag(3); A <- solve(diag(3) - B)
  Ps[2, 2] <- 1 - .25; Ps[3, 3] <- 1 - ((A %*% Ps %*% t(A))[3, 3] - Ps[3, 3])
  Phi <- A %*% Ps %*% t(A)
  L <- lam_mat(9, 3, list(c(1, 1, .8), c(2, 1, .7), c(3, 1, .75), c(4, 2, .7), c(5, 2, .75), c(6, 2, .8),
                          c(7, 3, .75), c(8, 3, .7), c(9, 3, .7), c(4, 1, .25)))
  sim_ord(seed, 1000L, sig_from(L, Phi, list(c(8, 2, .2))), rep(list(c(-1, 0, .84)), 9), 0L, sprintf("y%d", 1:9))
}
sim_R <- function(seed) sim_ord(seed, 1000L,                 # rescov_long's design: lambda .7, phi .5, thresholds -.5 .5, rescov .2 x3
  sig_from(lam_mat(6, 2, list(c(1, 1, .7), c(2, 1, .7), c(3, 1, .7), c(4, 2, .7), c(5, 2, .7), c(6, 2, .7))),
           matrix(c(1, .5, .5, 1), 2), list(c(4, 1, .2), c(5, 2, .2), c(6, 3, .2))),
  rep(list(c(-.5, .5)), 6), 1L, sprintf("y%d", 1:6))
sim_X <- function(seed) {                                    # condx_A's population (99h): gamma .5, P(x=1) .4
  RNGkind("Mersenne-Twister", "Inversion", "Rejection"); set.seed(seed)
  N <- 1500L; lam <- c(.8, .7, .6); thr <- list(c(-.5, .6), c(-.2, .9), .3)
  x <- rbinom(N, 1L, .4); eta <- .5 * x + rnorm(N)
  Y <- vapply(1:3, function(j) findInterval(lam[j] * eta + rnorm(N, 0, sqrt(1 - lam[j]^2)), thr[[j]]), integer(N))
  data.frame(y1 = Y[, 1], y2 = Y[, 2], y3 = Y[, 3], x = as.integer(x))
}
DATA_SPEC <- list(
  case_D      = list(file = "fixtures/data/case_D.csv",      man = "MANIFEST.json",                N = 5000L, K = c(4L, 4L, 3L, 3L), sim = sim_D, soff = 1L),
  case_E      = list(file = "fixtures/data/case_E.csv",      man = "MANIFEST.json",                N = 5000L, K = rep(3L, 6),        sim = sim_E, soff = 2L),
  case_I      = list(file = "fixtures/data/case_I.csv",      man = "MANIFEST_so_data.json",        N = 1000L, K = rep(4L, 9),        sim = sim_I, soff = 3L),
  rescov_long = list(file = "fixtures/data/rescov_long.csv", man = "MANIFEST_rescov.json",         N = 1000L, K = rep(3L, 6),        sim = sim_R, soff = 4L),
  condx_A     = list(file = "fixtures/data/condx_A.csv",     man = "MANIFEST_lavaan_condx.json",   N = 1500L, K = c(3L, 3L, 2L, 2L), sim = sim_X, soff = 5L))

check_data <- function(d, nm) {                                                              # [d]
  sp <- DATA_SPEC[[nm]]; cols <- if (nm == "condx_A") c("y1", "y2", "y3", "x") else sprintf("y%d", seq_along(sp$K))
  must(paste(nm, "layout"), is.data.frame(d) && identical(names(d), cols) && nrow(d) == sp$N)
  must(paste(nm, "complete integer"), all(complete.cases(d)) && all(vapply(d, is.integer, TRUE)))
  for (j in seq_along(cols)) {
    u <- sort(unique(d[[j]]))
    must(sprintf("%s %s has %d contiguous categories", nm, cols[j], sp$K[j]), length(u) == sp$K[j] && all(diff(u) == 1L))
  }
  if (nm == "condx_A") for (j in 1:3)
    must("condx_A: every (category, x) cell occupied", all(table(factor(d[[j]], sort(unique(d[[j]]))), d$x) > 0))
  invisible(TRUE)
}
DATA_MD5 <- character(0)
get_data <- function(nm) {
  sp <- DATA_SPEC[[nm]]
  if (SMOKE) {
    d <- sp$sim(SMOKE_SEED + sp$soff); DATA_MD5[nm] <<- "smoke (simulated)"
  } else {
    got <- unname(tools::md5sum(sp$file)); want <- jsonlite::fromJSON(file.path("fixtures", sp$man))$files[[sp$file]]
    if (!identical(got, want)) stop(sp$file, " md5 ", got, " is not ", sp$man, "'s ", want)       # [d]
    d <- read.csv(sp$file); DATA_MD5[nm] <<- got
  }
  check_data(d, nm); d
}

# =============================================================================
# 2. TIER 1 machinery: table, sigma, Delta (complex step), solver, statistics
# =============================================================================
CS_H <- 1e-30
TOL <- list(dec = 1e-6, alg = 1e-8, mat = 1e-10)           # MI9 / MI12 tolerances, used unchanged
GUARD_FOC <- 1e-12; ADM_HI <- 1e-4; ADM_LO <- 1e-11

# one parameter table, theta order: thresholds, lambda by (item, factor), beta by (to, from), gamma,
# psi lower triangle row-major, rescov by (row, col). written = a fixed-0 row the model wrote out.
mk_table <- function(sp, nth, tau0) {
  rows <- list(); p <- length(sp$items); m <- length(sp$load)
  add <- function(ptype, nm, r, cc, free, val, written = FALSE)
    rows[[length(rows) + 1L]] <<- data.frame(ptype = ptype, name = nm, row = r, col = cc, free = free,
                                             value = val, written = written, stringsAsFactors = FALSE)
  for (j in seq_len(p)) for (cc in seq_len(nth[j])) add(4L, sprintf("y%d|t%d", j, cc), j, cc, TRUE, tau0[[j]][cc])
  for (r in seq_len(p)) for (f in seq_len(m)) if (r %in% sp$load[[f]]) {
    mk <- !sp$std.lv && r == sp$load[[f]][1]
    add(1L, sprintf("lambda_%d_%d", r, f), r, f, !mk, if (mk) 1 else 0.7)
  }
  for (pr in sp$paths[order(vapply(sp$paths, function(z) z[1] * 100 + z[2], 1))])
    add(3L, sprintf("beta_%d_%d", pr[1], pr[2]), pr[1], pr[2], TRUE, 0.3)
  if (sp$cond) for (f in sp$gamma) add(8L, sprintf("gamma_%d_1", f), f, 1L, TRUE, 0.3)
  for (r in seq_len(m)) for (cc in seq_len(r)) {
    if (r == cc) add(2L, sprintf("psi_%d_%d", r, r), r, r, !sp$std.lv, 1)
    else if (any(vapply(sp$psifree, function(z) z[1] == r && z[2] == cc, TRUE))) add(2L, sprintf("psi_%d_%d", r, cc), r, cc, TRUE, 0.2)
    else if (any(vapply(sp$psi0, function(z) z[1] == r && z[2] == cc, TRUE))) add(2L, sprintf("psi_%d_%d", r, cc), r, cc, FALSE, 0, TRUE)
  }
  for (pr in sp$resc[order(vapply(sp$resc, function(z) z[1] * 100 + z[2], 1))])
    add(10L, sprintf("rescov_%d_%d", pr[1], pr[2]), pr[1], pr[2], TRUE, 0)
  tb <- do.call(rbind, rows); rownames(tb) <- NULL
  tb$idx <- ifelse(tb$free, cumsum(tb$free), NA_integer_); tb
}

t1_mats <- function(cl, th) {                              # complex-safe
  tb <- cl$tb; p <- cl$p; m <- cl$m
  z <- th[1] * 0
  v <- rep(z, nrow(tb)) + tb$value
  v[tb$free] <- th
  L <- matrix(z, p, m); B <- matrix(z, m, m); Ps <- matrix(z, m, m); Th <- matrix(z, p, p); Gx <- matrix(z, m, 1)
  for (i in seq_len(nrow(tb))) {
    r <- tb$row[i]; cc <- tb$col[i]
    switch(as.character(tb$ptype[i]),
           "1"  = { L[r, cc] <- v[i] },
           "3"  = { B[r, cc] <- v[i] },
           "8"  = { Gx[r, 1] <- v[i] },
           "2"  = { Ps[r, cc] <- v[i]; Ps[cc, r] <- v[i] },
           "10" = { Th[r, cc] <- v[i]; Th[cc, r] <- v[i] })
  }
  A <- diag(m) + z; Bk <- diag(m) + z                       # (I - B)^-1 = I + B + ... + B^(m-1), B nilpotent
  for (k in seq_len(max(m - 1, 0))) { Bk <- Bk %*% B; A <- A + Bk }
  stopifnot(max(Mod(Bk %*% B)) == 0)
  list(v = v, L = L, B = B, Ps = Ps, Th = Th, Gx = Gx, A = A, Phi = A %*% Ps %*% t(A))
}
t1_sigma <- function(cl, th) {                              # s order: tau, [slopes], correlations (column-major lower triangle)
  M <- t1_mats(cl, th); S <- M$L %*% M$Phi %*% t(M$L) + M$Th
  c(M$v[cl$tb$ptype == 4L], if (cl$cond) drop(M$L %*% M$A %*% M$Gx), S[lower.tri(S)])
}
t1_labels <- function(cl) c(cl$tb$name[cl$tb$ptype == 4L], if (cl$cond) sprintf("y%d~x", seq_len(cl$p)), correlation_labels(cl$p))
t1_delta <- function(cl, th) {
  n <- length(t1_sigma(cl, th)); D <- matrix(0, n, length(th))
  for (j in seq_along(th)) { tz <- as.complex(th); tz[j] <- tz[j] + 1i * CS_H; D[, j] <- Im(t1_sigma(cl, tz)) / CS_H }
  D
}
t1_delta_fd <- function(cl, th) {                           # production's recipe, DIAGNOSTIC only
  n <- length(t1_sigma(cl, th)); D <- matrix(0, n, length(th))
  for (j in seq_along(th)) { h <- 1e-5 * max(1, abs(th[j])); tp <- th; tm <- th; tp[j] <- th[j] + h; tm[j] <- th[j] - h
    D[, j] <- (t1_sigma(cl, tp) - t1_sigma(cl, tm)) / (2 * h) }
  D
}
set_theta <- function(tb, th) { tb$value[tb$free] <- th; tb }

# Gauss-Newton on F = (s - sigma)'W(s - sigma) with backtracking, to the exact first-order condition
gn_solve <- function(cl, s, W, th0, maxit = 200L) {
  Fof <- function(th) sum(W * (s - t1_sigma(cl, th))^2)
  th <- th0; Fc <- Fof(th); it <- 0L
  repeat {
    D <- t1_delta(cl, th); e <- s - t1_sigma(cl, th); g <- drop(crossprod(D, W * e))
    if (max(abs(g)) < 1e-15 || it >= maxit) break
    step <- drop(solve(crossprod(D, W * D), g)); a <- 1
    repeat { thn <- th + a * step; Fn <- Fof(thn)
      if (is.finite(Fn) && Fn <= Fc * (1 + 1e-14)) break
      a <- a / 2; if (a < 1e-12) break }
    if (a < 1e-12) break
    th <- thn; Fc <- Fn; it <- it + 1L
    if (max(abs(a * step)) < 1e-15 * max(1, max(abs(th)))) break
  }
  D <- t1_delta(cl, th); e <- s - t1_sigma(cl, th); g <- drop(crossprod(D, W * e))
  list(th = th, F = sum(W * e^2), g = max(abs(g)), conv = max(abs(g)) < GUARD_FOC, iters = it)
}

padded_ratio <- function(M) {                              # MI17: pad with zero rows to at least ncol rows
  M <- rbind(M, matrix(0, max(0, ncol(M) - nrow(M)), ncol(M))); sv <- svd(M)$d; sv[ncol(M)] / sv[1]
}

# statistics for a set of candidate columns Dom (columns), at e, Dth, W (vector), Gam, n
mi_stats <- function(e, Dth, Dom, W, Gam, n) {
  WD <- W * Dth; P <- Dth %*% solve(crossprod(Dth, WD), t(WD))
  d <- Dom - P %*% Dom; Wd <- W * d; We <- W * e
  dWe <- colSums(d * We); dWd <- colSums(d * Wd); unres <- colSums(Dom * We)
  dWGWd <- vapply(seq_len(ncol(d)), function(k) sum(Wd[, k] * (Gam %*% Wd[, k])), 1)
  list(d = d, dWe = dWe, dWd = dWd, dWGWd = dWGWd, q = dWGWd / dWd, unres = unres,
       MI0 = n * dWe^2 / dWd, RS = n * dWe^2 / dWGWd, epc = dWe / dWd, epc_u = unres / dWd, MI0_u = n * unres^2 / dWd)
}

# sEPC scale at theta-hat with the candidate at 0 (MI11; psi = disturbance form, stop/go B point 10)
sepc_scale <- function(cl, th, cd) {
  if (cl$cond) return(NA_real_)
  M <- t1_mats(cl, th); Ph <- M$Phi; r <- cd$row; cc <- cd$col; pos <- function(x) is.finite(x) && x > 0
  switch(as.character(cd$class),
    "1"  = if (pos(Ph[cc, cc])) sqrt(Ph[cc, cc]) else NA_real_,
    "3"  = if (pos(Ph[cc, cc]) && pos(Ph[r, r])) sqrt(Ph[cc, cc] / Ph[r, r]) else NA_real_,
    "2"  = if (pos(M$Ps[r, r]) && pos(M$Ps[cc, cc])) 1 / sqrt(M$Ps[r, r] * M$Ps[cc, cc]) else NA_real_,
    "10" = { Tj <- 1 - diag(M$L %*% Ph %*% t(M$L))
             if (pos(Tj[r]) && pos(Tj[cc])) 1 / sqrt(Tj[r] * Tj[cc]) else NA_real_ })
}

# --- candidates -----------------------------------------------------------------
gen_cands <- function(tbh, p, m) {
  nz <- tbh[tbh$free | tbh$value != 0, , drop = FALSE]                      # free or nonzero-fixed
  st <- function(pt, r, cc) { i <- which(tbh$ptype == pt & tbh$row == r & tbh$col == cc)
    if (!length(i)) "absent" else if (!tbh$free[i] && tbh$value[i] == 0) "fixed0" else "other" }
  bet <- nz[nz$ptype == 3L, ]; psr <- nz[nz$ptype == 2L & nz$row != nz$col, ]
  reach <- function(from, edges) { seen <- from; repeat { nx <- unique(c(seen, edges$to[edges$from %in% seen])); if (length(nx) == length(seen)) break; seen <- nx }; seen }
  edges <- data.frame(from = bet$col, to = bet$row)
  surface <- function(endo, pairs) all(vapply(pairs, function(z) (z[1] %in% endo) == (z[2] %in% endo), TRUE))
  pairs0 <- lapply(seq_len(nrow(psr)), function(i) c(psr$row[i], psr$col[i]))
  out <- list(); add <- function(cls, nm, r, cc, wr) out[[length(out) + 1L]] <<- data.frame(class = cls, name = nm, row = r, col = cc, written = wr, stringsAsFactors = FALSE)
  for (r in seq_len(p)) for (f in seq_len(m)) { s <- st(1L, r, f)
    if (s != "other") add(1L, sprintf("lambda_%d_%d", r, f), r, f, s == "fixed0") }
  for (t in seq_len(m)) for (f in seq_len(m)) if (t != f) { s <- st(3L, t, f)
    if (s == "other") next
    if (f %in% reach(t, edges)) next                                          # t already reaches f: f -> t closes a cycle
    endo <- unique(c(bet$row, t))
    if (!surface(endo, pairs0)) next
    add(3L, sprintf("beta_%d_%d", t, f), t, f, s == "fixed0") }
  for (r in seq_len(m)) for (cc in seq_len(m)) if (r > cc) { s <- st(2L, r, cc)
    if (s == "other") next
    if (!surface(unique(bet$row), c(pairs0, list(c(r, cc))))) next
    add(2L, sprintf("psi_%d_%d", r, cc), r, cc, s == "fixed0") }
  for (r in seq_len(p)) for (cc in seq_len(p)) if (r > cc) { s <- st(10L, r, cc)
    if (s != "other") add(10L, sprintf("rescov_%d_%d", r, cc), r, cc, s == "fixed0") }
  cd <- do.call(rbind, out); rownames(cd) <- NULL
  cd$ptype <- cd$class; cd
}
ext_table <- function(tbh, cd) {
  i <- which(tbh$ptype == cd$ptype & tbh$row == cd$row & tbh$col == cd$col)
  if (length(i)) { stopifnot(length(i) == 1, !tbh$free[i], tbh$value[i] == 0); tbh$free[i] <- TRUE }
  else { tbh <- rbind(tbh, data.frame(ptype = cd$ptype, name = cd$name, row = cd$row, col = cd$col, free = TRUE,
                                      value = 0, written = FALSE, idx = NA_integer_, stringsAsFactors = FALSE)); i <- nrow(tbh) }
  list(tb = tbh, i = i, j = sum(tbh$free[seq_len(i)]))
}
cand_lav <- function(cd) {                                  # lavaan syntax and match key of a candidate
  switch(as.character(cd$class),
    "1"  = c(sprintf("f%d", cd$col), "=~", sprintf("y%d", cd$row)),
    "3"  = c(sprintf("f%d", cd$row), "~",  sprintf("f%d", cd$col)),
    "2"  = c(sprintf("f%d", cd$col), "~~", sprintf("f%d", cd$row)),
    "10" = c(sprintf("y%d", cd$col), "~~", sprintf("y%d", cd$row)))
}

# =============================================================================
# 3. THE CELLS
# =============================================================================
MK <- function(...) list(...)
CELLS <- list(
  D1 = list(data = "case_D", items = 1:4, load = list(1:4), std.lv = FALSE, paths = list(), psifree = list(), psi0 = list(), resc = list(), cond = FALSE,
            model = "f1 =~ y1 + y2 + y3 + y4"),
  E0 = list(data = "case_E", items = 1:6, load = list(1:3, 4:6), std.lv = TRUE, paths = list(), psifree = list(), psi0 = list(c(2, 1)), resc = list(), cond = FALSE,
            model = "f1 =~ y1 + y2 + y3; f2 =~ y4 + y5 + y6; f1 ~~ 0*f2"),
  E1 = list(data = "case_E", items = 1:6, load = list(1:3, 4:6), std.lv = TRUE, paths = list(), psifree = list(c(2, 1)), psi0 = list(), resc = list(), cond = FALSE,
            model = "f1 =~ y1 + y2 + y3; f2 =~ y4 + y5 + y6; f1 ~~ f2"),
  E2 = list(data = "case_E", items = 1:6, load = list(1:3, 4:6), std.lv = FALSE, paths = list(c(2, 1)), psifree = list(), psi0 = list(), resc = list(), cond = FALSE,
            model = "f1 =~ y1 + y2 + y3; f2 =~ y4 + y5 + y6; f2 ~ f1"),
  I1 = list(data = "case_I", items = 1:9, load = list(1:3, 4:6, 7:9), std.lv = TRUE, paths = list(c(2, 1), c(3, 1)), psifree = list(), psi0 = list(), resc = list(), cond = FALSE,
            model = "f1 =~ y1 + y2 + y3; f2 =~ y4 + y5 + y6; f3 =~ y7 + y8 + y9; f2 ~ f1; f3 ~ f1"),
  R4 = list(data = "rescov_long", items = 1:6, load = list(1:3, 4:6), std.lv = TRUE, paths = list(), psifree = list(c(2, 1)), psi0 = list(), resc = list(c(4, 1), c(5, 2)), cond = FALSE,
            model = "f1 =~ y1 + y2 + y3; f2 =~ y4 + y5 + y6; f1 ~~ f2; y4 ~~ y1; y5 ~~ y2"),
  X1 = list(data = "condx_A", items = 1:3, load = list(1:3), std.lv = TRUE, paths = list(), psifree = list(), psi0 = list(), resc = list(), cond = TRUE, gamma = 1L,
            model = "f1 =~ y1 + y2 + y3; f1 ~ x"))
for (nm in names(CELLS)) if (is.null(CELLS[[nm]]$gamma)) CELLS[[nm]]$gamma <- integer(0)

fit_cell <- function(sp, d) {
  ycols <- sprintf("y%d", sp$items); dd <- d[, c(ycols, if (sp$cond) "x"), drop = FALSE]
  dd[ycols] <- lapply(dd[ycols], ordered)
  a <- list(model = sp$model, data = dd, ordered = ycols, estimator = "WLSMV", parameterization = "delta",
            test = "scaled.shifted", zero.add = c(0.5, 0.0), zero.keep.margins = TRUE, std.lv = sp$std.lv, auto.cov.y = FALSE)
  if (sp$cond) a$conditional.x <- TRUE
  do.call(lavaan::sem, a)
}
LAVAAN_CALL <- paste('sem(model, data, ordered = <y>, estimator = "WLSMV", parameterization = "delta", test = "scaled.shifted",',
                     'zero.add = c(0.5, 0), zero.keep.margins = TRUE, std.lv = <per cell>, auto.cov.y = FALSE, conditional.x = <X1 only>)')

# this file's table against lavaan's parTable (free status, fixed values); returns lavaan's estimate per row
match_table <- function(tb, fit, tag, p, m) {
  pt <- lavaan::parTable(fit); fn <- sprintf("f%d", seq_len(m)); used <- integer(0); est <- numeric(nrow(tb))
  for (i in seq_len(nrow(tb))) {
    r <- tb$row[i]; cc <- tb$col[i]
    k <- switch(as.character(tb$ptype[i]),
      "4" = list(sprintf("y%d", r), "|", sprintf("t%d", cc), FALSE), "1" = list(fn[cc], "=~", sprintf("y%d", r), FALSE),
      "3" = list(fn[r], "~", fn[cc], FALSE), "8" = list(fn[r], "~", "x", FALSE),
      "2" = list(fn[r], "~~", fn[cc], TRUE), "10" = list(sprintf("y%d", r), "~~", sprintf("y%d", cc), TRUE))
    j <- which(pt$lhs == k[[1]] & pt$op == k[[2]] & pt$rhs == k[[3]] | (k[[4]] & pt$lhs == k[[3]] & pt$op == k[[2]] & pt$rhs == k[[1]]))
    must(sprintf("%s: row %s found once in lavaan's table", tag, tb$name[i]), length(j) == 1)
    must(sprintf("%s: row %s free status (this file %d, lavaan %d)", tag, tb$name[i], tb$free[i], pt$free[j] > 0), (pt$free[j] > 0) == tb$free[i])
    if (!tb$free[i]) must(sprintf("%s: fixed row %s value", tag, tb$name[i]), abs(pt$est[j] - tb$value[i]) < 1e-12)
    used <- c(used, j); est[i] <- pt$est[j]
  }
  rest <- pt[-used, , drop = FALSE]
  ign <- rest$op %in% c("~*~", "~1") | (rest$op == "~~" & rest$lhs == rest$rhs & (rest$lhs %in% sprintf("y%d", seq_len(p)) | rest$lhs == "x")) |
         (rest$op == "~~" & rest$lhs == "x" | rest$op == "~~" & rest$rhs == "x")
  must(sprintf("%s: lavaan has a parameter this file's table does not (%s)", tag, paste(paste(rest$lhs, rest$op, rest$rhs)[!ign], collapse = "; ")),
       all(ign) && all(rest$free[ign] == 0))
  est
}

# =============================================================================
# 4. ONE CELL
# =============================================================================
res_fits <- list(); res_theta <- list(); res_s <- list(); res_gam <- list(); res_t1 <- list(); res_lav <- list()
outcome_lines <- character(0); oc <- function(...) outcome_lines <<- c(outcome_lines, sprintf(...))
gam_keep <- list(); diag_lines <- character(0)

run_cell <- function(id, sp) {
  d <- get_data(sp$data); N <- nrow(d); p <- length(sp$items); m <- length(sp$load)
  cat(sprintf("\n=== %s: data %s (%s), N %d, p %d, m %d ===\n", id, sp$data, if (SMOKE) "simulated" else "committed", N, p, m))
  nth <- vapply(sp$items, function(j) length(unique(d[[sprintf("y%d", j)]])) - 1L, 1L)
  tau0 <- lapply(sp$items, function(j) qnorm(cumsum(table(d[[sprintf("y%d", j)]]))[seq_len(nth[j])] / N))
  tb <- mk_table(sp, nth, tau0); cl <- list(tb = tb, p = p, m = m, cond = sp$cond)
  r <- capture_all(fit_cell(sp, d)); must(paste(id, "lavaan errored:", r$error), is.na(r$error)); fit <- r$value
  must(paste(id, "converged"), isTRUE(lavInspect(fit, "converged")))                                  # [c]
  must(paste(id, "information expected"), identical(unname(lavInspect(fit, "options")$information[1]), "expected"))
  must(paste(id, "N"), fit@SampleStats@ntotal == N)
  oc("cell %s: lavaan warnings %d, messages %d", id, length(r$warnings), length(r$messages))
  for (w in r$warnings) oc("    warning: %s", gsub("\n", " ", w, fixed = TRUE))
  s <- unname(lavTech(fit, "wls.obs")[[1]]); sg <- unname(lavTech(fit, "wls.est")[[1]]); msl <- length(s)
  G <- lavTech(fit, "gamma"); if (is.list(G)) G <- G[[1]]; Gam <- unname(as.matrix(G)); labs <- t1_labels(cl)
  must(paste(id, "dimension of s"), msl == length(labs) && all(dim(Gam) == msl))
  nmo <- names(lavInspect(fit, "wls.obs")); if (!is.null(nmo)) must(paste(id, "wls.obs names equal this file's labels"), identical(unname(nmo), labs))   # [o]
  ss <- lavInspect(fit, "sampstat")                                                                       # [o]
  pieces <- if (sp$cond) c(ss$res.th, ss$res.slopes[, "x"], ss$res.cov[lower.tri(ss$res.cov)]) else c(ss$th, ss$cov[lower.tri(ss$cov)])
  must(paste(id, "wls.obs equals its sampstat pieces"), length(pieces) == msl && max(abs(s - unname(pieces))) <= 1e-15)
  chk(paste(id, "Gamma symmetric"), max(abs(Gam - t(Gam))) <= 1e-12 * max(abs(Gam)))                     # [c]
  W <- 1 / diag(Gam); Wv <- fit@SampleStats@WLS.VD[[1]]
  chk(paste(id, "WLS.VD * diag(Gamma) = 1"), max(abs(Wv * diag(Gam) - 1)) < TOL$mat)
  est <- match_table(tb, fit, id, p, m)                                                                   # [t]
  npar <- sum(tb$free); must(paste(id, "npar equals lavaan's"), npar == fitMeasures(fit, "npar")[[1]])
  df <- msl - npar; must(paste(id, "df equals lavaan's"), df == fitMeasures(fit, "df")[[1]])
  thL <- est[tb$free]; tbL <- set_theta(tb, thL); clL <- list(tb = tbL, p = p, m = m, cond = sp$cond)
  gs <- max(abs(t1_sigma(clL, thL) - sg)); cat(sprintf("closed-form sigma at lavaan's estimates vs wls.est: %.2e\n", gs))
  must(paste(id, "sigma at lavaan's estimates equals wls.est"), gs < 1e-10)                                # [s]
  # R's own theta-hat
  sol <- gn_solve(cl, s, W, thL); must(paste(id, "Gauss-Newton converged, max|D'We| =", format(sol$g)), sol$conv)   # [g]
  th <- sol$th; tbh <- set_theta(tb, th); clh <- list(tb = tbh, p = p, m = m, cond = sp$cond)
  Dth <- t1_delta(clh, th); e <- s - t1_sigma(clh, th)
  must(paste(id, "Delta_theta identified"), padded_ratio(Dth) > 1e-8)
  DthL <- t1_delta(clL, thL)                                # at lavaan's own estimates: span check and comparison B
  Dlav <- unname(lavTech(fit, "delta")[[1]]); PD <- DthL %*% solve(crossprod(DthL, W * DthL), t(W * DthL))
  gd <- max(abs(Dlav - PD %*% Dlav)) / max(abs(Dlav)); cat(sprintf("lavaan's Delta outside the span of this file's Delta, both at lavaan's estimates: %.2e (relative)\n", gd))
  chk(paste(id, "Delta spans lavaan's Delta"), gd < 1e-8)
  Tn <- sum(tb$ptype == 4L)
  if (!sp$cond) { ist <- tb$ptype[tb$free] == 4L                                                           # [u]
    chk(paste(id, "threshold block of Delta is the identity"), max(abs(Dth[seq_len(Tn), ist] - diag(Tn))) < 1e-14 &&
        max(abs(Dth[seq_len(Tn), !ist])) < 1e-14 && max(abs(Dth[-seq_len(Tn), ist])) < 1e-14) }
  Fh <- sum(W * e^2); Tst <- (N - 1) * Fh
  cat(sprintf("npar %d, m %d, df %d; F %.8g, T %.8g (lavaan T %.8g); GN %d iterations, max|D'We| %.1e; max|theta R - theta lavaan| %.2e; lavaan's max|D'We| %.1e\n",
              npar, msl, df, Fh, Tst, fit@test$standard$stat, sol$iters, sol$g, max(abs(th - thL)),
              max(abs(crossprod(t1_delta(clL, thL), W * (s - sg))))))
  Dfd <- t1_delta_fd(clh, th); cat(sprintf("complex step vs central difference of Delta_theta: %.2e (diagnostic)\n", max(abs(Dth - Dfd))))
  # --- candidates, columns, classes ---
  cd <- gen_cands(tbh, p, m); nc <- nrow(cd)
  cat(sprintf("candidates: %d (%s)\n", nc, paste(sprintf("class %d: %d", sort(unique(cd$class)), as.vector(table(cd$class))), collapse = ", ")))
  must(paste(id, "at least one candidate"), nc >= 1)
  col_at <- function(ext) { clx <- list(tb = ext$tb, p = p, m = m, cond = sp$cond)
    tz <- as.complex(ext$tb$value[ext$tb$free]); tz[ext$j] <- tz[ext$j] + 1i * CS_H; Im(t1_sigma(clx, tz)) / CS_H }
  Dom <- matrix(0, msl, nc); ratio <- numeric(nc); exts <- vector("list", nc)
  for (k in seq_len(nc)) {
    ext <- ext_table(tbh, cd[k, ]); exts[[k]] <- ext
    Dom[, k] <- col_at(ext)
    ratio[k] <- padded_ratio(cbind(Dth, Dom[, k]))
    if (cd$class[k] == 10L && !sp$cond) { lt <- which(lower.tri(matrix(0, p, p)), arr.ind = TRUE)               # [u]
      u <- numeric(msl); u[Tn + which(lt[, 1] == cd$row[k] & lt[, 2] == cd$col[k])] <- 1
      chk(paste(id, cd$name[k], "rescov column is the unit vector"), max(abs(Dom[, k] - u)) < 1e-14) }
  }
  bad <- which(ratio <= ADM_HI & ratio >= ADM_LO)                                                         # [r]
  must(paste(id, "ratios between 1e-11 and 1e-4 (no class): ", paste(sprintf("%s %.3e", cd$name[bad], ratio[bad]), collapse = "; ")), length(bad) == 0)
  adm <- ratio > ADM_HI
  cat(sprintf("admissible %d of %d; smallest admissible ratio %.3e, largest inadmissible ratio %.3e\n", sum(adm), nc,
              if (any(adm)) min(ratio[adm]) else NA, if (any(!adm)) max(ratio[!adm]) else NA))
  if (!sp$cond && any(adm)) {                                                                              # [u]
    st0 <- mi_stats(e, Dth, Dom[, adm, drop = FALSE], W, Gam, N - 1)
    chk(paste(id, "d has zero threshold rows"), max(abs(st0$d[seq_len(Tn), ])) <= 1e-10 * max(abs(st0$d)))
  }
  # --- tier 1 at R's theta-hat ---
  n <- N - 1; guard <- msl * (msl + 1) * .Machine$double.eps
  mi0 <- rs <- pv <- qq <- epc <- sepc <- rep(NA_real_, nc); denm <- rep(NA_integer_, nc)
  if (any(adm)) {
    S1 <- mi_stats(e, Dth, Dom[, adm, drop = FALSE], W, Gam, n); ia <- which(adm)
    sc <- vapply(ia, function(k) sepc_scale(clh, th, cd[k, ]), 1)
    mi0[ia] <- S1$MI0; qq[ia] <- S1$q; epc[ia] <- S1$epc; sepc[ia] <- S1$epc * sc
    dn <- S1$q <= guard; denm[ia] <- as.integer(dn)
    rs[ia] <- ifelse(dn, NA_real_, S1$RS); pv[ia] <- ifelse(dn, NA_real_, pchisq(S1$RS, 1, lower.tail = FALSE))
    cat(sprintf("RS range %.4g to %.4g; q range %.4g to %.4g (guard %.3e, %d at or below it); D = %d\n",
                min(rs[ia], na.rm = TRUE), max(rs[ia], na.rm = TRUE), min(qq[ia]), max(qq[ia]), guard, sum(dn), df))
    if (df == 1L) cat(sprintf("D = 1: spread of RS across admissible candidates %.2e (MI17: all equal T3)\n", diff(range(rs[ia], na.rm = TRUE))))
  }
  # --- refit diagnostics (never gating) ---
  rok <- rom <- rnf <- rep(NA_real_, nc)
  for (k in which(adm)) {
    ext <- exts[[k]]; clx <- list(tb = ext$tb, p = p, m = m, cond = sp$cond)
    rf <- tryCatch(gn_solve(clx, s, W, ext$tb$value[ext$tb$free]), error = function(er) NULL)
    if (!is.null(rf)) { rok[k] <- as.integer(rf$conv)
      if (rf$conv) { rom[k] <- rf$th[ext$j]; rnf[k] <- n * (Fh - rf$F) } }
  }
  cat(sprintf("refits (diagnostic): %d of %d converged\n", sum(rok == 1, na.rm = TRUE), sum(adm)))
  pe <- vapply(seq_len(nc), function(k) if (cd$class[k] == 10L) as.integer(any(table(d[[sprintf("y%d", cd$row[k])]], d[[sprintf("y%d", cd$col[k])]]) == 0)) else NA_integer_, 1L)
  if (any(pe == 1L, na.rm = TRUE)) cat("NOTE: a pair has an empty bivariate cell; production sets RS and p missing at its own rescov (MI15); tier 1 does not.\n")
  res_t1[[id]] <<- data.frame(cell = id, cand = cd$name, class = cd$class, row = cd$row, col = cd$col, written = as.integer(cd$written),
    admissible = as.integer(adm), ratio = f17(ratio), mi0 = f17(mi0), rs = f17(rs), p = f17(pv), q = f17(qq), guard = f17(rep(guard, nc)),
    den_missing = denm, epc = f17(epc), sepc = f17(sepc), pair_empty = pe, refit_ok = as.integer(rok), refit_omega = f17(rom), refit_nF = f17(rnf),
    stringsAsFactors = FALSE)
  res_fits[[id]] <<- data.frame(cell = id, N = N, m = msl, npar = npar, df = df, F = f17(Fh), T = f17(Tst), stringsAsFactors = FALSE)
  res_theta[[id]] <<- data.frame(cell = id, ptype = tb$ptype, name = tb$name, row = tb$row, col = tb$col, free = as.integer(tb$free),
                                 idx = tb$idx, value = f17(tbh$value), stringsAsFactors = FALSE)
  res_s[[id]] <<- data.frame(cell = id, label = labs, value = f17(s), stringsAsFactors = FALSE)
  ij <- expand.grid(row = seq_len(msl), col = seq_len(msl))
  res_gam[[id]] <<- data.frame(cell = id, row = labs[ij$row], col = labs[ij$col], value = f17(Gam[cbind(ij$row, ij$col)]), stringsAsFactors = FALSE)
  gam_keep[[id]] <<- list(Gam = Gam, labs = labs, data = sp$data)

  # --- tier 2 ---
  kap_conv <- N / (N - 1)
  L2 <- data.frame(cell = id, cand = cd$name, class = cd$class, scored = NA_integer_, mi_listed = NA_integer_, mi = NA_real_, epc = NA_real_,
                   sepc_all = NA_real_, x2 = NA_real_, x2_scaled = NA_real_, lts_epc = NA_real_, rs_conv = NA_real_, mi_conv = NA_real_,
                   epc_conv_lts = NA_real_, epc_conv_mi = NA_real_, sepc_conv = NA_real_, b_rs = NA_real_, b_mi0u = NA_real_,
                   b_qterm = NA_real_, x2_robust = NA_real_, gap_rs_raw_b = NA_real_, gap_rob_b = NA_real_, b_epc = NA_real_, b_epc_u = NA_real_, b_sepc_u = NA_real_, gap_rs_b = NA_real_, gap_mi_b = NA_real_,
                   gap_epc_lts_b = NA_real_, gap_epc_mi_b = NA_real_, gap_sepc_b = NA_real_, gap_rs_a = NA_real_, gap_epc_a = NA_real_,
                   stringsAsFactors = FALSE)
  run_t2 <- TRUE
  lt_try <- function(k) { cs <- cand_lav(cd[k, ])
    capture_all(lavaan::lavTestScore(fit, add = paste(cs, collapse = " "), univariate = TRUE, epc = TRUE, standardized = FALSE, information = "expected")) }
  lt_val <- function(r) if (is.na(r$error) && !is.null(r$value) && "X2.scaled" %in% names(r$value$uni) && is.finite(r$value$uni$X2.scaled[1])) r$value$uni else NULL
  lts <- vector("list", nc)
  if (sp$cond) {                                           # X1: does lavTestScore support conditional.x? record verbatim, no work-around
    must(paste(id, "has an admissible candidate"), any(adm))
    r1 <- lt_try(which(adm)[1]); lts[[which(adm)[1]]] <- r1
    if (is.null(lt_val(r1))) {
      run_t2 <- FALSE
      oc("cell %s: lavTestScore(add = '%s', univariate = TRUE) does not return a finite X2.scaled with conditional.x = TRUE", id, paste(cand_lav(cd[which(adm)[1], ]), collapse = " "))
      oc("    error: %s", if (is.na(r1$error)) "none" else gsub("\n", " ", r1$error, fixed = TRUE))
      for (w in r1$warnings) oc("    warning: %s", gsub("\n", " ", w, fixed = TRUE))
      for (w in r1$messages) oc("    message: %s", gsub("\n", " ", w, fixed = TRUE))
      oc("    tier 2 for cell %s left empty (no work-around)", id)
      cat("tier 2 for", id, "left empty: lavTestScore does not support conditional.x here (recorded verbatim).\n")
    }
  }
  if (run_t2) {
    ml <- suppressWarnings(lavaan::modindices(fit, standardized = TRUE, cov_std = TRUE, na_remove = FALSE, information = "expected"))
    # B: tier-1 formulas at lavaan's theta-hat, e, W, Gamma (the comparison of MI9 and MI12)
    eL <- s - sg; WL <- W
    gL <- crossprod(DthL, WL * eL); qL <- drop(crossprod(gL, solve(crossprod(DthL, WL * DthL), gL)))   # MI9's q, without kappa^2
    nsk <- 0L; nB <- 0L; skipped <- character(0)
    for (k in seq_len(nc)) {
      cs <- cand_lav(cd[k, ])
      im <- which((ml$lhs == cs[1] & ml$op == cs[2] & ml$rhs == cs[3]) | (cs[2] == "~~" & ml$lhs == cs[3] & ml$op == "~~" & ml$rhs == cs[1]))
      if (length(im) == 1) { L2$mi_listed[k] <- as.integer(is.finite(ml$mi[im])); L2$mi[k] <- ml$mi[im]; L2$epc[k] <- ml$epc[im]; L2$sepc_all[k] <- ml$sepc.all[im] }
      if (is.null(lts[[k]])) lts[[k]] <- lt_try(k)
      u <- lt_val(lts[[k]]); L2$scored[k] <- as.integer(!is.null(u))
      if (!is.null(u)) { L2$x2[k] <- u$X2[1]; L2$x2_scaled[k] <- u$X2.scaled[1]; if ("epc" %in% names(u)) L2$lts_epc[k] <- u$epc[1]
        tt <- lts[[k]]$value$test; L2$x2_robust[k] <- tt$X2[tt$test == "score.robust"][1] }
      L2$rs_conv[k] <- L2$x2_scaled[k] * kap_conv; L2$mi_conv[k] <- L2$mi[k] * kap_conv
      L2$epc_conv_lts[k] <- L2$lts_epc[k] * kap_conv; L2$epc_conv_mi[k] <- L2$epc[k] * kap_conv; L2$sepc_conv[k] <- L2$sepc_all[k] * kap_conv
      if (!adm[k]) next
      if (is.na(L2$scored[k]) || L2$scored[k] == 0L) {
        nsk <- nsk + 1L; skipped <- c(skipped, sprintf("%s [lavTestScore: %s]", cd$name[k],
          paste0(if (!is.na(lts[[k]]$error)) gsub("\n", " ", lts[[k]]$error, fixed = TRUE) else "no finite X2.scaled",
                 if (length(lts[[k]]$warnings)) paste0("; warning: ", gsub("\n", " ", paste(lts[[k]]$warnings, collapse = " | "), fixed = TRUE)) else ""))) }
      # B statistics
      Sb <- mi_stats(eL, DthL, matrix(col_at(ext_table(tbL, cd[k, ])), ncol = 1), WL, Gam, N - 1)
      sb <- sepc_scale(clL, thL, cd[k, ])
      L2$b_rs[k] <- Sb$RS; L2$b_qterm[k] <- (N - 1) * qL / Sb$q; L2$b_mi0u[k] <- Sb$MI0_u; L2$b_epc[k] <- Sb$epc; L2$b_epc_u[k] <- Sb$epc_u; L2$b_sepc_u[k] <- Sb$epc_u * sb
      # A against converted lavaan, recorded only
      L2$gap_rs_a[k] <- relgap(rs[k], L2$rs_conv[k]); L2$gap_epc_a[k] <- relgap(epc[k], L2$epc_conv_lts[k])
      lab <- paste(id, cd$name[k])
      if (!is.na(L2$x2_scaled[k])) { nB <- nB + 1L
        L2$gap_rs_raw_b[k] <- relgap(L2$b_rs[k], L2$rs_conv[k]); L2$gap_rob_b[k] <- relgap(L2$b_rs[k], L2$x2_robust[k] * kap_conv)
        L2$gap_rs_b[k] <- relgap(L2$b_rs[k] + L2$b_qterm[k], L2$rs_conv[k])
        chk(paste(lab, "[l] RS + q term at lavaan's theta vs X2.scaled N/(N-1)"), gap_ok(L2$b_rs[k] + L2$b_qterm[k], L2$rs_conv[k], TOL$dec))
        L2$gap_epc_lts_b[k] <- relgap(L2$b_epc[k], L2$epc_conv_lts[k])
        chk(paste(lab, "[l] d'We/d'Wd vs lavTestScore epc N/(N-1)"), gap_ok(L2$b_epc[k], L2$epc_conv_lts[k], TOL$alg)) }
      if (!is.na(L2$mi[k]) && is.finite(L2$mi[k])) {
        L2$gap_mi_b[k] <- relgap(L2$b_mi0u[k], L2$mi_conv[k]); L2$gap_epc_mi_b[k] <- relgap(L2$b_epc_u[k], L2$epc_conv_mi[k])
        chk(paste(lab, "[l] MI0 (unresidualized) vs modindices mi N/(N-1)"), gap_ok(L2$b_mi0u[k], L2$mi_conv[k], TOL$alg))
        chk(paste(lab, "[l] Delta_omega'We/d'Wd vs modindices epc N/(N-1)"), gap_ok(L2$b_epc_u[k], L2$epc_conv_mi[k], TOL$dec))
        if (!sp$cond && is.finite(L2$b_sepc_u[k]) && is.finite(L2$sepc_conv[k])) {
          L2$gap_sepc_b[k] <- relgap(L2$b_sepc_u[k], L2$sepc_conv[k])
          chk(paste(lab, "[l] unresidualized sEPC vs sepc.all N/(N-1)"), gap_ok(L2$b_sepc_u[k], L2$sepc_conv[k], TOL$alg)) }
      }
    }
    oc("cell %s: %d admissible candidates; %d with an lavTestScore value; %d skipped by lavTestScore", id, sum(adm), nB, nsk)
    for (z in skipped) oc("    skipped: %s", z)
    nlist <- sum(!adm & (is.finite(L2$x2_scaled) | is.finite(L2$mi)))
    oc("    tier-1 inadmissible candidates for which lavaan returns a finite value: %d (recorded, not compared)", nlist)
    oc("    admissible candidates modindices does not list once with a finite mi: %d", sum(adm & !(L2$mi_listed %in% 1L)))
    mx <- function(v) if (all(is.na(v))) NA_real_ else max(abs(v), na.rm = TRUE)
    cat(sprintf("tier 2: %d scored, %d skipped; max gap at lavaan's theta: RS %.2e, mi %.2e, epc(lts) %.2e, epc(mi) %.2e, sepc %.2e\n",
                nB, nsk, mx(L2$gap_rs_b), mx(L2$gap_mi_b), mx(L2$gap_epc_lts_b), mx(L2$gap_epc_mi_b), mx(L2$gap_sepc_b)))
    cat(sprintf("        recorded only, at lavaan's theta: max RS gap without the q term %.2e, vs score.robust %.2e
", mx(L2$gap_rs_raw_b), mx(L2$gap_rob_b)))
    cat(sprintf("        recorded only, tier 1 at R's theta-hat vs converted lavaan: max RS gap %.2e, max EPC gap %.2e\n", mx(L2$gap_rs_a), mx(L2$gap_epc_a)))
  }
  res_lav[[id]] <<- L2
  invisible(NULL)
}
for (id in names(CELLS)) run_cell(id, CELLS[[id]])

# =============================================================================
# 5. CROSS-CELL CHECKS
# =============================================================================
ge <- gam_keep[c("E0", "E1", "E2")]
chk("E0 E1 E2 share one Gamma (same data, Stage 1 only)", max(abs(ge$E0$Gam - ge$E1$Gam)) <= 1e-14 && max(abs(ge$E0$Gam - ge$E2$Gam)) <= 1e-14)
gam_note <- "committed lavaan_case_E_gamma.csv: not compared (smoke)"
if (!SMOKE) {
  cg <- read.csv(file.path("fixtures", "expected", "lavaan_case_E_gamma.csv"), colClasses = "character", check.names = FALSE)
  if (identical(cg$label, ge$E0$labs) && identical(names(cg)[-1], ge$E0$labs)) {
    Gc <- matrix(as.numeric(unlist(cg[, -1])), nrow(cg)); dg <- max(abs(Gc - ge$E0$Gam))
    gam_note <- sprintf("committed lavaan_case_E_gamma.csv vs this run's NACOV (lavaan %s): max abs gap %.3e, max relative to max|Gamma| %.3e; %s",
                        LAVAAN_VER, dg, dg / max(abs(ge$E0$Gam)), if (dg <= 1e-10) "matches to 1e-10" else "DOES NOT match to 1e-10")
  } else gam_note <- "committed lavaan_case_E_gamma.csv: labels differ from this run's labels (not compared)"
}
cat("\n", gam_note, "\n", sep = "")
oc("%s", gam_note)

if (length(fails)) {
  cat("\nSTOP THE LINE: ", length(fails), " check(s) failed; nothing written:\n", paste0("  ", head(fails, 40), collapse = "\n"), "\n", sep = "")
  stop("stop-the-line checks failed", call. = FALSE)
}

# =============================================================================
# 6. WRITE (everything above has passed)
# =============================================================================
bind <- function(l) { x <- do.call(rbind, l); rownames(x) <- NULL; x }
lavout <- bind(res_lav)
numcols <- setdiff(names(lavout), c("cell", "cand", "class", "scored", "mi_listed"))
for (cn in numcols) lavout[[cn]] <- f17(lavout[[cn]])
files <- file.path(OUT_EXP, c("mi_fits.csv", "mi_theta.csv", "mi_s.csv", "mi_gamma.csv", "mi_tier1.csv", "lavaan_mi.csv", "lavaan_mi_outcomes.txt"))
tabs <- list(bind(res_fits), bind(res_theta), bind(res_s), bind(res_gam), bind(res_t1), lavout)
for (tt in tabs) for (cn in names(tt)) if (is.character(tt[[cn]]))
  stopifnot(!any(grepl("[,\"\n]", tt[[cn]])))                 # no comma, quote or newline in any field (Stata reading convention)
for (i in seq_along(tabs)) write_csv_lf(tabs[[i]], files[i], na = "")
write_lines_lf(outcome_lines, files[7])

man_pk <- c(
  paste("lavaan", LAVAAN_VER, "(asserted == 0.7.3 at run time; chosen because @sec-mi was re-read and run against 0.7-3 and 0.7.2 is no longer installed)"),
  "generator: fixtures/generate/gen_mi.R",
  paste("lavaan call:", LAVAAN_CALL),
  "tier 1: lavaan's s and NACOV as inputs; W = 1/diag(NACOV); Gauss-Newton to max|D'We| < 1e-12 (R's own theta-hat); sigma closed form; Delta complex step h = 1e-30; n = N - 1",
  "rank class: sigma_(npar+1)/sigma_1 of [Delta_theta Delta_omega] padded with zero rows; stop if a ratio lies in [1e-11, 1e-4]; no cutoff chosen",
  "tier 2: modindices(standardized, cov_std TRUE, na_remove FALSE, information expected); lavTestScore(add = one candidate, univariate, epc, information expected); conversions times N/(N-1)",
  "stop-the-line comparison at lavaan's own theta-hat (MI9, MI12 tolerances 1e-6 / 1e-8, unchanged; RS plus MI9's q term, changed after the first real run, owner 2026-12-02); R's theta-hat against lavaan recorded as gap_*_a, not gating",
  gam_note,
  paste0("data md5 (input): ", paste(sprintf("%s %s", names(DATA_MD5), DATA_MD5), collapse = "; ")),
  if (SMOKE) "SMOKE RUN: simulated data, not a fixture" else "real run",
  R.version.string)
write_manifest(MAN, files,
  seeds = if (SMOKE) sprintf("smoke only: simulated data, seeds %d + 1..5", SMOKE_SEED) else "none (deterministic given the committed data)",
  extra = list(packages = man_pk))
cat(sprintf("\n%d files written under %s; %s written.%s\n", length(files), if (is.na(root)) "fixtures/expected" else normalizePath(OUT_EXP, winslash = "/"), MAN,
            if (SMOKE) "  SMOKE RUN: nothing was written to fixtures/." else ""))
