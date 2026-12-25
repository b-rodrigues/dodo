# ---------------------------------------------------------------------------
# Drafted by a read-only agent (2026-11-23); reviewed by the main session, which
# fixed the P9 population (ERRATUM below) and ran the file in smoke mode (seed
# 16180) before its SHA-256 was recorded in prereg-p9.md section 6.
#
# dwlsmv fixture generation -- residual covariances (ptype 10, canonical
# `rescov`): data, lavaan tier-2 references, base-R tier-1 sigma and Delta
# (package section 11 step 3, docs/notes/residual-covariances/package.md;
#  derivation @sec-rescov RC1, RC2; spec 4.8 grammar and theta order).
#
# WHAT THIS CERTIFIES (docs/prereg-template.md 3a)
#   Tier 2, cells P2 P3 P4 P5 P6 P7a P8: lavaan's estimates, robust SEs, df,
#   and the scaled-shifted statistic (T, df, trM, trM2, a, b, T3, as
#   20_lavaan_reference.R records them) for models that carry residual
#   covariances. Comparator differs from dwlsmv in code and optimizer and
#   SHARES the model definition rho_jk = [Lambda Phi Lambda']_jk + theta_jk;
#   whether that is lavaan's own meaning is checked here, for every cell, as a
#   printed implied-correlation gap (a diagnostic, not a criterion; the
#   preregistered 1e-12 check is applied to P9 only).
#   Tier 1, cells P4 P6 P8: sigma(theta) in closed form and Delta by complex
#   step (as 99q_), at a STATED theta (non-round values, below). Comparator for
#   Delta: central difference at production's step, printed, never asserted.
#   Tier 1 is written so a Stata test can feed theta to dwls_model() and
#   dwls_delta() and compare.
#   Expected-refusal cells P1 and P9: an OUTCOME RECORD only (converged, df,
#   every warning, message and error verbatim, whether SEs are finite, and for
#   P9 the parameterization check, the rho check and the L-class of
#   prereg-p9.md section 5). No estimate of either cell is written anywhere;
#   no estimate of either is a comparison target.
#
# WHAT IT DOES NOT CERTIFY
#   The rank decision (that is dwlsmv's own, studied in prereg-p1p8.md and
#   prereg-p9.md); P7b (not a cell); multiple groups; efa() blocks; the
#   conditional-covariate mode; the PSD of Theta (no fixture; the stated
#   Theta diagonals are only asserted positive); lavaan's Delta, Gamma and
#   vcov (not requested for this package step); anything about SEs beyond
#   lavaan's own.
#
# PROVENANCE
#   P2 P3 P7a P8 (and P1): fixtures/data/case_E.csv (committed; generator
#     10_fixtures.R l.118-191). P2 and P3 use y1-y4, P1 uses y1-y3.
#   P9: fixtures/data/rescov_p9.csv, the FROZEN recipe of prereg-p9.md section
#     2 (RNGkind("Mersenne-Twister", "Inversion", "Rejection"), then
#     set.seed(20261123L) immediately before its own draw, N 500, lambda
#     (.7, .6, .7, .6), thresholds c(-1, 0, 1), findInterval() + 1L, y1-y4).
#   P4 P5 P6: fixtures/data/rescov_long.csv, NEW. Constants CHOSEN BEFORE
#     MEASURING (owner, 2026-11-23): N 1000; same RNGkind as P9; seed 20261127L
#     set immediately before the draw; six items y1-y6, 3 categories,
#     thresholds c(-0.5, 0.5); F1 -> y1-y3, F2 -> y4-y6, all lambda 0.7, factor
#     correlation 0.5, Theta diagonal 1 - lambda^2, residual covariances 0.2 on
#     (y4,y1), (y5,y2), (y6,y3). Sigma* is checked positive definite before the
#     draw (stop() otherwise).
#   lavaan 0.7.2, the default library, asserted at run time (as 99t_).
#   Stated theta of the three tier-1 cells: chosen here, before any run, as
#   non-round values; nothing was tuned to a result. Sigma* positive definite
#   and Theta_jj > 0 are asserted.
#
# LAVAAN OPTIONS, cells P2-P8 (as 20_, 99t_):
#   sem(model, data, ordered = <all items>, estimator = "WLSMV",
#       parameterization = "delta", test = "scaled.shifted",
#       zero.add = c(0.5, 0), zero.keep.margins = TRUE, std.lv = TRUE)
#   EXCEPT P5: std.lv = FALSE (lavaan's marker metric: the first loading of each
#   factor fixed at 1; psi11, psi22, psi21 free). Case E structure (P7a, P8):
#   `f2 ~ f1`, as 20_'s M_STR; std.lv TRUE fixes the DISTURBANCE variance of f2
#   (20_ asserts this).
#   P1 uses the same options as P2-P8 (std.lv TRUE). P9's call is exactly the
#   preregistered one: sem(model, data, ordered = <all four>, estimator =
#   "WLSMV", parameterization = "delta", std.lv = TRUE) and nothing else.
#
# STOP-THE-LINE CHECKS (all set before the first run; nothing is written if
# one fails; no tolerance here is a criterion on an estimator):
#   [d]  every committed or drawn dataset is complete, integer, with every
#        category occupied in every item (an absent marginal category is the
#        preregistration's F4); the CSV round trip returns the drawn data
#   [s]  Sigma* positive definite for both draws
#   [t1] theta-stated cells: unit diagonal to 1e-14; Sigma* PD; Theta_jj > 0;
#        Delta's threshold block is the identity and has no other entries in
#        the threshold rows or columns (1e-14); each rescov column of Delta is
#        the unit vector at its pair's correlation row (1e-14, rounding for an
#        exact identity, as the derivation's RC2.1 chunk)
#   [l]  P2-P8: converged; df equals the preregistration's by-hand df;
#        every free parameter's estimate and SE finite; the scaled-shifted
#        traces rebuilt from lavaan's own Delta and Gamma reproduce lavaan's
#        trM, trM2, a, b, T3 to 1e-12 relative where df > 0 (as 20_; at df = 0
#        the rebuild is skipped and only T and df are recorded)
#   PRINTED, NOT ASSERTED: complex step vs central difference of Delta; the
#   implied-correlation gap against Lambda Phi Lambda' + Theta for every
#   target cell; cell counts of the two new datasets; whether each lavaan fit
#   is admissible (post.check).
#   P9 (preregistered, prereg-p9.md section 5): the parameterization check, then
#   the rho check at <= 1e-12, are RECORDED, never stop the line.
#
# FILES (naming follows the committed expected/ precedent: data under
# fixtures/data; lavaan_<topic>.csv for tier 2; <topic>_tier1_<what>.csv for
# tier 1; one manifest, MANIFEST_rescov.json)
#   fixtures/data/rescov_p9.csv            P9 dataset, y1-y4, codes 1-4
#   fixtures/data/rescov_long.csv          P4-P6 dataset, y1-y6, codes 1-3
#   fixtures/expected/lavaan_rescov_cells.csv       one row per attempted cell
#   fixtures/expected/lavaan_rescov_parameters.csv  P2-P8: cell, label, lhs, op,
#        rhs, free, est, se, z, pvalue (labels as 20_: paste0(lhs, op, rhs); a
#        rescov is "y4~~y1", row > col as the spec stores it; a threshold is
#        "y1|t1")
#   fixtures/expected/lavaan_rescov_fit.csv         P2-P8 long: cell, quantity,
#        value; quantities N npar T df trM trM2 a b T3 df_scaled pvalue_scaled
#   fixtures/expected/lavaan_rescov_outcomes.txt    P1, P9 outcome records,
#        plain text, LF, every warning verbatim (continuation lines indented 4
#        spaces). Not read by Stata. Holds NO estimate
#   fixtures/expected/rescov_tier1_theta.csv  cell, ptype, name, row, col, free,
#        idx, value: the whole parameter table in theta order, fixed rows
#        included (idx empty for them); ptype 1 lambda, 2 psi, 3 beta, 4 tau,
#        10 rescov; names y<j>|t<c>, lambda_<item>_<factor>, beta_<to>_<from>,
#        psi_<i>_<j> (i >= j), rescov_<row>_<col> (row > col), after
#        60_lavaan_modelimplied.R; theta order thresholds, lambda by (item,
#        factor), beta by (to, from), psi lower triangle row-major, rescov by
#        (row, col) (spec 4.8, D2)
#   fixtures/expected/rescov_tier1_sigma.csv  cell, label, value (s order)
#   fixtures/expected/rescov_tier1_delta.csv  cell, row, col, value (dense;
#        rows are s labels, cols are free-parameter names)
#   fixtures/MANIFEST_rescov.json
#   All numbers written with sprintf("%.17g"). Read in Stata with
#   delimiters(",") stringcols(_all) and strtoreal(). Empty = missing.
#   fixtures/verify.R needs an entry (the main session adds it; this draft
#   does not edit verify.R).
#
# RUN (repository root)
#   Rscript fixtures/generate/gen_rescov.R                        # real fixtures
#   Rscript fixtures/generate/gen_rescov.R --smoke <seed> <outdir>
#       Smoke run: both draws (P9 and rescov_long) use <seed> through the SAME
#       functions as the real run, everything is written under <outdir>
#       (mirroring fixtures/), nothing is written to fixtures/. The two real
#       seeds, 20261123 and 20261127, are refused in smoke mode, and so is an
#       <outdir> inside fixtures/.
# ---------------------------------------------------------------------------
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

source(file.path("fixtures", "generate", "00_common.R"))

if (!requireNamespace("lavaan", quietly = TRUE))
  stop("lavaan is required for tier-2 fixtures.")
library(lavaan)
# the default library's version, as 99t_; a different version stops the line
# instead of moving a fixture
stopifnot(as.character(packageVersion("lavaan")) == "0.7.2")
LAVAAN_VER <- as.character(packageVersion("lavaan"))

# --- mode ----------------------------------------------------------------------
SEED_P9   <- 20261123L   # frozen, prereg-p9.md section 2
SEED_LONG <- 20261127L   # owner, 2026-11-23
args <- commandArgs(TRUE)
SMOKE <- length(args) >= 1 && identical(args[1], "--smoke")
if (SMOKE) {
  if (length(args) != 3) stop("usage: gen_rescov.R --smoke <seed> <outdir>")
  seed_p9 <- seed_long <- as.integer(args[2])
  if (is.na(seed_p9) || seed_p9 %in% c(SEED_P9, SEED_LONG))
    stop("smoke seed must be an integer other than 20261123 and 20261127")
  root <- args[3]
  # refuse an outdir inside the repository fixtures/ BEFORE creating anything
  if (startsWith(tolower(normalizePath(root, winslash = "/", mustWork = FALSE)),
                 tolower(normalizePath("fixtures", winslash = "/", mustWork = TRUE))))
    stop("smoke outdir must not be inside fixtures/")
  dir.create(file.path(root, "fixtures", "data"),     recursive = TRUE, showWarnings = FALSE)
  dir.create(file.path(root, "fixtures", "expected"), recursive = TRUE, showWarnings = FALSE)
} else {
  if (length(args) != 0) stop("usage: gen_rescov.R [--smoke <seed> <outdir>]")
  seed_p9 <- SEED_P9; seed_long <- SEED_LONG
  root <- NA_character_      # real run: paths stay relative, "fixtures/...", as verify.R requires
}
under_root <- function(...) if (is.na(root)) file.path(...) else file.path(root, ...)
OUT_DATA <- under_root("fixtures", "data")
OUT_EXP  <- under_root("fixtures", "expected")
MAN      <- under_root("fixtures", "MANIFEST_rescov.json")
CASE_E   <- file.path("fixtures", "data", "case_E.csv")        # always the committed one
stopifnot(file.exists(CASE_E))

f17 <- function(x) sprintf("%.17g", x)
write_lines_lf <- function(x, path) {          # LF on every platform, as write_csv_lf
  con <- file(path, open = "wb"); on.exit(close(con))
  writeLines(x, con, sep = "\n"); invisible(path)
}

# =============================================================================
# 1. THE TWO DRAWS (the frozen code path: one function each, seed as argument)
# =============================================================================
# P9, prereg-p9.md section 2, "Recipe in full". RNGkind and set.seed come
# immediately before the draw, so no other cell's draws affect it.
#
# ERRATUM (owner, 2026-11-23; recorded in prereg-p9.md section 6): the recipe
# line "Sigma[1,2] <- Sigma[2,1] <- 0.2" ASSIGNS, where the frozen specification
# ("Sigma* = lambda lambda' + Theta ... theta12 = theta34 = 0.2"), the
# independent constants check (constants_check_p9.R: correlation 0.62,
# eigenvalues 2.467 0.785 0.383 0.365) and the accepted floor (corner 0.494)
# all ADD theta to lambda_j lambda_k. The draw uses the checked population:
# 0.2 is added, giving correlation 0.62 for pairs (1,2) and (3,4). No constant
# changed.
draw_p9 <- function(seed) {
  lam <- c(0.7, 0.6, 0.7, 0.6)
  Sigma <- tcrossprod(lam) + diag(1 - lam^2)
  Sigma[1, 2] <- Sigma[2, 1] <- Sigma[1, 2] + 0.2   # theta12 added (ERRATUM above)
  Sigma[3, 4] <- Sigma[4, 3] <- Sigma[3, 4] + 0.2   # theta34 added
  stopifnot(all(abs(diag(Sigma) - 1) < 1e-15), min(eigen(Sigma, only.values = TRUE)$values) > 0)  # [s]
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)                              # immediately before the draw
  Z <- matrix(rnorm(500 * 4), 500, 4)         # column-major fill
  ystar <- Z %*% chol(Sigma)
  Y <- vapply(1:4, function(j) findInterval(ystar[, j], c(-1, 0, 1)) + 1L, integer(500))
  colnames(Y) <- sprintf("y%d", 1:4)
  list(data = as.data.frame(Y), Sigma = Sigma)
}

# rescov_long (owner, 2026-11-23, chosen before measuring); same RNG kinds as P9
draw_long <- function(seed) {
  lam <- 0.7
  Lam <- matrix(0, 6, 2); Lam[1:3, 1] <- lam; Lam[4:6, 2] <- lam
  Phi <- matrix(c(1, 0.5, 0.5, 1), 2, 2)
  Sigma <- Lam %*% Phi %*% t(Lam) + diag(1 - lam^2, 6)      # Sigma* = Lambda Phi Lambda' + Theta
  for (pr in list(c(4, 1), c(5, 2), c(6, 3)))              # residual covariances 0.2, added to Theta
    Sigma[pr[1], pr[2]] <- Sigma[pr[2], pr[1]] <- Sigma[pr[1], pr[2]] + 0.2
  stopifnot(all(abs(diag(Sigma) - 1) < 1e-15))
  if (!(min(eigen(Sigma, only.values = TRUE)$values) > 0))                                 # [s]
    stop("rescov_long: population Sigma* is not positive definite")
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(seed)                              # immediately before the draw
  Z <- matrix(rnorm(1000 * 6), 1000, 6)
  ystar <- Z %*% chol(Sigma)
  Y <- vapply(1:6, function(j) findInterval(ystar[, j], c(-0.5, 0.5)) + 1L, integer(1000))
  colnames(Y) <- sprintf("y%d", 1:6)
  list(data = as.data.frame(Y), Sigma = Sigma)
}

check_data <- function(d, K, label) {                                                     # [d]
  stopifnot(is.data.frame(d), all(complete.cases(d)), all(vapply(d, is.integer, TRUE)))
  occ <- vapply(d, function(v) length(unique(v)), 1L)
  if (!all(occ == K)) stop(label, ": an absent marginal category (F4, operational): ",
                           paste(names(d), occ, collapse = " "))
  stopifnot(all(unlist(d) >= 1L), all(unlist(d) <= K))
  invisible(TRUE)
}
roundtrip <- function(d) {          # the committed bytes are what lavaan sees
  tmp <- tempfile(fileext = ".csv"); write_csv_lf(d, tmp)
  back <- read.csv(tmp); unlink(tmp)
  stopifnot(identical(as.list(back), as.list(d)))
  invisible(TRUE)
}

dr9 <- draw_p9(seed_p9);     d9 <- dr9$data;   check_data(d9, 4L, "rescov_p9");   roundtrip(d9)
drL <- draw_long(seed_long); dL <- drL$data;   check_data(dL, 3L, "rescov_long"); roundtrip(dL)
cat(sprintf("%s: P9 seed %d, rescov_long seed %d\n", if (SMOKE) "SMOKE" else "REAL", seed_p9, seed_long))
cat("P9 population correlation matrix as drawn (rho12 = rho34 = 0.62; see ERRATUM):\n"); print(round(dr9$Sigma, 3))
cat("P9 item counts:\n");  print(lapply(d9, table))
cat("rescov_long item counts:\n"); print(lapply(dL, table))
mincell <- function(d) min(unlist(lapply(combn(names(d), 2, simplify = FALSE),
                                         function(pr) as.vector(table(d[[pr[1]]], d[[pr[2]]])))))
cat(sprintf("smallest observed bivariate cell count: P9 %d, rescov_long %d (diagnostic; empty cells are permitted)\n",
            mincell(d9), mincell(dL)))

dE <- read.csv(CASE_E)
stopifnot(all(complete.cases(dE)), ncol(dE) == 6, identical(names(dE), sprintf("y%d", 1:6)))   # [d]
check_E <- vapply(dE, function(v) length(unique(v)), 1L); stopifnot(all(check_E == 3L))

# =============================================================================
# 2. TIER 1: sigma(theta) in closed form, Delta by complex step, at stated theta
# =============================================================================
# Base R only; written for this file, not extracted from the derivation, so it
# is a second implementation of RC1/RC2.1 (differs in code; shares the model
# definition). Every function is complex-safe.
T1_TAU <- c(-0.5231, 0.4817,  -0.4390, 0.5524,  -0.6012, 0.3978,        # y1 y2 y3
            -0.4766, 0.5183,  -0.5547, 0.4291,  -0.4108, 0.6120)        # y4 y5 y6; 2 per item
CS_H   <- 1e-30
TOL_T1 <- 1e-14

# a cell: p indicators, m factors; L (p x m, NA = no row), B (m x m, to x from, NA = no row),
# Psi (m x m lower triangle, NA = no row) with its free flags, R (rescov pairs row > col) with values.
t1_cell <- function(name, p, m, L, B, Psi, Psifree, R, Rval, tau = T1_TAU) {
  stopifnot(length(tau) == 2 * p, all(R[, 1] > R[, 2]), nrow(R) == length(Rval))
  o <- order(R[, 1], R[, 2]); R <- R[o, , drop = FALSE]; Rval <- Rval[o]
  rows <- list()
  add <- function(ptype, nm, r, cc, free, val)
    rows[[length(rows) + 1L]] <<- data.frame(cell = name, ptype = ptype, name = nm, row = r, col = cc,
                                             free = free, value = val, stringsAsFactors = FALSE)
  k <- 0L
  for (j in seq_len(p)) for (cc in 1:2) { k <- k + 1L; add(4L, sprintf("y%d|t%d", j, cc), j, cc, TRUE, tau[k]) }
  for (r in seq_len(p)) for (cc in seq_len(m)) if (!is.na(L[r, cc]))
    add(1L, sprintf("lambda_%d_%d", r, cc), r, cc, TRUE, L[r, cc])
  for (r in seq_len(m)) for (cc in seq_len(m)) if (!is.na(B[r, cc]))
    add(3L, sprintf("beta_%d_%d", r, cc), r, cc, TRUE, B[r, cc])
  for (r in seq_len(m)) for (cc in seq_len(r)) if (!is.na(Psi[r, cc]))
    add(2L, sprintf("psi_%d_%d", r, cc), r, cc, Psifree[r, cc], Psi[r, cc])
  for (i in seq_len(nrow(R))) add(10L, sprintf("rescov_%d_%d", R[i, 1], R[i, 2]), R[i, 1], R[i, 2], TRUE, Rval[i])
  tb <- do.call(rbind, rows)
  tb$idx <- ifelse(tb$free, cumsum(tb$free), NA_integer_)
  list(name = name, p = p, m = m, T = 2L * p, tb = tb)
}

# sigma(theta) = (tau, off-diagonal of Sigma*, column-major lower triangle); th = the FREE vector
t1_sigma <- function(cl, th) {
  tb <- cl$tb; p <- cl$p; m <- cl$m
  z <- th[1] * 0
  v <- rep(z, nrow(tb)) + tb$value
  v[tb$free] <- th                                 # tb is in theta order, so idx = position
  L <- matrix(z, p, m); B <- matrix(z, m, m); Ps <- matrix(z, m, m); Th <- matrix(z, p, p)
  for (i in seq_len(nrow(tb))) {
    r <- tb$row[i]; cc <- tb$col[i]
    switch(as.character(tb$ptype[i]),
           "1"  = { L[r, cc] <- v[i] },
           "3"  = { B[r, cc] <- v[i] },
           "2"  = { Ps[r, cc] <- v[i]; Ps[cc, r] <- v[i] },
           "10" = { Th[r, cc] <- v[i]; Th[cc, r] <- v[i] })
  }
  A <- diag(m) + z; Bk <- diag(m) + z                # (I - B)^-1 = I + B + ... + B^(m-1), B nilpotent
  for (k in seq_len(max(m - 1, 0))) { Bk <- Bk %*% B; A <- A + Bk }
  stopifnot(max(Mod(Bk %*% B)) == 0)
  LPL <- L %*% (A %*% Ps %*% t(A)) %*% t(L)
  S <- LPL + Th                                      # off-diagonal of Sigma*
  list(sigma = c(v[tb$ptype == 4L], S[lower.tri(S)]), LPL = LPL, Th = Th)
}
t1_labels <- function(cl) c(sprintf("y%d|t%d", rep(seq_len(cl$p), each = 2), rep(1:2, cl$p)),
                            correlation_labels(cl$p))
t1_cs_delta <- function(cl, th) {
  D <- matrix(0, length(t1_sigma(cl, th)$sigma), length(th))
  for (j in seq_along(th)) { tz <- as.complex(th); tz[j] <- tz[j] + 1i * CS_H
                             D[, j] <- Im(t1_sigma(cl, tz)$sigma) / CS_H }
  D
}
t1_fd_delta <- function(cl, th) {                    # production's recipe, DIAGNOSTIC only
  D <- matrix(0, length(t1_sigma(cl, th)$sigma), length(th))
  for (j in seq_along(th)) { h <- 1e-5 * max(1, abs(th[j])); tp <- th; tm <- th
    tp[j] <- th[j] + h; tm[j] <- th[j] - h
    D[, j] <- (t1_sigma(cl, tp)$sigma - t1_sigma(cl, tm)$sigma) / (2 * h) }
  D
}

NA_m <- function(r, c) matrix(NA_real_, r, c)
mk_L <- function(p, m, entries) { L <- NA_m(p, m); for (e in entries) L[e[1], e[2]] <- e[3]; L }

# P4: F1 -> y1-y3, F2 -> y4-y6, unit variance, psi F2 F1 free, no beta, three rescov
P4_L <- mk_L(6, 2, list(c(1, 1, .72), c(2, 1, .65), c(3, 1, .58), c(4, 2, .69), c(5, 2, .61), c(6, 2, .77)))
P_unit <- function(psi21) { P <- NA_m(2, 2); P[1, 1] <- 1; P[2, 2] <- 1; if (!is.na(psi21)) P[2, 1] <- psi21; P }
PF_21  <- function() { F <- matrix(FALSE, 2, 2); F[2, 1] <- TRUE; F }               # only psi21 free
R3     <- rbind(c(4, 1), c(5, 2), c(6, 3)); R3v <- c(0.173, 0.211, 0.137)
cell_P4 <- t1_cell("P4", 6, 2, P4_L, NA_m(2, 2), P_unit(0.43), PF_21(), R3, R3v)
# P6: P4 plus the cross-loading F1 -> y4 (item 4, factor 1)
P6_L <- P4_L; P6_L[4, 1] <- 0.19
cell_P6 <- t1_cell("P6", 6, 2, P6_L, NA_m(2, 2), P_unit(0.43), PF_21(), R3, R3v)
# P8: Case E (F2 <- F1, beta free, both unit variance: psi11 = psi22 = 1, psi22 the DISTURBANCE), rescov y5 y4
P8_L <- mk_L(6, 2, list(c(1, 1, .74), c(2, 1, .66), c(3, 1, .58), c(4, 2, .71), c(5, 2, .62), c(6, 2, .53)))
P8_B <- NA_m(2, 2); P8_B[2, 1] <- 0.413
cell_P8 <- t1_cell("P8", 6, 2, P8_L, P8_B, P_unit(NA_real_), matrix(FALSE, 2, 2),
                   rbind(c(5, 4)), 0.187)

t1_cells <- list(cell_P4, cell_P6, cell_P8)
t1_theta <- list(); t1_sig <- list(); t1_del <- list()
for (cl in t1_cells) {
  th <- cl$tb$value[cl$tb$free]
  sg <- t1_sigma(cl, th)
  D  <- t1_cs_delta(cl, th); Dfd <- t1_fd_delta(cl, th)
  slab <- t1_labels(cl); plab <- cl$tb$name[cl$tb$free]
  stopifnot(length(sg$sigma) == length(slab), nrow(D) == length(slab), ncol(D) == length(plab))
  # [t1] Sigma* PD, unit diagonal, Theta_jj > 0 (real evaluation)
  Theta <- sg$Th + diag(1 - diag(sg$LPL), cl$p); Sig <- sg$LPL + Theta
  ev <- eigen(Sig, symmetric = TRUE, only.values = TRUE)$values
  stopifnot(max(abs(diag(Sig) - 1)) < TOL_T1, min(ev) > 0, all(diag(Theta) > 0))
  # [t1] threshold block of Delta: identity, nothing else in the threshold rows or columns
  Tn <- cl$T; ist <- cl$tb$ptype[cl$tb$free] == 4L
  stopifnot(max(abs(D[seq_len(Tn), ist] - diag(Tn))) < TOL_T1, max(abs(D[seq_len(Tn), !ist])) < TOL_T1,
            max(abs(D[-seq_len(Tn), ist])) < TOL_T1)
  # [t1] each rescov column of Delta is the unit vector at its pair's correlation row
  lt <- which(lower.tri(matrix(0, cl$p, cl$p)), arr.ind = TRUE)
  for (j in which(cl$tb$ptype[cl$tb$free] == 10L)) {
    tr <- cl$tb[cl$tb$free, ][j, ]
    e <- numeric(nrow(D)); e[Tn + which(lt[, 1] == tr$row & lt[, 2] == tr$col)] <- 1
    stopifnot(max(abs(D[, j] - e)) < TOL_T1)
  }
  cat(sprintf("tier 1 %s: sigma %d x theta %d, min eig Sigma* %.4f, min Theta_jj %.4f, max |Delta cs - fd| %.2e (diagnostic)\n",
              cl$name, nrow(D), ncol(D), min(ev), min(diag(Theta)), max(abs(D - Dfd))))
  tbo <- cl$tb
  t1_theta[[cl$name]] <- data.frame(cell = tbo$cell, ptype = tbo$ptype, name = tbo$name, row = tbo$row,
    col = tbo$col, free = as.integer(tbo$free), idx = tbo$idx, value = f17(tbo$value))
  t1_sig[[cl$name]] <- data.frame(cell = cl$name, label = slab, value = f17(sg$sigma))
  t1_del[[cl$name]] <- data.frame(cell = cl$name, row = rep(slab, times = length(plab)),
                                  col = rep(plab, each = length(slab)), value = f17(as.vector(D)))
}

# =============================================================================
# 3. TIER 2: lavaan
# =============================================================================
capture_all <- function(expr) {                       # every warning and message kept verbatim, in order
  warns <- character(0); msgs <- character(0); err <- NA_character_
  val <- tryCatch(withCallingHandlers(expr,
           warning = function(w) { warns <<- c(warns, conditionMessage(w)); invokeRestart("muffleWarning") },
           message = function(m) { msgs  <<- c(msgs,  conditionMessage(m)); invokeRestart("muffleMessage") }),
         error = function(e) { err <<- conditionMessage(e); NULL })
  list(value = val, warnings = warns, messages = msgs, error = err)
}
ord_df <- function(d) { d[] <- lapply(d, ordered); d }

LAVAAN_CALL <- paste('sem(model, data, ordered = <all items>, estimator = "WLSMV", parameterization = "delta",',
                     'test = "scaled.shifted", zero.add = c(0.5, 0), zero.keep.margins = TRUE, std.lv = <TRUE; FALSE for P5>)')
fit_cell <- function(model, d, std.lv)
  lavaan::sem(model, data = d, ordered = names(d), estimator = "WLSMV", parameterization = "delta",
              test = "scaled.shifted", zero.add = c(0.5, 0.0), zero.keep.margins = TRUE, std.lv = std.lv)

M_L6 <- "f1 =~ y1 + y2 + y3; f2 =~ y4 + y5 + y6"
RES3 <- "y4 ~~ y1; y5 ~~ y2; y6 ~~ y3"
#   cell  data   items  model                                                    std.lv  df (by hand, prereg-p1p8.md 1)
CELLS <- list(
  P2  = list("E", 1:4, "f =~ y1 + y2 + y3 + y4; y2 ~~ y1",                                    TRUE,  1),
  P3  = list("E", 1:4, "f1 =~ y1 + y2; f2 =~ y3 + y4; f2 ~~ f1; y3 ~~ y1",                    TRUE,  0),
  P4  = list("L", 1:6, paste(M_L6, "f2 ~~ f1", RES3, sep = "; "),                             TRUE,  5),
  P5  = list("L", 1:6, paste(M_L6, "f2 ~~ f1", RES3, sep = "; "),                             FALSE, 5),
  P6  = list("L", 1:6, paste("f1 =~ y1 + y2 + y3 + y4; f2 =~ y4 + y5 + y6", "f2 ~~ f1", RES3, sep = "; "), TRUE, 4),
  P7a = list("E", 1:6, paste(M_L6, "f2 ~ f1", "y2 ~~ y1", sep = "; "),                        TRUE,  7),
  P8  = list("E", 1:6, paste(M_L6, "f2 ~ f1", "y5 ~~ y4", sep = "; "),                        TRUE,  7))
DATA <- list(E = ord_df(dE), L = ord_df(dL), P9 = ord_df(d9))
DNAME <- c(E = "case_E", L = "rescov_long", P9 = "rescov_p9")

trace_noU <- function(Gm, Dl) {                       # as 20_lavaan_reference.R
  w <- 1 / diag(Gm); WD <- w * Dl; Ei <- solve(crossprod(Dl, WD))
  G <- Gm %*% WD; B <- crossprod(WD, G); C <- crossprod(G, w * G); EB <- Ei %*% B
  c(trM  = sum(w * diag(Gm)) - sum(Ei * B),
    trM2 = drop(crossprod(w, (Gm * Gm) %*% w)) - 2 * sum(Ei * C) + sum(EB * t(EB)))
}
TOL_T3 <- 1e-12                                       # as 20_'s rebuild check (1e-12 relative)

# Sigma* off-diagonal rebuilt from lavaan's parameter table, against lavaan's own implied correlations.
# Diagnostic for P2-P8 (printed); the preregistered 1e-12 criterion for P9 (recorded).
pt_rho_gap <- function(fit, p) {
  pt <- lavaan::parTable(fit); yn <- sprintf("y%d", seq_len(p)); fn <- lavNames(fit, "lv")
  m <- length(fn); L <- matrix(0, p, m); B <- matrix(0, m, m); Ps <- matrix(0, m, m); Th <- matrix(0, p, p)
  for (i in seq_len(nrow(pt))) {
    a <- pt$lhs[i]; b <- pt$rhs[i]; e <- pt$est[i]
    if (pt$op[i] == "=~") L[match(b, yn), match(a, fn)] <- e
    else if (pt$op[i] == "~" && a %in% fn && b %in% fn) B[match(a, fn), match(b, fn)] <- e
    else if (pt$op[i] == "~~" && a %in% fn && b %in% fn) { Ps[match(a, fn), match(b, fn)] <- e; Ps[match(b, fn), match(a, fn)] <- e }
    else if (pt$op[i] == "~~" && a %in% yn && b %in% yn && a != b) { Th[match(a, yn), match(b, yn)] <- e; Th[match(b, yn), match(a, yn)] <- e }
  }
  A <- solve(diag(m) - B); S <- L %*% (A %*% Ps %*% t(A)) %*% t(L) + Th
  im <- lavInspect(fit, "implied")$cov[yn, yn]
  max(abs(S[lower.tri(S)] - im[lower.tri(im)]))
}

lav_rows <- list(); lav_pars <- list(); lav_fit <- list(); lav_cells <- list()
for (tag in names(CELLS)) {
  s <- CELLS[[tag]]; d <- DATA[[s[[1]]]][, sprintf("y%d", s[[2]]), drop = FALSE]
  r <- capture_all(fit_cell(s[[3]], d, s[[4]])); fit <- r$value
  if (!is.null(r$error) && !is.na(r$error)) stop(tag, ": lavaan errored: ", r$error)
  if (!isTRUE(lavInspect(fit, "converged"))) stop(tag, ": did not converge")                 # [l]
  fm <- fitMeasures(fit, c("df", "npar", "ntotal", "df.scaled", "pvalue.scaled"))
  if (fm[["df"]] != s[[5]]) stop(tag, ": lavaan df ", fm[["df"]], " but the by-hand df is ", s[[5]])   # [l]
  adm <- isTRUE(capture_all(lavInspect(fit, "post.check"))$value)
  pe <- lavaan::parameterEstimates(fit, ci = FALSE); pt <- lavaan::parTable(fit)
  pe$label <- paste0(pe$lhs, pe$op, pe$rhs); pt$label <- paste0(pt$lhs, pt$op, pt$rhs)
  stopifnot(!anyDuplicated(pe$label), !anyDuplicated(pt$label))
  pe$free <- as.integer(pt$free[match(pe$label, pt$label)] > 0)
  fr <- pe[pe$free == 1, ]
  if (!all(is.finite(fr$est)) || !all(is.finite(fr$se))) stop(tag, ": a free estimate or SE is not finite")   # [l]
  gap <- pt_rho_gap(fit, length(s[[2]]))
  cat(sprintf("%-4s converged  df %g  npar %g  N %g  admissible %d  implied-rho gap %.1e (diagnostic)  warnings %d\n",
              tag, fm[["df"]], fm[["npar"]], fm[["ntotal"]], adm, gap, length(r$warnings)))
  if (length(r$warnings)) cat(sprintf("     lavaan said: %s\n", paste(r$warnings, collapse = " | ")))
  lav_pars[[tag]] <- data.frame(cell = tag, label = pe$label, lhs = pe$lhs, op = pe$op, rhs = pe$rhs,
    free = pe$free, est = f17(pe$est), se = f17(pe$se), z = f17(pe$z), pvalue = f17(pe$pvalue))
  # scaled-shifted components, as 20_ lavaan_t3.csv (+ N, npar, df.scaled, pvalue.scaled)
  q <- c(N = fm[["ntotal"]], npar = fm[["npar"]], T = fit@test$standard$stat, df = fm[["df"]],
         trM = NA_real_, trM2 = NA_real_, a = NA_real_, b = NA_real_, T3 = NA_real_,
         df_scaled = fm[["df.scaled"]], pvalue_scaled = fm[["pvalue.scaled"]])
  if (fm[["df"]] > 0) {
    ss <- fit@test$scaled.shifted
    stopifnot(!is.null(ss), ss$df == fit@test$standard$df)
    tr <- trace_noU(lavTech(fit, "gamma")[[1]], lavTech(fit, "delta")[[1]])
    a <- 1 / ss$scaling.factor; b <- ss$shift.parameter; Tr <- fit@test$standard$stat
    g <- c(trM = abs(tr[["trM"]] / ss$trace.UGamma - 1), trM2 = abs(tr[["trM2"]] / ss$trace.UGamma2 - 1),
           a = abs(sqrt(ss$df / tr[["trM2"]]) / a - 1),
           b = abs(ss$df - sqrt(ss$df / tr[["trM2"]]) * tr[["trM"]] - b),
           T3 = abs((a * Tr + b) / ss$stat - 1))
    if (any(g > TOL_T3))                                                                     # [l]
      stop(tag, ": lavaan's scaled.shifted is not the @sec-gate5-traces expansion: ",
           paste(sprintf("%s %.2e", names(g), g), collapse = ", "))
    q[c("trM", "trM2", "a", "b", "T3")] <- c(ss$trace.UGamma, ss$trace.UGamma2, a, b, ss$stat)
  }
  lav_fit[[tag]] <- data.frame(cell = tag, quantity = names(q), value = f17(q))
  lav_fit[[tag]]$value[is.na(q)] <- ""
  lav_cells[[tag]] <- data.frame(cell = tag, role = "target", data = DNAME[[s[[1]]]],
    items = sprintf("y%d-y%d", min(s[[2]]), max(s[[2]])), model = s[[3]], std_lv = as.integer(s[[4]]),
    attempted = 1L, fit_object = 1L, converged = 1L, df = fm[["df"]], N = fm[["ntotal"]], npar = fm[["npar"]],
    admissible = as.integer(adm), n_warnings = length(r$warnings), n_messages = length(r$messages),
    ses_finite = 1L, lavaan_version = LAVAAN_VER)
}

# --- expected-refusal cells: OUTCOME RECORDS ONLY -------------------------------
# No estimate of P1 or P9 is stored in any variable that is written, in any file.
outcome_lines <- character(0)
oc <- function(...) outcome_lines <<- c(outcome_lines, sprintf(...))
indent <- function(x) gsub("\n", "\n    ", x, fixed = TRUE)
record_outcome <- function(tag, r, model, data_name, items, opts_txt) {
  fit <- r$value; has_fit <- !is.null(fit)
  conv <- has_fit && isTRUE(tryCatch(lavInspect(fit, "converged"), error = function(e) FALSE))
  df <- if (has_fit) tryCatch(unname(fitMeasures(fit, "df")), error = function(e) NA_real_) else NA_real_
  fin <- if (conv) {
    pe <- tryCatch(lavaan::parameterEstimates(fit, ci = FALSE), error = function(e) NULL)
    pt <- lavaan::parTable(fit)
    if (is.null(pe)) NA else all(is.finite(pe$se[match(paste0(pt$lhs, pt$op, pt$rhs)[pt$free > 0],
                                                       paste0(pe$lhs, pe$op, pe$rhs))]))
  } else NA
  oc("cell: %s", tag); oc("data: %s, columns %s", data_name, items); oc("model: %s", model)
  oc("options: %s", opts_txt)
  oc("fit_object: %s", if (has_fit) "yes" else "no (lavaan raised an error)")
  oc("converged: %s", if (conv) "yes" else "no")
  oc("df: %s", if (is.na(df)) "not available" else format(df))
  oc("ses_finite: %s", if (is.na(fin)) "not reachable" else if (fin) "yes" else "no")
  oc("n_warnings: %d", length(r$warnings))
  for (i in seq_along(r$warnings)) oc("warning[%d]: %s", i, indent(r$warnings[i]))
  oc("n_messages: %d", length(r$messages))
  for (i in seq_along(r$messages)) oc("message[%d]: %s", i, indent(r$messages[i]))
  oc("error: %s", if (is.na(r$error)) "none" else indent(r$error))
  list(has_fit = has_fit, conv = conv, df = df, fin = fin)
}

# P1: case_E y1-y3, one factor, rescov y2 y1, df -1; the count check refuses it in dwlsmv
r1 <- capture_all(fit_cell("f =~ y1 + y2 + y3; y2 ~~ y1", DATA$E[, 1:3], TRUE))
o1 <- record_outcome("P1", r1, "f =~ y1 + y2 + y3; y2 ~~ y1", "case_E", "y1-y3", paste(LAVAAN_CALL, "with std.lv = TRUE"))
oc("note: expected-refusal cell (dwlsmv refuses at the count check, df -1). No estimate is a comparison target.")
oc("")

# P9: EXACTLY the preregistered call, nothing else (prereg-p9.md section 5)
P9_MODEL <- "f =~ y1 + y2 + y3 + y4\ny1 ~~ y2\ny3 ~~ y4"
r9 <- capture_all(lavaan::sem(P9_MODEL, data = DATA$P9, ordered = names(DATA$P9),
                              estimator = "WLSMV", parameterization = "delta", std.lv = TRUE))
o9 <- record_outcome("P9", r9, gsub("\n", "; ", P9_MODEL, fixed = TRUE), "rescov_p9", "y1-y4",
  'sem(model, data, ordered = <all four>, estimator = "WLSMV", parameterization = "delta", std.lv = TRUE); no other option')
# parameterization check (owner's condition, prereg-p9.md section 5): before the class is read
pc <- "not reachable (no fit object)"; rc_gap <- NA_real_; rho_ok <- NA
if (o9$has_fit) {
  pt9 <- lavaan::parTable(r9$value)
  g1 <- pt9[pt9$op == "~~" & pt9$lhs == "y1" & pt9$rhs == "y2", ]
  g2 <- pt9[pt9$op == "~~" & pt9$lhs == "y3" & pt9$rhs == "y4", ]
  gf <- pt9[pt9$op == "~~" & pt9$lhs == "f"  & pt9$rhs == "f", ]
  obs_off <- pt9[pt9$op == "~~" & pt9$lhs %in% sprintf("y%d", 1:4) & pt9$rhs %in% sprintf("y%d", 1:4) &
                 pt9$lhs != pt9$rhs & pt9$free > 0, ]
  ok <- nrow(g1) == 1 && g1$free > 0 && nrow(g2) == 1 && g2$free > 0 &&
        nrow(obs_off) == 2 && nrow(gf) == 1 && gf$free == 0 && gf$est == 1 &&
        identical(lavInspect(r9$value, "options")$parameterization, "delta")
  pc <- if (isTRUE(ok)) "pass (y1~~y2 and y3~~y4 free off-diagonal Theta entries; psi_ff = 1 fixed; parameterization delta)"
        else "FAIL (see the parameter table; lavaan's model is not the one the preregistration describes)"
}
oc("parameterization_check: %s", pc)
if (o9$conv) {                                       # rho check, only where lavaan returned estimates
  rc_gap <- pt_rho_gap(r9$value, 4)
  rho_ok <- rc_gap <= 1e-12
  oc("rho_check: max |implied rho - (lambda_j psi lambda_k + theta_jk)| = %.3e; criterion <= 1e-12: %s",
     rc_gap, if (rho_ok) "pass" else "FAIL")
} else oc("rho_check: not reachable (no estimates)")
lclass <- (if (!o9$has_fit) "L4 (refuses or errors)"
          else if (!o9$conv) "L3 (does not converge)"
          else if (isTRUE(o9$df == 0) && length(r9$warnings) == 0) "L1 (converges, df 0, no warning)"
          else if (isTRUE(o9$df == 0)) "L2 (converges, df 0, a warning; its text is above)"
          else sprintf("unclassified (converged with df %s, not 0)", format(o9$df)))
checks_failed <- (o9$has_fit && !grepl("^pass", pc)) || (o9$conv && !isTRUE(rho_ok))
oc("lclass: %s%s", lclass,
   if (checks_failed) " -- ABOUT A DIFFERENT PARAMETERIZATION (a check above failed); not compared" else "")
oc("note: expected-refusal cell. No estimate is a comparison target and none is recorded here.")
cat(paste(outcome_lines, collapse = "\n"), "\n")
for (tg in c("P1", "P9")) {
  o <- if (tg == "P1") o1 else o9; r <- if (tg == "P1") r1 else r9
  lav_cells[[tg]] <- data.frame(cell = tg, role = "outcome record only",
    data = if (tg == "P1") "case_E" else "rescov_p9", items = if (tg == "P1") "y1-y3" else "y1-y4",
    model = if (tg == "P1") "f =~ y1 + y2 + y3; y2 ~~ y1" else gsub("\n", "; ", P9_MODEL, fixed = TRUE),
    std_lv = 1L, attempted = 1L, fit_object = as.integer(o$has_fit), converged = as.integer(o$conv),
    df = o$df, N = if (tg == "P1") nrow(dE) else nrow(d9), npar = NA_integer_, admissible = NA_integer_,
    n_warnings = length(r$warnings), n_messages = length(r$messages),
    ses_finite = if (is.na(o$fin)) NA_integer_ else as.integer(o$fin), lavaan_version = LAVAAN_VER)
}

# =============================================================================
# 4. WRITE (everything above has passed; nothing was written before this point)
# =============================================================================
files <- c(
  file.path(OUT_DATA, "rescov_p9.csv"),               file.path(OUT_DATA, "rescov_long.csv"),
  file.path(OUT_EXP,  "lavaan_rescov_cells.csv"),     file.path(OUT_EXP,  "lavaan_rescov_parameters.csv"),
  file.path(OUT_EXP,  "lavaan_rescov_fit.csv"),       file.path(OUT_EXP,  "lavaan_rescov_outcomes.txt"),
  file.path(OUT_EXP,  "rescov_tier1_theta.csv"),      file.path(OUT_EXP,  "rescov_tier1_sigma.csv"),
  file.path(OUT_EXP,  "rescov_tier1_delta.csv"))
bind <- function(l) { x <- do.call(rbind, l); rownames(x) <- NULL; x }
write_csv_lf(d9, files[1]); write_csv_lf(dL, files[2])
write_csv_lf(bind(lav_cells), files[3], na = "")
write_csv_lf(bind(lav_pars),  files[4], na = "")
write_csv_lf(bind(lav_fit),   files[5], na = "")
write_lines_lf(outcome_lines, files[6])
write_csv_lf(bind(t1_theta), files[7], na = "")
write_csv_lf(bind(t1_sig),   files[8], na = "")
write_csv_lf(bind(t1_del),   files[9], na = "")

dmd5 <- tools::md5sum(CASE_E)
write_manifest(MAN, files,
  seeds = c(sprintf("rescov_p9: %d (RNGkind Mersenne-Twister, Inversion, Rejection; set.seed immediately before the draw)", seed_p9),
            sprintf("rescov_long: %d (same RNGkind; chosen before measuring, owner 2026-11-23)", seed_long),
            if (SMOKE) "SMOKE RUN: not a fixture, seeds are not the preregistered ones" else "real run"),
  extra = list(packages = c(
    paste("lavaan", LAVAAN_VER, "(the default library; asserted == 0.7.2 at run time)"),
    "generator: fixtures/generate/gen_rescov.R",
    paste("lavaan options, cells P2-P8:", LAVAAN_CALL),
    "P5 uses std.lv = FALSE (marker metric); P3 P4 P5 P6 factor covariance written f2 ~~ f1; P7a P8 structure f2 ~ f1",
    "P9 lavaan call exactly as prereg-p9.md section 5: WLSMV, delta, ordered all four, std.lv TRUE, no other option",
    "P1 and P9: outcome record only (lavaan_rescov_outcomes.txt); no estimate of either is a comparison target",
    paste0("data md5 (committed input): ", sprintf("%s %s", basename(names(dmd5)), dmd5)),
    "tier 1 (P4 P6 P8): sigma closed form, Delta complex step h = 1e-30 at the stated theta in rescov_tier1_theta.csv; Delta cs vs central difference printed, not asserted",
    "stop-the-line checks: unit diagonal, PD, Theta_jj > 0, threshold block identity, rescov columns unit vectors (1e-14); P2-P8 converged, df as by hand, estimates and SEs finite, scaled-shifted traces rebuilt 1e-12 relative where df > 0",
    "P9 population: theta12 = theta34 = 0.2 ADDED to lambda_j lambda_k (correlation 0.62), the checked population; erratum to the recipe line, prereg-p9.md section 6",
    R.version.string)))

cat(sprintf("\n%d rescov fixture files written under %s; %s written.%s\n", length(files),
            if (is.na(root)) "fixtures/" else normalizePath(root, winslash = "/"), MAN,
            if (SMOKE) "  SMOKE RUN: nothing was written to fixtures/." else ""))
