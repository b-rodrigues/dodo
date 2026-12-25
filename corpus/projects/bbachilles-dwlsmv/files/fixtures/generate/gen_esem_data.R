# ---------------------------------------------------------------------------
# Drafted by a read-only agent (release C, session 10, unit C4, 2026-12-04).
# Executed by the main session from the repository root 2026-12-04 (R 4.6.0):
# every stop-the-line check held; the data are byte-identical to the agent's
# scratch run; verify.R clean.
#
# dwlsmv fixture generation -- tier 1: data for single-block ordinal ESEM
# (release C, unit C4; spec Modules 11 and 12, docs/notes/esem-release-c/gate-b.md)
#
# An exploratory (geomin-rotated) block of m factors inside a structural model
# with CFA factors outside the block. Six cases; all constants (loadings, paths,
# covariances, rescovs, thresholds, seed, N) were CHOSEN BY THE MAIN SESSION
# BEFORE ANY DATA WERE GENERATED and are copied here, not tuned:
#
#   i    m = 2, block y1-y6 (F1: y1-y3, F2: y4-y6, y3 also loads .3 on F2);
#        G on y7-y9; G ~ F1 (.4) + F2 (.3).                          4 categories
#   ii   m = 3, block y1-y9 (case F of 91_: y3 on F2 .3, y6 on F3 .3);
#        G1 on y10-y12, G2 on y13-y15;
#        G1 ~ F1 .4 + F2 .3 + F3 .2;  G2 ~ F1 .2 + F2 .1 + F3 .3 + G1 .4.
#                                                                    4 categories
#   iii  block as i; G exogenous on y7-y9, no paths;
#        cov(F1,G) = .4, cov(F2,G) = .2, var(G) = 1.                4 categories
#   iv   case i's population, every item BINARY.                    2 categories
#   sh   case i plus a SHARED item: y4 (a block item) also loads .3 on G.
#                                                                    4 categories
#   rc   case iii plus residual covariances: block-block theta(y2,y5) = .2
#        (items on different block factors, which avoids the ES4.4(c) isolated
#        triad) and block-outside theta(y3,y8) = .15.                4 categories
#
# Parameterization. Delta, as 91_/10_: eta is simulated with the model-implied
# latent covariance Phi_eta = (I-B)^-1 Psi (I-B)^-T, y* = Lambda eta + e, e with
# covariance Theta whose diagonal is 1 - communality (so var(y*) = 1) and whose
# off-diagonal is the declared rescovs; y* is cut at population thresholds. Block
# factors have unit variance and correlation .3. An outside factor's PSI is the
# DISTURBANCE variance for an endogenous factor (1), the variance for an
# exogenous one (1); an endogenous factor's total variance is derived, never set.
#
# STOP-THE-LINE checks, all before anything is written (stopifnot / stop):
#   Sigma* positive definite, unit diagonal to 1e-14; every communality < 1;
#   Phi_eta and Theta positive definite; every category observed in every item;
#   CLASS MEMBERSHIP BY CONSTRUCTION: closed_class() (fixtures/generate/esem_common.R) is written independently of
#   the simulation and takes only the DECLARED free pattern (the pattern the
#   fitted model will have: every block item loads on every block factor, the
#   population zeros are values, not pattern). It asserts ES2's rule (gate-b.md,
#   "Closure is a theorem"): per outside factor, paths from ALL block factors or
#   none; covariances with ALL block factors or none; not both (case (e), refused);
#   per block item, loads on all block factors; no outside item loads on a block
#   factor; no path into a block factor (block exogenous); no block parameter
#   fixed at a nonzero value; no equality constraint. The declared pattern is then
#   tied to the population matrices (every nonzero population entry is declared,
#   every declared path/covariance/rescov is nonzero). closed_class() is first run
#   against seven deliberately open patterns, each of which must be refused.
#   Reported, never asserted: |P| (block items not shared and in no rescov) and
#   whether |P| >= 2m+1 (Anderson-Rubin's block-level sufficient condition).
#
#   Tolerances chosen in drafting, before any run of the final file: unit diagonal of Sigma*
#   1e-14 (fixed by the main session), block Phi equals its stated pattern to 1e-15.
#
#   fixtures/data/esem_i.csv ... esem_rc.csv   raw ordinal data, integer-valued
#   fixtures/MANIFEST_esem_data.json           seeds and population values
#
# Run from the repository root:  Rscript fixtures/generate/gen_esem_data.R
# ---------------------------------------------------------------------------
#
# SPDX-License-Identifier: GPL-3.0-or-later
# SPDX-FileCopyrightText: 2026 Erik Ruzek

source(file.path("fixtures", "generate", "00_common.R"))

SEED <- 20261204
N    <- 5000
MAN  <- file.path("fixtures", "MANIFEST_esem_data.json")

PI4 <- c(0.15, 0.35, 0.30, 0.20)   # as 10_, 91_
PI2 <- c(0.30, 0.70)
thr_of <- function(pmf) qnorm(cumsum(pmf)[-length(pmf)])

# Case names are several characters long; utf8ToInt() is then a vector, so the
# per-case seed offset is its SUM (i 105, ii 210, iii 315, iv 223, sh 219, rc 213:
# distinct). Single-character names (91_) reduce to utf8ToInt(nm).
case_seed <- function(nm) SEED + sum(utf8ToInt(nm))
source(file.path("fixtures", "generate", "esem_common.R"))
case_sums_distinct(c("i", "ii", "iii", "iv", "sh", "rc"))


# --- class membership: the independent ES2 rule lives in esem_common.R ----------
esem_selftest_closed_class()      # refuses seven open patterns, accepts the closed one

# --- population builders ------------------------------------------------------
# entries: list of c(item, factor_index, value); factors are indexed block first
mk_lambda <- function(p, q, entries) {
  L <- matrix(0, p, q)
  for (e in entries) L[e[1], e[2]] <- e[3]
  L
}
prim <- c(0.7, 0.7, 0.6)
blk_entries <- function(m, base_item = 0) {   # primary loadings, factor k on items 3(k-1)+1:3
  unlist(lapply(seq_len(m), function(k)
    lapply(1:3, function(r) c(base_item + 3 * (k - 1) + r, k, prim[r]))), recursive = FALSE)
}
out_entries <- function(items, fac) lapply(items, function(i) c(i, fac, 0.6))

fmt_pair <- function(x) paste(x, collapse = " ")
decl_block_loads <- function(items, m) as.vector(outer(sprintf("y%d", items), sprintf("F%d", seq_len(m)),
                                                       function(i, f) paste0(i, "<-", f)))

# a case is: p, m, outside names, Lambda (p x q), B (q x q, to x from), Psi (q x q),
# Theta off-diagonals, thresholds, and the DECLARED pattern.
make_case <- function(nm, m, outside, p, block_items, Lam, B, Psi, rescov, npi, pat) {
  q <- m + length(outside)
  fnames <- c(sprintf("F%d", seq_len(m)), outside)
  stopifnot(dim(Lam) == c(p, q), dim(B) == c(q, q), dim(Psi) == c(q, q), isSymmetric(Psi))
  # (1) declared pattern is a closed pattern
  closed_class(pat)
  # (2) the declared pattern is tied to the population matrices, independently
  dl <- paste0("y", row(Lam)[Lam != 0], "<-", fnames[col(Lam)[Lam != 0]])
  stopifnot(all(dl %in% pat$loads))
  inb <- Lam[, seq_len(m), drop = FALSE][setdiff(seq_len(p), block_items), , drop = FALSE]
  stopifnot(all(inb == 0))                                           # outside items: no block loading
  nzB <- which(B != 0, arr.ind = TRUE)
  dp <- if (nrow(nzB)) paste0(fnames[nzB[, 1]], "<-", fnames[nzB[, 2]]) else character(0)
  stopifnot(setequal(dp, pat$paths))
  Pb <- Psi[seq_len(m), m + seq_along(outside), drop = FALSE]
  dc <- character(0)
  for (g in seq_along(outside)) for (k in seq_len(m))
    if (Pb[k, g] != 0) dc <- c(dc, paste0(fnames[k], "~~", outside[g]))
  stopifnot(setequal(dc, pat$covs))
  rs <- vapply(rescov, function(r) sprintf("y%d~~y%d", r[1], r[2]), "")
  stopifnot(setequal(rs, pat$rescovs))
  stopifnot(max(abs(Psi[seq_len(m), seq_len(m)] - (0.3 + 0.7 * diag(m)))) < 1e-15,   # block: unit variance, r = .3
            all(B[seq_len(m), ] == 0),                                    # block exogenous
            all(diag(Psi)[m + seq_along(outside)] == 1))                  # outside psi = 1
  # (3) population implied matrices
  IB  <- solve(diag(q) - B)
  Phi <- IB %*% Psi %*% t(IB)
  Phi <- (Phi + t(Phi)) / 2
  stopifnot(min(eigen(Phi, symmetric = TRUE, only.values = TRUE)$values) > 0,
            min(eigen(Psi, symmetric = TRUE, only.values = TRUE)$values) > 0)
  comm <- diag(Lam %*% Phi %*% t(Lam))
  stopifnot(all(comm < 1))
  Theta <- diag(1 - comm, p, p)
  for (r in rescov) Theta[r[1], r[2]] <- Theta[r[2], r[1]] <- r[3]
  stopifnot(min(eigen(Theta, symmetric = TRUE, only.values = TRUE)$values) > 0)
  Sigma <- Lam %*% Phi %*% t(Lam) + Theta
  stopifnot(min(eigen(Sigma, symmetric = TRUE, only.values = TRUE)$values) > 0,
            max(abs(diag(Sigma) - 1)) < 1e-14)
  thr <- rep(list(thr_of(npi)), p)
  # (4) simulate
  set.seed(case_seed(nm))
  eta   <- matrix(rnorm(N * q), N, q) %*% chol(Phi)
  e     <- matrix(rnorm(N * p), N, p) %*% chol(Theta)
  ystar <- eta %*% t(Lam) + e
  Y <- vapply(seq_len(p), function(j) findInterval(ystar[, j], thr[[j]]), integer(N))
  colnames(Y) <- sprintf("y%d", seq_len(p))
  stopifnot(all(vapply(seq_len(p), function(j)
    length(unique(Y[, j])) == length(thr[[j]]) + 1, logical(1))))
  # (5) reported only: block-level Anderson-Rubin sufficient condition
  shared <- unique(row(Lam)[Lam[, m + seq_along(outside), drop = FALSE] != 0])
  shared <- intersect(shared, block_items)
  inres  <- unique(unlist(lapply(rescov, function(r) r[1:2])))
  Pset   <- setdiff(block_items, c(shared, inres))
  cat(sprintf(paste0("case %-3s p=%2d m=%d N=%d max comm %.3f, smallest category count %d, ",
                     "|P|=%d (2m+1=%d, AR block condition %s), shared %s, rescov items %s\n"),
              nm, p, m, N, max(comm),
              min(vapply(seq_len(p), function(j) min(tabulate(Y[, j] + 1)), integer(1))),
              length(Pset), 2 * m + 1, if (length(Pset) >= 2 * m + 1) "met" else "NOT met",
              if (length(shared)) paste(shared, collapse = ",") else "none",
              if (length(inres)) paste(inres, collapse = ",") else "none"))
  list(Y = Y, Lam = Lam, B = B, Psi = Psi, Phi = Phi, Theta = Theta, thr = thr[[1]],
       npi = npi, nP = length(Pset), m = m, p = p, q = q, ar = length(Pset) >= 2 * m + 1)
}

# --- the six cases ------------------------------------------------------------
# Case i
lam_i <- mk_lambda(9, 3, c(blk_entries(2), list(c(3, 2, 0.3)), out_entries(7:9, 3)))
B_i   <- matrix(0, 3, 3); B_i[3, 1:2] <- c(0.4, 0.3)
Psi_i <- diag(3); Psi_i[1, 2] <- Psi_i[2, 1] <- 0.3
pat_i <- list(m = 2, block_items = 1:6, outside = "G",
              loads = c(decl_block_loads(1:6, 2), sprintf("y%d<-G", 7:9)),
              paths = c("G<-F1", "G<-F2"), covs = character(0), rescovs = character(0),
              fixed_nonzero = character(0), equalities = character(0))
C_i <- make_case("i", 2, "G", 9, 1:6, lam_i, B_i, Psi_i, list(), PI4, pat_i)

# Case ii
lam_ii <- mk_lambda(15, 5, c(blk_entries(3), list(c(3, 2, 0.3), c(6, 3, 0.3)),
                             out_entries(10:12, 4), out_entries(13:15, 5)))
B_ii <- matrix(0, 5, 5)
B_ii[4, 1:3] <- c(0.4, 0.3, 0.2)
B_ii[5, c(1:3, 4)] <- c(0.2, 0.1, 0.3, 0.4)
Psi_ii <- diag(5); Psi_ii[1:3, 1:3] <- 0.3 + 0.7 * diag(3)
pat_ii <- list(m = 3, block_items = 1:9, outside = c("G1", "G2"),
               loads = c(decl_block_loads(1:9, 3), sprintf("y%d<-G1", 10:12), sprintf("y%d<-G2", 13:15)),
               paths = c("G1<-F1", "G1<-F2", "G1<-F3", "G2<-F1", "G2<-F2", "G2<-F3", "G2<-G1"),
               covs = character(0), rescovs = character(0),
               fixed_nonzero = character(0), equalities = character(0))
C_ii <- make_case("ii", 3, c("G1", "G2"), 15, 1:9, lam_ii, B_ii, Psi_ii, list(), PI4, pat_ii)

# Case iii
B_iii <- matrix(0, 3, 3)
Psi_iii <- diag(3); Psi_iii[1, 2] <- Psi_iii[2, 1] <- 0.3
Psi_iii[1, 3] <- Psi_iii[3, 1] <- 0.4; Psi_iii[2, 3] <- Psi_iii[3, 2] <- 0.2
pat_iii <- list(m = 2, block_items = 1:6, outside = "G",
                loads = c(decl_block_loads(1:6, 2), sprintf("y%d<-G", 7:9)),
                paths = character(0), covs = c("F1~~G", "F2~~G"), rescovs = character(0),
                fixed_nonzero = character(0), equalities = character(0))
C_iii <- make_case("iii", 2, "G", 9, 1:6, lam_i, B_iii, Psi_iii, list(), PI4, pat_iii)

# Case iv: case i's population, binary
C_iv <- make_case("iv", 2, "G", 9, 1:6, lam_i, B_i, Psi_i, list(), PI2, pat_i)

# Case sh: case i plus y4 on G
lam_sh <- lam_i; lam_sh[4, 3] <- 0.3
pat_sh <- pat_i; pat_sh$loads <- c(pat_i$loads, "y4<-G")
C_sh <- make_case("sh", 2, "G", 9, 1:6, lam_sh, B_i, Psi_i, list(), PI4, pat_sh)

# Case rc: case iii plus theta(y2,y5) = .2 and theta(y3,y8) = .15
pat_rc <- pat_iii; pat_rc$rescovs <- c("y2~~y5", "y3~~y8")
C_rc <- make_case("rc", 2, "G", 9, 1:6, lam_i, B_iii, Psi_iii,
                  list(c(2, 5, 0.2), c(3, 8, 0.15)), PI4, pat_rc)

CS <- list(i = C_i, ii = C_ii, iii = C_iii, iv = C_iv, sh = C_sh, rc = C_rc)

files <- character(0)
for (nm in names(CS)) {
  f <- file.path("fixtures", "data", sprintf("esem_%s.csv", nm))
  write_csv_lf(CS[[nm]]$Y, f)
  files <- c(files, f)
}

vec <- function(M) paste(format(as.vector(M)), collapse = " ")
desc <- unlist(lapply(names(CS), function(nm) {
  x <- CS[[nm]]
  c(sprintf("case %s: p %d, m %d, q %d (block factors F1..F%d first, then outside factors), %d categories",
            nm, x$p, x$m, x$q, x$m, length(x$thr) + 1),
    sprintf("case %s thresholds (all items): %s", nm, vec(round(x$thr, 6))),
    sprintf("case %s Lambda (column-major %dx%d): %s", nm, x$p, x$q, vec(x$Lam)),
    sprintf("case %s B (to x from, column-major %dx%d): %s", nm, x$q, x$q, vec(x$B)),
    sprintf("case %s Psi (column-major %dx%d; outside diagonal = disturbance variance if endogenous): %s", nm, x$q, x$q, vec(x$Psi)),
    sprintf("case %s Phi_eta = (I-B)^-1 Psi (I-B)^-T (column-major %dx%d): %s", nm, x$q, x$q, vec(x$Phi)),
    sprintf("case %s Theta (column-major %dx%d): %s", nm, x$p, x$p, vec(x$Theta)),
    sprintf("case %s |P| %d, AR block-level condition |P| >= 2m+1 (%d): %s (reported only)",
            nm, x$nP, 2 * x$m + 1, if (x$ar) "met" else "not met"))
}))
write_manifest(MAN, files,
  seeds = as.list(setNames(vapply(names(CS), case_seed, numeric(1)), names(CS))),
  extra = list(packages = c(
    "none (base R only)",
    paste("N", N),
    "seed per case = 20261204 + sum(utf8ToInt(case name)); constants chosen by the main session before any data were generated",
    "class membership asserted by closed_class() (ES2 rule, gate-b.md) on the declared fitted pattern; self-tested against seven open patterns",
    paste("helper md5 fixtures/generate/esem_common.R", unname(tools::md5sum(file.path("fixtures", "generate", "esem_common.R")))),
    desc)))

cat(length(files), "data files and", MAN, "written.\n")
