*! Module 7: dwlsmv_admissible() rows 4 and 7 with residual covariances (ptype 10), the row 7
*! note of dwlsmv_admissadvice(), and D7's trigger over every row.
*!
*! Executed under StataMP 18 on 2026-11-24: checks 1-8, 0 failures, first run, no edits. Mutants
*! run 2026-11-24 in a scratch copy, all killed: R without theta_jk (14 failures), Theta without
*! theta_jk (18), row 7 evaluated with no ptype 10 row (2), row 7 initialised to flag 0 (2), theta_jk
*! read from par.value (5), row 7 flag w > 0 (13), the row 7 note keyed on row 4 (3), the trigger over
*! rows 1-6 only (3), the note skipped on a 7-row A (3). Not asserted, by design: the row 7 flag at an
*! exact zero eigenvalue (w < 0 against w <= 0; check 3).
*!
*! WHAT THIS FILE IS FOR. Derivation @sec-rc-admiss RC6 (Theta PSD and Sigma* PD are separate
*! conditions; examples A and B) and spec Section 5, D1 (c). dwlsmv_admissible() returns 7 x 4:
*! row 4 is on Sigma* = R_y* with each ptype 10 row's theta_jk added to its pair, row 7 is on
*! Theta = diag(1 - diag(Lambda Phi Lambda')) plus theta_jk, and is (., ., 0, 0) when the table
*! has no ptype 10 row. Every expected value below is hard-coded from the derivation's own
*! arithmetic, from a direct symeigenvalues() of a matrix literal typed in this file, or from base
*! R (eigen) run once offline on the same numbers; none is produced by calling the code under test.
*! Tables for checks 1-5 are built by hand (tar_build) rather than by dwls_identify(): example A
*! with a free rescov and a fixed loading has 3 free values against 3 correlation rows plus the
*! rescov, which the rank check would refuse, and examples B and the singular (I - B) are not
*! identified models at all.
*!
*!   1   Example A: one factor, lambda 0.7 x 3, psi = 1 fixed, rescov (2,1) = -0.55, fixed and
*!       then free. Row 7 flags 1, value -0.04 (1e-14: eigenvalues of Theta are 0.51 +/- 0.55 and
*!       0.51); row 4 flags 0, value the smallest eigenvalue of the hand-typed Sigma* (unit
*!       diagonal, 0.49 off it, (2,1) = 0.49 - 0.55) at 1e-14 and the R figure 0.27638627464560717
*!       at 1e-13; row 1 flags 0, value 0.51 (1e-15).
*!   2   Sigma* carries theta_jk: the same model at rescov (2,1) = +0.6, so rho_12 = 1.09. Row 4
*!       flags 1 at -0.09 (the hand-typed Sigma*'s own smallest eigenvalue, 1e-14, and R's, 1e-13);
*!       row 7 flags 1 at 0.51 - 0.6 = -0.09 (1e-14). A Sigma* that drops theta_jk is the identity
*!       plus 0.49 off the diagonal, positive definite, so it fails here.
*!   3   Example B, the singular edge: psi = 0, rescov (2,1) = 1. Rows 7 and 4 VALUES within 1e-12
*!       of 0 (the rounding level of a zero eigenvalue, as the derivation's rc_check uses). The
*!       flags are NOT asserted: at an exact boundary they depend on which side of 0 the rounding
*!       falls (row 4 flags w <= 0, row 7 flags w < 0), and the derivation says only "PSD, not PD".
*!   4   No ptype 10 row: row 7 is exactly (., ., 0, 0) and rows 1-6 are the hand-computed values
*!       of the plain one-factor model. A ptype 10 row FIXED at 0: rows 1-6 bitwise equal to the
*!       plain model's, row 7 evaluated (flag 0, value min Theta_jj = 0.51, 1e-14).
*!   5   Singular (I - B) with a fixed ptype 10 row (beta(2,1) = beta(1,2) = 1, as test_fit.do
*!       12e): row 5 flags 1, rows 1-4 flags missing, row 7 flag and value missing, and the note
*!       carries no row 7 text.
*!   6   The committed tier-1 rescov cells P4, P6 and P8 (rescov_tier1_theta.csv and _sigma.csv,
*!       read as test_model_rescov.do reads them) at each cell's stated theta. Row 7 flags 0 with
*!       the value R computed from the fixture theta (1e-9: the figures were printed to ten
*!       digits); row 4 flags 0, equals R's figure to 1e-9 and the smallest eigenvalue of the
*!       correlation matrix rebuilt from the FIXTURE'S SIGMA (polychoric block, by label) to 1e-11.
*!       1e-11: each sigma entry matches the code to 1e-12 (the budget of test_model_rescov.do
*!       check 1), the 15 off-diagonal pairs enter twice, so the Frobenius norm of the difference is
*!       at most sqrt(30) x 1e-12 = 5.5e-12 and by Weyl bounds each eigenvalue; the rest is
*!       eigensolver rounding, near 1e-15.
*!   7   dwlsmv_admissadvice() on check 1's A: the row 7 text with "smallest eigenvalue -0.0400"
*!       is present; the row 4 text ("implied correlations among the items"), any "positive
*!       definite" and the "scale factor" text are absent; no literal backslash-n. An all-pass A
*!       gives "". The singular case of check 5 shows no row 7 text.
*!   8   D7's trigger, dwlsmv_m11_rectrigger() with a converged fit, check 1's A and an empty Bd
*!       (0 x 0, as test_bread_missing.do check 3 uses a not-evaluated Bd): "was not admissible".
*!       Row 7 set to missing: "". Row 7 alone at flag 1, every other flag 0: "was not
*!       admissible". Not converged as well: "did not converge and was not admissible".
*!
*! No tolerance here is new, none was loosened, and none was chosen after seeing output. The two
*! figures from R (check 6 and the R values of checks 1 and 2) were computed before this file was
*! drafted, from the fixture's own numbers, and are stated as such.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

local srcs : dir "src/mata" files "*.mata"
local srcs : list clean srcs
local types dwlsmv_types.mata
local srcs : list srcs - types
local load src/mata/dwlsmv_types.mata
foreach f of local srcs {
    local load `load' src/mata/`f'
}
foreach f of local load {
    capture noisily do "`f'"
    if _rc {
        display as error "test_admissible_rescov: `f' failed to load"
        exit 9
    }
}

* ---- tier 1: the stated theta table of each cell, and its sigma ------------------------
import delimited using "fixtures/expected/rescov_tier1_theta.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TH_C  = st_sdata(., "cell")
mata: TH_PT = strtoreal(st_sdata(., "ptype"))
mata: TH_N  = st_sdata(., "name")
mata: TH_RW = strtoreal(st_sdata(., "row"))
mata: TH_CL = strtoreal(st_sdata(., "col"))
mata: TH_FR = strtoreal(st_sdata(., "free"))
mata: TH_ID = strtoreal(st_sdata(., "idx"))
mata: TH_VL = strtoreal(st_sdata(., "value"))

import delimited using "fixtures/expected/rescov_tier1_sigma.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: SG_C = st_sdata(., "cell")
mata: SG_L = st_sdata(., "label")
mata: SG_V = strtoreal(st_sdata(., "value"))

mata:

// One failure counted, and printed, when the condition is false.
real scalar tar_chk(real scalar ok, string scalar msg)
{
    if (!ok) {
        printf("{err}test_admissible_rescov: %s\n", msg)
        return(1)
    }
    return(0)
}

// x is not missing and within tol of want. Both operands of & are evaluated; neither has a side effect.
real scalar tar_near(real scalar x, real scalar want, real scalar tol)
{
    if (missing(x)) {
        return(0)
    }
    return(abs(x - want) <= tol)
}

// a and b agree, two missing values counting as agreeing.
real scalar tar_same(real scalar a, real scalar b)
{
    if (missing(a)) {
        return(missing(b))
    }
    if (missing(b)) {
        return(0)
    }
    return(a == b)
}

// Rows 1 to 6 of two admissibility results agree bitwise (a missing equals a missing).
real scalar tar_same6(real matrix A, real matrix B)
{
    real scalar i, j

    for (i = 1; i <= 6; i++) {
        for (j = 1; j <= 4; j++) {
            if (!tar_same(A[i, j], B[i, j])) {
                return(0)
            }
        }
    }
    return(1)
}

// One row of an admissibility result as the test expects it: flag, value (tol), i, j. A missing want
// means the entry must be missing.
real scalar tar_row(real matrix A, real scalar r, real rowvector want, real scalar tol,
                    string scalar lab)
{
    real scalar nf, ok

    nf = 0
    nf = nf + tar_chk(tar_same(A[r, 1], want[1]),
                      lab + ": row " + strofreal(r) + " flag is " + strofreal(A[r, 1]) + ", wanted " + strofreal(want[1]))
    if (missing(want[2])) {
        ok = missing(A[r, 2])
    }
    else {
        ok = tar_near(A[r, 2], want[2], tol)
    }
    nf = nf + tar_chk(ok,
                      lab + ": row " + strofreal(r) + " value is " + strofreal(A[r, 2], "%21.17g") + ", wanted " + strofreal(want[2], "%21.17g") + " within " + strofreal(tol))
    nf = nf + tar_chk(A[r, 3] == want[3] & A[r, 4] == want[4],
                      lab + ": row " + strofreal(r) + " (i, j) is (" + strofreal(A[r, 3]) + ", " + strofreal(A[r, 4]) + "), wanted (" + strofreal(want[3]) + ", " + strofreal(want[4]) + ")")
    return(nf)
}

// ---------------------------------------------------------------------------
// A parameter table built by hand, every row in canonical theta order (tau, lambda, psi, beta,
// rescov) with the groups all 1. Two thresholds per indicator (-0.5, 0.5) are FREE and make
// theta's first 2p entries; lambda, psi and beta are FIXED at the given values (lambda and beta
// rows only where nonzero; every psi diagonal is a row); the rescov rows (row, col, value) are fixed
// or free as stated, free ones at theta positions 2p + 1 and on, with START value 0 in the table so that a routine reading par.value instead of theta fails.
// ---------------------------------------------------------------------------
void tar_add(struct dwlsmv_parmap scalar par, string scalar nm, real scalar pt,
             real scalar r, real scalar c, real scalar fr, real scalar v, real scalar ix)
{
    par.nall  = par.nall + 1
    par.name  = par.name \ nm
    par.ptype = par.ptype \ pt
    par.row   = par.row \ r
    par.col   = par.col \ c
    par.free  = par.free \ fr
    par.value = par.value \ v
    par.fidx  = par.fidx \ ix
    par.grp   = par.grp \ 1
    if (fr == 1) {
        par.npar = par.npar + 1
    }
}

struct dwlsmv_parmap scalar tar_build(real matrix L, real matrix Ps, real matrix Bm,
                                      real matrix rc, real scalar rcfree,
                                      real colvector theta)
{
    struct dwlsmv_parmap scalar par
    real scalar p, nfac, i, j, c, t, k, ix

    p    = rows(L)
    nfac = cols(L)
    par.npar  = 0
    par.nall  = 0
    par.name  = J(0, 1, "")
    par.ptype = J(0, 1, .)
    par.row   = J(0, 1, .)
    par.col   = J(0, 1, .)
    par.free  = J(0, 1, .)
    par.value = J(0, 1, .)
    par.fidx  = J(0, 1, .)
    par.grp   = J(0, 1, .)
    theta     = J(0, 1, .)

    t = 0
    for (i = 1; i <= p; i++) {
        for (c = 1; c <= 2; c++) {
            t = t + 1
            tar_add(par, "tau", 4, i, c, 1, (c == 1 ? -0.5 : 0.5), t)
            theta = theta \ (c == 1 ? -0.5 : 0.5)
        }
    }
    for (i = 1; i <= p; i++) {
        for (j = 1; j <= nfac; j++) {
            if (L[i, j] != 0) {
                tar_add(par, "lambda", 1, i, j, 0, L[i, j], 0)
            }
        }
    }
    for (i = 1; i <= nfac; i++) {
        for (j = 1; j <= i; j++) {
            if (i == j) {
                tar_add(par, "psi", 2, i, j, 0, Ps[i, j], 0)
            }
            else if (Ps[i, j] != 0) {
                tar_add(par, "psi", 2, i, j, 0, Ps[i, j], 0)
            }
        }
    }
    for (i = 1; i <= nfac; i++) {
        for (j = 1; j <= nfac; j++) {
            if (Bm[i, j] != 0) {
                tar_add(par, "beta", 3, i, j, 0, Bm[i, j], 0)
            }
        }
    }
    for (k = 1; k <= rows(rc); k++) {
        if (rcfree == 1) {
            ix    = t + k
            theta = theta \ rc[k, 3]
        }
        else {
            ix = 0
        }
        tar_add(par, "rescov", 10, rc[k, 1], rc[k, 2], rcfree, (rcfree == 1 ? 0 : rc[k, 3]), ix)
    }
    return(par)
}

// One factor, three indicators: lambda 0.7 each, psi fixed at psipsi, rescov rows rc.
real matrix tar_one(real scalar psipsi, real matrix rc, real scalar rcfree)
{
    struct dwlsmv_parmap scalar par
    struct dwlsmv_statmap scalar map
    real colvector theta

    map = dwlsmv_statmap_build(J(3, 1, 3))
    par = tar_build(J(3, 1, 0.7), psipsi, J(1, 1, 0), rc, rcfree, theta)
    return(dwlsmv_admissible(theta, par, map))
}

// ---------------------------------------------------------------------------
// Checks 1 and 2: examples A and the +0.6 case.
// ---------------------------------------------------------------------------
real scalar tar_c1()
{
    real matrix A, S, Th
    real scalar nf, fr, m4, m7
    string scalar lab

    nf = 0
    // the hand-typed Sigma* of example A: unit diagonal, 0.49 off it, (2,1) = 0.49 - 0.55 = -0.06
    S  = (1, -0.06, 0.49 \ -0.06, 1, 0.49 \ 0.49, 0.49, 1)
    m4 = min(symeigenvalues(S))
    // the hand-typed Theta: 0.51 on the diagonal, -0.55 at (2,1)
    Th = (0.51, -0.55, 0 \ -0.55, 0.51, 0 \ 0, 0, 0.51)
    m7 = min(symeigenvalues(Th))
    nf = nf + tar_chk(abs(m7 + 0.04) <= 1e-14, "1: the hand-typed Theta does not have eigenvalue -0.04")
    nf = nf + tar_chk(abs(m4 - 0.27638627464560717) <= 1e-13, "1: the hand-typed Sigma* does not match R's smallest eigenvalue")
    for (fr = 0; fr <= 1; fr++) {
        lab = (fr == 0 ? "1 (rescov fixed)" : "1 (rescov free)")
        A   = tar_one(1, (2, 1, -0.55), fr)
        nf  = nf + tar_chk(rows(A) == 7 & cols(A) == 4, lab + ": dwlsmv_admissible() is not 7 x 4")
        if (rows(A) == 7 & cols(A) == 4) {
            nf = nf + tar_row(A, 7, (1, -0.04, 0, 0), 1e-14, lab)
            nf = nf + tar_chk(tar_near(A[7, 2], m7, 1e-14), lab + ": row 7 value is not the hand-typed Theta's smallest eigenvalue")
            nf = nf + tar_row(A, 4, (0, m4, 0, 0), 1e-14, lab)
            nf = nf + tar_chk(tar_near(A[4, 2], 0.27638627464560717, 1e-13), lab + ": row 4 value is not R's 0.27638627464560717")
            nf = nf + tar_row(A, 1, (0, 0.51, 1, 0), 1e-15, lab)
        }
    }
    printf("{txt}  1. example A (-0.55)       : row 7 -0.04, row 4 %9.6f, row 1 0.51, rescov fixed and free\n", m4)
    return(nf)
}

real scalar tar_c2()
{
    real matrix A, S
    real scalar nf, m4

    nf = 0
    // rho_12 = 0.49 + 0.6 = 1.09
    S  = (1, 1.09, 0.49 \ 1.09, 1, 0.49 \ 0.49, 0.49, 1)
    m4 = min(symeigenvalues(S))
    nf = nf + tar_chk(abs(m4 + 0.09) <= 1e-13, "2: the hand-typed Sigma* does not have smallest eigenvalue -0.09")
    A  = tar_one(1, (2, 1, 0.6), 0)
    nf = nf + tar_row(A, 4, (1, m4, 0, 0), 1e-14, "2")
    nf = nf + tar_chk(tar_near(A[4, 2], -0.09, 1e-13), "2: row 4 value is not -0.09 (the rescov may be missing from Sigma*)")
    nf = nf + tar_row(A, 7, (1, -0.09, 0, 0), 1e-14, "2")
    nf = nf + tar_row(A, 1, (0, 0.51, 1, 0), 1e-15, "2")
    printf("{txt}  2. Sigma* carries theta_jk : rho_12 = 1.09, row 4 flag %g value %9.6f, row 7 flag %g value %9.6f\n",
           A[4, 1], A[4, 2], A[7, 1], A[7, 2])
    return(nf)
}

// ---------------------------------------------------------------------------
// Check 3: example B, values only.
// ---------------------------------------------------------------------------
real scalar tar_c3()
{
    real matrix A
    real scalar nf

    nf = 0
    A  = tar_one(0, (2, 1, 1), 0)
    nf = nf + tar_chk(tar_near(A[7, 2], 0, 1e-12), "3: row 7 value is not 0 within 1e-12, got " + strofreal(A[7, 2], "%21.17g"))
    nf = nf + tar_chk(tar_near(A[4, 2], 0, 1e-12), "3: row 4 value is not 0 within 1e-12, got " + strofreal(A[4, 2], "%21.17g"))
    nf = nf + tar_chk(!missing(A[7, 1]) & !missing(A[4, 1]), "3: a flag is missing on an evaluable singular edge")
    printf("{txt}  3. example B (psi 0, rescov 1): row 7 value %9.2e, row 4 value %9.2e (flags %g, %g not asserted)\n",
           A[7, 2], A[4, 2], A[7, 1], A[4, 1])
    return(nf)
}

// ---------------------------------------------------------------------------
// Check 4: no rescov row; a rescov row fixed at 0.
// ---------------------------------------------------------------------------
real scalar tar_c4()
{
    real matrix A, A0
    real scalar nf

    nf = 0
    A  = tar_one(1, J(0, 3, .), 0)
    // the plain model by hand: Theta_jj = 1 - 0.49 = 0.51 (first at j = 1), Phi = 1, thresholds -0.5, 0.5
    // so the first gap is 1 on indicator 1, R* has eigenvalues 1.98, 0.51, 0.51, one factor has no correlation
    nf = nf + tar_row(A, 1, (0, 0.51, 1, 0), 1e-15, "4 plain")
    nf = nf + tar_row(A, 2, (0, ., 0, 0), 0, "4 plain")
    nf = nf + tar_row(A, 3, (0, 1, 0, 0), 1e-15, "4 plain")
    nf = nf + tar_row(A, 4, (0, 0.51, 0, 0), 1e-14, "4 plain")
    nf = nf + tar_row(A, 5, (0, ., 0, 0), 0, "4 plain")
    nf = nf + tar_row(A, 6, (0, 1, 1, 0), 1e-15, "4 plain")
    nf = nf + tar_row(A, 7, (., ., 0, 0), 0, "4 plain")

    A0 = tar_one(1, (2, 1, 0), 0)
    nf = nf + tar_chk(tar_same6(A, A0), "4: a rescov row fixed at 0 changed rows 1 to 6")
    nf = nf + tar_row(A0, 7, (0, 0.51, 0, 0), 1e-14, "4 fixed at 0")
    printf("{txt}  4. no rescov / fixed at 0  : row 7 is (., ., 0, 0) without a ptype 10 row, (0, %6.4f, 0, 0) with one fixed at 0; rows 1-6 bitwise equal\n", A0[7, 2])
    return(nf)
}

// ---------------------------------------------------------------------------
// Check 5: singular (I - B) with a rescov row. Check 7's singular note is here too.
// ---------------------------------------------------------------------------
real scalar tar_c5()
{
    struct dwlsmv_parmap scalar par
    struct dwlsmv_statmap scalar map
    real matrix L, Ps, Bm, A
    real colvector theta
    string scalar msg
    real scalar nf

    nf  = 0
    map = dwlsmv_statmap_build(J(3, 1, 3))
    L   = (0.7, 0 \ 0.7, 0 \ 0, 0.7)
    Ps  = (1, 0 \ 0, 1)
    Bm  = (0, 1 \ 1, 0)
    par = tar_build(L, Ps, Bm, (2, 1, 0.3), 0, theta)
    A   = dwlsmv_admissible(theta, par, map)
    nf  = nf + tar_chk(rows(A) == 7, "5: not 7 rows")
    if (rows(A) == 7) {
        nf  = nf + tar_chk(A[5, 1] == 1, "5: (I - B) = [1, -1; -1, 1] is not flagged singular")
        nf  = nf + tar_chk(missing(A[1, 1]) & missing(A[2, 1]) & missing(A[3, 1]) & missing(A[4, 1]),
                           "5: a flag of rows 1 to 4 is not missing")
        nf  = nf + tar_chk(missing(A[7, 1]), "5: row 7 flag is not missing, it is " + strofreal(A[7, 1]))
        nf  = nf + tar_chk(missing(A[7, 2]), "5: row 7 value is not missing, it is " + strofreal(A[7, 2]))
        msg = dwlsmv_admissadvice(A, ("y1" \ "y2" \ "y3"), ("f1" \ "f2"))
        nf  = nf + tar_chk(strpos(msg, "feedback loop") > 0, "5: the note does not report the feedback loop")
        nf  = nf + tar_chk(strpos(msg, "semidefinite") == 0, "5: the note carries the row 7 text on a missing row 7")
    }
    printf("{txt}  5. singular (I - B), rescov : row 5 flag %g, row 7 flag and value missing %g, %g\n",
           A[5, 1], missing(A[7, 1]), missing(A[7, 2]))
    return(nf)
}

// ---------------------------------------------------------------------------
// Check 6: the tier-1 cells.
// ---------------------------------------------------------------------------
struct dwlsmv_parmap scalar tar_cellpar(string scalar cell, real colvector theta)
{
    external string colvector TH_C, TH_N
    external real colvector TH_PT, TH_RW, TH_CL, TH_FR, TH_ID, TH_VL
    struct dwlsmv_parmap scalar par
    real colvector ix
    real scalar i

    ix        = selectindex(TH_C :== cell)
    par.nall  = rows(ix)
    par.name  = TH_N[ix]
    par.ptype = TH_PT[ix]
    par.row   = TH_RW[ix]
    par.col   = TH_CL[ix]
    par.free  = TH_FR[ix]
    par.value = TH_VL[ix]
    par.fidx  = editmissing(TH_ID[ix], 0)
    par.grp   = J(par.nall, 1, 1)
    par.npar  = 0
    for (i = 1; i <= par.nall; i++) {
        if (par.free[i] == 1) {
            par.npar = par.npar + 1
        }
    }
    theta = J(par.npar, 1, .)
    for (i = 1; i <= par.nall; i++) {
        if (par.free[i] == 1) {
            if (par.fidx[i] < 1 | par.fidx[i] > par.npar) {
                _error("test_admissible_rescov: a free fixture row has no valid idx")
            }
            theta[par.fidx[i]] = par.value[i]
        }
    }
    return(par)
}

// The 6 x 6 correlation matrix of one cell rebuilt from the fixture's sigma, by label y<j>~~y<k>.
// Unit diagonal; an entry with no (or a duplicated) fixture row stays missing, which the caller reports.
real matrix tar_fixR(string scalar cell)
{
    external string colvector SG_C, SG_L
    external real colvector SG_V
    real matrix R
    real colvector ix, k
    real scalar j, m

    R  = J(6, 6, .)
    ix = selectindex(SG_C :== cell)
    for (j = 1; j <= 6; j++) {
        R[j, j] = 1
        for (m = j + 1; m <= 6; m++) {
            k = selectindex(SG_L[ix] :== "y" + strofreal(j) + "~~y" + strofreal(m))
            if (rows(k) == 1) {
                R[j, m] = SG_V[ix[k]]
                R[m, j] = SG_V[ix[k]]
            }
        }
    }
    return(R)
}

real scalar tar_cell(string scalar cell, real scalar want7, real scalar want4)
{
    struct dwlsmv_parmap scalar par
    struct dwlsmv_statmap scalar map
    real colvector theta
    real matrix A, R
    real scalar nf, m4fix

    nf  = 0
    map = dwlsmv_statmap_build(J(6, 1, 3))
    par = tar_cellpar(cell, theta)
    nf  = nf + tar_chk(!missing(theta) & !missing(par.ptype) & !missing(par.free), cell + ": theta table has missing entries")
    nf  = nf + tar_chk(rows(selectindex(par.ptype :== 10)) > 0, cell + ": no ptype 10 row in the fixture")
    if (missing(theta)) {
        return(nf)
    }
    R = tar_fixR(cell)
    nf = nf + tar_chk(!missing(R), cell + ": a sigma label has no fixture value")
    if (missing(R)) {
        return(nf)
    }
    m4fix = min(symeigenvalues(R))
    A     = dwlsmv_admissible(theta, par, map)
    nf    = nf + tar_chk(rows(A) == 7, cell + ": not 7 rows")
    if (rows(A) != 7) {
        return(nf)
    }
    nf = nf + tar_row(A, 7, (0, want7, 0, 0), 1e-9, cell)
    nf = nf + tar_row(A, 4, (0, want4, 0, 0), 1e-9, cell)
    nf = nf + tar_chk(tar_near(A[4, 2], m4fix, 1e-11),
                      cell + ": row 4 value " + strofreal(A[4, 2], "%21.17g") + " differs from the fixture sigma's smallest eigenvalue " + strofreal(m4fix, "%21.17g") + " by more than 1e-11")
    nf = nf + tar_chk(A[1, 1] == 0 & A[3, 1] == 0 & A[5, 1] == 0 & A[6, 1] == 0 & A[2, 1] == 0,
                      cell + ": a row other than 4 and 7 flags at the fixture's theta")
    printf("{txt}  6. %-3s tier-1 cell         : row 7 %9.6f (R %9.6f), row 4 %9.6f (R %9.6f, fixture sigma %9.6f), all flags 0\n",
           cell, A[7, 2], want7, A[4, 2], want4, m4fix)
    return(nf)
}

// ---------------------------------------------------------------------------
// Checks 7 and 8: the note and the trigger, on check 1's A.
// ---------------------------------------------------------------------------
real scalar tar_c78()
{
    struct dwlsmv_fit scalar fit
    real matrix A, Aok, Ab, Bd
    string scalar msg, why
    string colvector ind, fac
    real scalar nf

    nf  = 0
    ind = ("y1" \ "y2" \ "y3")
    fac = ("f1" \ "f2")
    A   = tar_one(1, (2, 1, -0.55), 0)
    nf  = nf + tar_chk(rows(A) == 7 & A[7, 1] == 1 & A[4, 1] == 0 & A[1, 1] == 0, "7: example A is not row 7 only")
    if (rows(A) != 7) {
        return(nf)
    }

    // 7
    msg = dwlsmv_admissadvice(A, ind, fac)
    nf  = nf + tar_chk(strpos(msg, "residual variances and covariances") > 0, "7: the row 7 text is absent")
    nf  = nf + tar_chk(strpos(msg, "smallest eigenvalue -0.0400") > 0, "7: the note does not carry the value -0.0400")
    nf  = nf + tar_chk(strpos(msg, "semidefinite") > 0, "7: the note does not say semidefinite")
    nf  = nf + tar_chk(strpos(msg, "implied correlations among the items") == 0, "7: the row 4 text appears on a passing row 4")
    nf  = nf + tar_chk(strpos(msg, "positive definite") == 0, "7: a positive definite text (row 3 or 4) appears")
    nf  = nf + tar_chk(strpos(msg, "scale factor") == 0, "7: the omega text appears on a 7-row A")
    nf  = nf + tar_chk(strpos(msg, "Heywood") == 0, "7: the row 1 text appears on a passing row 1")
    nf  = nf + tar_chk(strpos(msg, char(92) + "n") == 0, "7: the note carries a literal backslash-n")
    Aok = A
    Aok[7, .] = (0, 0.51, 0, 0)
    nf  = nf + tar_chk(dwlsmv_admissadvice(Aok, ind, fac) == "", "7: an all-pass A does not give an empty note")
    printf("{txt}  7. note on example A       :\n%s", msg)

    // 8
    fit.converged = 1
    Bd  = J(0, 0, 0)
    why = dwlsmv_m11_rectrigger(fit, A, Bd)
    nf  = nf + tar_chk(why == "was not admissible", "8: row 7 alone did not fire, got '" + why + "'")
    Ab  = A
    Ab[7, 1] = .
    why = dwlsmv_m11_rectrigger(fit, Ab, Bd)
    nf  = nf + tar_chk(why == "", "8: a missing row 7 flag fired the trigger, got '" + why + "'")
    Ab = J(7, 4, 0)
    Ab[7, 1] = 1
    why = dwlsmv_m11_rectrigger(fit, Ab, Bd)
    nf  = nf + tar_chk(why == "was not admissible", "8: row 7 at flag 1 over an all-zero A did not fire, got '" + why + "'")
    Ab[7, 1] = 0
    why = dwlsmv_m11_rectrigger(fit, Ab, Bd)
    nf  = nf + tar_chk(why == "", "8: an all-zero 7 x 4 A fired the trigger, got '" + why + "'")
    fit.converged = 0
    why = dwlsmv_m11_rectrigger(fit, A, Bd)
    nf  = nf + tar_chk(why == "did not converge and was not admissible", "8: not converged and row 7 gave '" + why + "'")
    printf("{txt}  8. D7 trigger              : row 7 alone fires, a missing row 7 does not\n")
    return(nf)
}

real scalar tar_main()
{
    real scalar nf

    nf = 0
    nf = nf + tar_c1()
    nf = nf + tar_c2()
    nf = nf + tar_c3()
    nf = nf + tar_c4()
    nf = nf + tar_c5()
    nf = nf + tar_cell("P4", 0.3284619554, 0.3492822006)
    nf = nf + tar_cell("P6", 0.2473103916, 0.2780139609)
    nf = nf + tar_cell("P8", 0.280281955, 0.2939255297)
    nf = nf + tar_c78()
    return(nf)
}

end

local nfail 0
capture noisily mata: st_local("nc", strofreal(tar_main()))
if _rc {
    display as error "checks 1-8: aborted, rc " _rc
    local ++nfail
}
else {
    display "checks 1-8: `nc' failure(s)"
    local nfail = `nfail' + `nc'
}

if `nfail' {
    display as error _n "test_admissible_rescov: `nfail' failure(s)"
    exit 9
}

display as result "test_admissible_rescov: row 7 (Theta PSD) and row 4 (Sigma* with theta_jk) are separate conditions on RC6's examples A and B, row 7 is (., ., 0, 0) without a ptype 10 row and missing at a singular (I - B), the tier-1 cells P4, P6 and P8 pass both, the note names row 7 alone, and D7's trigger fires on it"
exit 0
