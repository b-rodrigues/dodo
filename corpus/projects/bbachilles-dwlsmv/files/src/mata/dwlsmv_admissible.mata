*! dwlsmv -- is a solution admissible? (Module 7, spec Section 5)
*!
*! Executed under StataMP 18 on 2026-09-23. tests/unit/test_fit.do check 12: all six conditions pass on five fitted solutions, and five hand-built inadmissible points each report their known value (to 1e-15 where it is a computed number), row 4 included since 12f. Row 7 and row 4 with residual covariances: tests/unit/test_admissible_rescov.do, executed 2026-11-24.
*!
*!     real matrix dwlsmv_admissible(real colvector theta,
*!                                   struct dwlsmv_parmap  scalar par,
*!                                   struct dwlsmv_statmap scalar map)
*!
*! Spec Section 5, Module 7: before a fitted theta-hat is accepted, check for
*! negative residual variances, non-positive-definite implied matrices, factor
*! correlations outside [-1, 1], a singular (I - B) and disordered thresholds,
*! and SURFACE them as diagnostics rather than silently accepting the solution.
*!
*! CONDITIONAL MODE (one 0/1 covariate, one group). Tested by tests/unit/test_condx_admissible.do.
*! The conditions are on the conditional quantities (derivation @sec-condx-full C6): Var(y*|x) = 1, so
*! Theta_jj = 1 - (Lambda Phi Lambda')_jj with Phi the conditional (residual) factor covariance, and gamma
*! and kappa (ptype 8, 9) enter none of them. dwlsmv_matrices() and the threshold loop below read ptypes
*! 1 to 4 only, so those rows are ignored by construction. dwlsmv_cx1_check() replaces the guard.
*!
*! A FUNCTION, NOT A FIELD. Decided 2026-09-23: every condition is a function
*! of (theta, par, map), so storing the verdict on struct dwlsmv_fit would be a
*! second copy of facts the fit already carries -- the rule dwlsmv_nfac() and
*! dwlsmv_koff() follow. dwls_fit() does not call this and prints nothing;
*! Module 11 calls it on fit.theta and shows dwlsmv_admissadvice()'s notes.
*! It takes theta rather than a fit so it can be asked about any point,
*! including a non-converged last iterate.
*!
*! Returns 7 x 4, one row per condition, always in this order:
*!
*!     row  condition                         value              i, j
*!      1   a derived Theta_jj < 0             min Theta_jj       indicator, 0
*!      2   a factor correlation |r| > 1       the largest |r|    factor, factor
*!      3   Phi_eta not positive definite      min eigenvalue     0, 0
*!      4   Sigma* not positive definite       min eigenvalue     0, 0
*!      5   (I - B) singular                   missing            0, 0
*!      6   thresholds not increasing          min gap            indicator, 0
*!      7   Theta not positive semidefinite    min eigenvalue     0, 0
*!
*! Column 1 is the flag: 1 the condition holds (the solution is NOT
*! admissible on it), 0 it does not, MISSING it could not be evaluated. Rows
*! 1-4 and 7 are missing when (I - B) is singular, because Phi_eta does not
*! exist then; they are not reported as passing. Row 2 is 0 with a missing value on
*! a one-factor model, which has no factor correlation to check. Column 2 is
*! the worst value found whether or not it fails, so a near miss is visible.
*!
*! RESIDUAL COVARIANCES (ptype 10, spec Section 5 D1 (c), derivation @sec-rc-admiss RC6).
*! Row 4 is on Sigma* = R_y* with each ptype 10 row's theta_jk added to its pair, as
*! dwlsmv_corrvec() builds it (free or fixed alike); without ptype 10 rows that is R_y*.
*! Row 7 is on Theta = diag(row 1's Theta_jj) plus the theta_jk off the diagonal, PSD
*! meaning minimum eigenvalue >= 0, exactly. Row 7 is `.` (flag and value) when the table
*! holds no ptype 10 row: Theta is then diagonal and row 1 is the whole condition. The two
*! are separate conditions (RC6): Theta non-PSD with Sigma* PD exists. Rows 1-6 keep the
*! positions they had before row 7 was appended (2026-11-24); dwlsmv_mg_admissible()'s
*! omega row moved from 7 to 8 then (owner, 2026-11-24).
*!
*! THE DEFINITIONS, each the spec's:
*!
*!   Theta_jj = 1 - (Lambda Phi Lambda')_jj, derived under delta (Section
*!   4.6). A negative one is a Heywood case: the factors explain more than
*!   all of y_j*'s variance. dwlsmv_rystar() writes 1 down R's diagonal
*!   regardless, so sigma(theta) never shows it; this is the only place it
*!   is seen.
*!
*!   The factor correlation is Phi_ij / sqrt(Phi_ii Phi_jj) on the TOTAL
*!   covariance Phi_eta = (I-B)^-1 Psi (I-B)^-T, not on Psi -- the disturbance
*!   covariance of an endogenous factor is not a correlation between factors.
*!   Pairs with a non-positive Phi_ii are skipped; row 3 reports those.
*!
*!   "Positive definite" is minimum eigenvalue > 0, exactly. No tolerance: a
*!   solution on the boundary is reported as on the boundary, with its
*!   eigenvalue beside it, and what to do about it is the caller's decision.
*!
*! WHICH ROWS CAN FIRE IN v1, so nobody mistakes a backstop for a live check.
*! Rows 1-4 can. Row 6 cannot at a converged theta-hat: tau-hat = s_tau exactly
*! (test_fit.do check 6) and s_tau is increasing by construction; it can fire
*! at an arbitrary theta. Row 5 cannot for a recursive B, whose (I - B) is
*! unit triangular, and since 2026-09-23 dwls_identify() rejects every cyclic
*! B (spec 4.8), so in v1 row 5 fires only on a hand-built table like
*! test_fit.do 12e's. There is deliberately no stability row: cycles are out of
*! v1 scope, not checked for stability.
*!
*! Load order: dwlsmv_types, dwlsmv_pos_tau, dwlsmv_nfac, dwlsmv_parvals,
*! dwlsmv_matrices, dwlsmv_rystar, dwlsmv_cx1_check (with dwlsmv_statmap_q and dwlsmv_s2_guard).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real matrix dwlsmv_admissible(real colvector theta,
                              struct dwlsmv_parmap  scalar par,
                              struct dwlsmv_statmap scalar map)
{
    real matrix A, Lam, Psi, B, Ai, Phi, C, R, Th
    real colvector vals, t, th
    real scalar nf, i, j, c, d, w, wi, wj, r, nrc

    // One group with one 0/1 covariate is accepted (spec 5.1, @sec-condx-full C6); several covariates
    // and a gamma or kappa row on an unconditional map are refused at rc 3498. Nothing below reads
    // the map's correlation rows or the slopes: every condition is a function of theta and the table.
    (void) dwlsmv_cx1_check(par, map, "dwlsmv_admissible")

    A    = J(7, 4, 0)
    vals = dwlsmv_parvals(theta, par)
    nf   = dwlsmv_nfac(par)
    dwlsmv_matrices(vals, par, map.p, nf, Lam, Psi, B)
    nrc  = sum(par.ptype :== 10)
    A[7, .] = (., ., 0, 0)

    // ---- 6. thresholds increasing, within each variable -------------------
    t = J(map.T, 1, .)
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 4) {
            t[dwlsmv_pos_tau(map, par.row[i], par.col[i])] = vals[i]
        }
    }
    w  = .
    wi = 0
    for (j = 1; j <= map.p; j++) {
        for (c = 2; c <= map.C[j]; c++) {
            d = t[map.Coff[j] + c] - t[map.Coff[j] + c - 1]
            if (d < w) {
                w  = d
                wi = j
            }
        }
    }
    A[6, .] = (w <= 0, w, wi, 0)

    // ---- 5. (I - B) singular ------------------------------------------------
    // Checked here rather than left to dwlsmv_rystar(), which aborts: this
    // routine reports, it does not stop.
    Ai = luinv(I(nf) - B)
    if (missing(Ai)) {
        A[5, .]      = (1, ., 0, 0)
        A[1::4, 1]   = J(4, 1, .)
        A[1::4, 2]   = J(4, 1, .)
        return(A)
    }
    A[5, .] = (0, ., 0, 0)

    Phi = Ai * Psi * Ai'
    C   = Lam * Phi * Lam'

    // ---- 1. derived residual variances --------------------------------------
    th = 1 :- diagonal(C)
    w  = th[1]
    wi = 1
    for (j = 2; j <= rows(th); j++) {
        if (th[j] < w) {
            w  = th[j]
            wi = j
        }
    }
    A[1, .] = (w < 0, w, wi, 0)

    // ---- 2. factor correlations ---------------------------------------------
    w  = .
    wi = 0
    wj = 0
    for (i = 1; i <= nf - 1; i++) {
        for (j = i + 1; j <= nf; j++) {
            if (Phi[i, i] > 0 & Phi[j, j] > 0) {
                r = Phi[i, j] / sqrt(Phi[i, i] * Phi[j, j])
                if (missing(w) | abs(r) > abs(w)) {
                    w  = r
                    wi = i
                    wj = j
                }
            }
        }
    }
    A[2, .] = ((missing(w) ? 0 : abs(w) > 1), w, wi, wj)

    // ---- 3, 4. positive definiteness ----------------------------------------
    w       = min(symeigenvalues((Phi + Phi') / 2))
    A[3, .] = (w <= 0, w, 0, 0)

    // Sigma*: R_y* plus each ptype 10 row's theta_jk on its pair (row > col, both
    // indicators; Module 3 validates the pair), as dwlsmv_corrvec() adds it. Th
    // collects the same theta_jk on top of row 1's derived diagonal.
    R  = dwlsmv_rystar(Lam, Psi, B)
    Th = diag(th)
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 10) {
            R[par.row[i], par.col[i]]  = R[par.row[i], par.col[i]] + vals[i]
            R[par.col[i], par.row[i]]  = R[par.row[i], par.col[i]]
            Th[par.row[i], par.col[i]] = Th[par.row[i], par.col[i]] + vals[i]
            Th[par.col[i], par.row[i]] = Th[par.row[i], par.col[i]]
        }
    }
    w       = min(symeigenvalues(R))
    A[4, .] = (w <= 0, w, 0, 0)

    // ---- 7. Theta positive semidefinite (ptype 10 rows only) ----------------
    if (nrc > 0) {
        w       = min(symeigenvalues(Th))
        A[7, .] = (w < 0, w, 0, 0)
    }

    return(A)
}

end
