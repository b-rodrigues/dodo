*! dwlsmv -- the modification-index statistic (Module 12)
*!
*! Executed under StataMP 18 on 2026-12-02. tests/unit/test_mi.do. Not run on 16.1. Called by dwlsmv_m11_mi().
*!
*!     real matrix dwlsmv_mi(real colvector e, real matrix Dth, real matrix Dom,
*!                           real matrix Gamma, real scalar N)
*!
*! e = s - sigma(theta-hat), Dth = Delta_theta (D x npar), Dom one column per
*! candidate (D x nc), Gamma as stored. Dth and Dom are the first npar and the
*! remaining columns of dwls_delta() on dwlsmv_mi_table()'s copy. Returns nc x 3:
*!
*!     mi    RS = (N-1) (d'We)^2 / d'W Gamma W d       robust score test, 1 df
*!     p     chi2tail(1, RS)
*!     epc   d'We / d'Wd
*!
*! with W = W_D = diag(Gamma)^-1 and d = (I - P) Delta_omega, P the W-oblique
*! projector onto col(Delta_theta) (spec Module 12, Modification indices; derivation
*! @sec-mi, MI1-MI5, MI7). Model-free: sEPC, the codes .b and .s and the names are
*! dwlsmv_m11_mi's. A value that is missing says why:
*!
*!     .r    not identified: mi, p and epc
*!     .d    no usable denominator: mi and p; epc stays
*!
*! ADMISSION (MI14, MI17). Per candidate, on its own [Delta_theta Delta_omega], never on
*! the extended Delta, which is generally rank deficient: the numerical rank, by
*! dwlsmv_numrank()'s 1e-8, must be npar + 1. With fewer than npar + 1 rows (df 0) the
*! count decides and no rank routine is called (owner, 2026-12-02): svd() refuses such a
*! matrix, and its unpadded singular values would admit every candidate.
*!
*! THE DENOMINATOR GUARD (MI16). q = d'W Gamma W d / d'Wd does not depend on the unit of
*! omega. q <= D(D+1) epsilon(1) is not distinguishable from 0. The constant is a
*! rounding budget, derived and not tuned; a small q above it is reported as computed.
*!
*! THE NUMERATOR is d'We, never Delta_omega'We (owner, stop/go B, 1 and 8). They agree
*! only where Delta_theta'We = 0 exactly, which an optimizer does not reach.
*!
*! ALL ROWS of s enter. The correlation block alone gives the same number without a
*! covariate (d's threshold rows are 0 there, MI0) and a wrong one with it (MI18).
*!
*! Every product is a quadcross(), for the project's numerical rule.
*!
*! CONTRACT (rc 3498): conformable, at least one Delta_theta column, no missing value,
*! diag(Gamma) > 0, Gamma symmetric within dwlsmv_asym()'s budget, N at least 2.
*! Zero candidates return a 0 x 3 matrix.
*!
*! Load order: dwlsmv_asym, dwlsmv_numrank. No struct is touched.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real matrix dwlsmv_mi(real colvector e, real matrix Dth, real matrix Dom,
                      real matrix Gamma, real scalar N)
{
    real matrix Bi, V, out
    real colvector w, d, v, sv
    real rowvector as
    real scalar m, npar, nc, k, num, dwd, den

    m    = rows(e)
    npar = cols(Dth)
    nc   = cols(Dom)

    // ---- contract ------------------------------------------------------------
    if (m < 1 | rows(Dth) != m | rows(Dom) != m | rows(Gamma) != m | cols(Gamma) != m) {
        errprintf("dwlsmv_mi: e has %f rows, Delta_theta %f, Delta_omega %f; Gamma is %f x %f.\n",
                  m, rows(Dth), rows(Dom), rows(Gamma), cols(Gamma))
        _error("dwlsmv_mi: the inputs are not conformable")
    }
    if (npar < 1) {
        _error("dwlsmv_mi: Delta_theta has no columns")
    }
    if (missing(e) | missing(Dth) | missing(Dom) | missing(Gamma)) {
        _error("dwlsmv_mi: an input contains missing values")
    }
    if (missing(N) | N < 2) {
        _error("dwlsmv_mi: N must be at least 2")
    }
    if (min(diagonal(Gamma)) <= 0) {
        _error("dwlsmv_mi: diag(Gamma) is not strictly positive")
    }
    as = dwlsmv_asym(Gamma)
    if (as[1] > as[2]) {
        _error("dwlsmv_mi: Gamma is not symmetric")
    }

    out = J(nc, 3, .r)
    if (m < npar + 1) {
        return(out)                 // df 0: the count decides, no SVD
    }

    w  = 1 :/ diagonal(Gamma)
    Bi = J(0, 0, .)
    V  = J(0, 0, .)
    sv = J(0, 1, .)
    for (k = 1; k <= nc; k++) {
        if (dwlsmv_numrank((Dth, Dom[., k]), sv, V) != npar + 1) {
            continue
        }
        // formed at the first admissible candidate, which shows Delta_theta has full rank
        if (rows(Bi) == 0) {
            Bi = cholinv(quadcross(Dth, w, Dth))
            if (missing(Bi)) {
                _error("dwlsmv_mi: Delta_theta' W_D Delta_theta is not positive definite")
            }
        }
        d   = Dom[., k] - quadcross(Dth', quadcross(Bi, quadcross(Dth, w, Dom[., k])))
        v   = w :* d
        num = quadcross(v, e)
        dwd = quadcross(v, d)
        den = quadcross(v, quadcross(Gamma, v))

        out[k, 3] = num / dwd
        if (den / dwd <= m * (m + 1) * epsilon(1)) {
            out[k, 1] = .d
            out[k, 2] = .d
            continue
        }
        out[k, 1] = (N - 1) * num^2 / den
        out[k, 2] = chi2tail(1, out[k, 1])
    }

    return(out)
}

end
