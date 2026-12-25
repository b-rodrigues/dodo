*! dwlsmv -- the correlation block of sigma(theta), in index-map order (Mod. 5)
*!
*! Executed under StataMP 18 on 2026-09-22. Exercised by test_model.do and, once per finite difference, by every Delta column in test_delta.do.
*!
*! Returns P x 1: the model-implied polychoric correlations, ordered exactly as
*! the correlation block of s is (spec Section 4.2), so entry r corresponds to
*! element (D - P) + r of sigma (D - P = T + pq, so T when there are no slopes). The
*! subtraction of D - P is the only place that offset appears; dwls_model() and
*! dwlsmv_delta_cols() both write the block into rows (D-P+1)..D.
*!
*! Spec Section 4.6: the model-implied polychoric for pair (j,k) is simply the
*! (j,k) entry of R_y*. Thresholds determine each indicator's marginal category
*! probabilities but do not enter the population polychoric at all -- verified
*! in the derivation (Gate 2, Finding 2) by cutting the same latent model with
*! two entirely different threshold schemes and recovering the same
*! correlations. Nothing here reads a threshold, and that absence is the
*! implementation of the finding.
*!
*! Residual covariances (ptype 10, `rescov`; derivation @sec-rescov RC1, 2026-11-23):
*! rho_jk = [Lambda Phi Lambda']_jk + theta_jk. Each ptype 10 row's value is added to
*! its pair after dwlsmv_rystar(), whose unit diagonal is untouched (Theta's diagonal
*! stays derived). An absent pair is 0. Free or fixed, the row enters the same way;
*! Delta's central difference on a free one is the unit vector to rounding (RC2.3).
*!
*! Factored out of dwls_model() because Module 6 differentiates THIS and not
*! sigma as a whole: the threshold rows of a structural parameter's Delta
*! column are exactly zero and are never computed.
*!
*! src/mata/dwlsmv_types.mata must be loaded first.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real colvector dwlsmv_corrvec(real colvector vals,
                              struct dwlsmv_parmap scalar par,
                              struct dwlsmv_statmap scalar map)
{
    real matrix Lam, Psi, B, R
    real colvector r
    real scalar i, j

    if (map.P == 0) {
        return(J(0, 1, .))
    }

    dwlsmv_matrices(vals, par, map.p, dwlsmv_nfac(par), Lam, Psi, B)
    R = dwlsmv_rystar(Lam, Psi, B)

    // rescov (ptype 10): row > col, both indicators (Module 3 validates the pair).
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 10) {
            R[par.row[i], par.col[i]] = R[par.row[i], par.col[i]] + vals[i]
            R[par.col[i], par.row[i]] = R[par.row[i], par.col[i]]
        }
    }

    r = J(map.P, 1, .)
    for (i = 1; i <= map.p - 1; i++) {
        for (j = i + 1; j <= map.p; j++) {
            r[dwlsmv_pos_rho(map, i, j) - (map.D - map.P)] = R[i, j]
        }
    }

    return(r)
}

end
