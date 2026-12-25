*! dwlsmv -- Module 11: the modification indices of one fit, for posting (dwlsmv_m11_mi)
*!
*! Executed under StataMP 18 on 2026-12-02 through the command: tests/unit/test_mi_post.do. Not run on 16.1.
*!
*!     void dwlsmv_m11_mi(struct dwlsmv_stage1 scalar st, struct dwlsmv_fit scalar fit,
*!                        struct dwlsmv_parmap scalar par, string rowvector ind,
*!                        string rowvector fac, real colvector endo, string scalar cvn,
*!                        real scalar maxdim)
*!
*! Called by dwlsmv_m11_fit() under the option mindices, on the ordinary and the conditional path,
*! while the Stage 1 struct and the recoded Y still exist (spec Module 12, Modification indices;
*! derivation @sec-mi). For a converged fit it sets the caller's locals
*!   mi_m     the name of a Stata temporary matrix, one row per candidate, columns
*!            class row col mi p epc sepc; dwlsmv.ado posts it as e(MI)
*!   mi_why   "" when mi_m is set; "dim" when the candidates exceed maxdim, c(max_matdim) in
*!            production; "none" when the model has no candidate (a Stata matrix has no 0 rows)
*! For a fit that did not converge both are empty and nothing is computed.
*!
*! The candidates are dwlsmv_mi_table()'s (given endo, sem's reading of which factors are endogenous), the columns dwls_delta()'s on its copy at
*! (theta-hat \ 0), the statistic dwlsmv_mi()'s. This routine adds:
*!
*!   sepc   s(theta-hat, 0) * EPC (MI11; the factor-covariance scale is the disturbance form,
*!          stop/go B point 10), at the fitted model's Phi, psi and Theta_jj = 1 - (Lambda Phi
*!          Lambda')_jj:
*!              loading  sqrt(Phi_ff)          path  sqrt(Phi_ff / Phi_tt)
*!              psi      1 / sqrt(psi_ff psi_gg)
*!              rescov   1 / sqrt(theta_jj theta_kk)
*!          .s where a variance under a root is not positive, each tested separately, and
*!          always with a covariate (MI18).
*!   .b     mi and p of the residual covariance AT a one-empty-cell pair or a pair kept at +-B
*!          (MI15); epc and sepc stay. The pair is derived from the recoded Y and st.bound, as
*!          for e(Nresid). A conditional fit has none.
*!   names  dwlsmv_m11_stripe() on the copy, with the fitted model's endogenous factors.
*!
*! The missing codes are the first that applies: .r, .d, .b (dwlsmv_mi() sets the first two).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

void dwlsmv_m11_mi(struct dwlsmv_stage1 scalar st, struct dwlsmv_fit scalar fit,
                   struct dwlsmv_parmap scalar par, string rowvector ind,
                   string rowvector fac, real colvector endo, string scalar cvn,
                   real scalar maxdim)
{
    struct dwlsmv_parmap scalar ext
    real matrix D, R, M
    real colvector e, ix, o, flag
    real scalar nc, k, i, t, cx
    string matrix stp
    string scalar mn

    st_local("mi_m", "")
    st_local("mi_why", "")
    if (fit.converged == 0) {
        return
    }

    ext = dwlsmv_mi_table(par, endo)
    nc  = ext.npar - par.npar
    if (nc == 0) {
        st_local("mi_why", "none")
        return
    }
    if (nc > maxdim) {
        st_local("mi_why", "dim")
        return
    }

    // the candidates' table rows, in fidx order (a flipped row sits among the fitted ones)
    ix = selectindex(ext.fidx :> par.npar)
    o  = order(ext.fidx[ix], 1)
    ix = ix[o]

    D = dwls_delta(fit.theta \ J(nc, 1, 0), ext, st.map)
    e = st.s - dwls_model(fit.theta, par, st.map)
    R = dwlsmv_mi(e, D[|1, 1 \ ., par.npar|], D[|1, par.npar + 1 \ ., .|], st.Gamma, st.N)

    M = ext.ptype[ix], ext.row[ix], ext.col[ix], R, J(nc, 1, .s)

    // ---- .b: the pair's own residual covariance ------------------------------
    cx = (dwlsmv_statmap_q(st.map) > 0)
    if (!cx) {
        flag = dwlsmv_emptycell_pairs(*findexternal("dwlsmv_m11_Y"), st.map) + st.bound
        t    = st.map.T
        for (i = 1; i <= st.map.P; i++) {
            if (flag[i] == 0) {
                continue
            }
            for (k = 1; k <= nc; k++) {
                // row > col in the table; the pair's var_i is the earlier indicator
                if (M[k, 1] == 10 & M[k, 2] == st.map.var_j[t + i] & M[k, 3] == st.map.var_i[t + i]) {
                    if (M[k, 4] != .r & M[k, 4] != .d) {
                        M[k, 4] = .b
                        M[k, 5] = .b
                    }
                }
            }
        }
        dwlsmv_m11_mi_sepc(M, fit.theta, par, st.map.p)
    }
    for (k = 1; k <= nc; k++) {
        if (M[k, 6] == .r) {
            M[k, 7] = .r
        }
    }

    stp = dwlsmv_m11_stripe(ext, st.map, ind, fac, endo, cvn)
    mn  = st_tempname()
    st_matrix(mn, M)
    st_matrixrowstripe(mn, stp[ix, .])
    st_matrixcolstripe(mn, (J(7, 1, ""), ("class" \ "row" \ "col" \ "mi" \ "p" \ "epc" \ "sepc")))
    st_local("mi_m", mn)
}

// column 7 of M: sEPC, where its scale exists (otherwise left at .s)
void dwlsmv_m11_mi_sepc(real matrix M, real colvector theta,
                        struct dwlsmv_parmap scalar par, real scalar p)
{
    real matrix Lam, Psi, B, A, Phi
    real colvector th, ph, ps
    real scalar nf, k, r, c, a, b

    nf = dwlsmv_nfac(par)
    dwlsmv_matrices(dwlsmv_parvals(theta, par), par, p, nf, Lam, Psi, B)
    A   = luinv(I(nf) - B)
    Phi = A * Psi * A'
    ph  = diagonal(Phi)
    ps  = diagonal(Psi)
    th  = 1 :- diagonal(Lam * Phi * Lam')

    for (k = 1; k <= rows(M); k++) {
        r = M[k, 2]
        c = M[k, 3]
        // sEPC = EPC * sqrt(a / b)
        if (M[k, 1] == 1) {
            a = ph[c]
            b = 1
        }
        else if (M[k, 1] == 3) {
            a = ph[c]
            b = ph[r]
        }
        else {
            // both variances must be positive; their product alone does not show it
            a = 1
            b = (M[k, 1] == 2 ? dwlsmv_m11_mi_prod(ps[r], ps[c]) : dwlsmv_m11_mi_prod(th[r], th[c]))
        }
        if (a > 0 & a < . & b > 0 & b < .) {
            M[k, 7] = M[k, 6] * sqrt(a / b)
        }
    }
}

// x * y if both are positive, else 0
real scalar dwlsmv_m11_mi_prod(real scalar x, real scalar y)
{
    if (x > 0 & y > 0) {
        return(x * y)
    }
    return(0)
}

end
