*! dwlsmv -- Module 11: standard errors of the rotated EFA/ESEM solution (release A, unit A5; release C, unit C6)
*!
*! Release C form drafted 2026-12-07 (session 14, unit C6, part A) by a read-only agent; executed under
*! StataMP 18 by the main session the same day (test_esem_se.do, test_esem_post.do, the suite). The suite
*! found select() returning 0 x 0 for the outside factors of a pure m = 1 block (rc 3202); fixed. The release A
*! form (this file's previous text) was executed 2026-11-17 (test_rotse_post.do, test_efa_surface.do).
*!
*!     real scalar dwlsmv_m11_efa_se(string scalar bn, string scalar vn, string scalar canon,
*!                                   string scalar rbn, string scalar lamn, string scalar phin,
*!                                   string scalar vrn, string scalar efalist)
*!     real scalar dwlsmv_m11_efa_chart(real matrix DE, real colvector w, real matrix A1)
*!
*! Called by dwlsmv.ado after dwlsmv_m11_efa_rotate(), while the Stage 1 external
*! (dwlsmv_m11_st) still exists. Inputs, all by name:
*!     bn, vn   the UNROTATED echelon fit's e(b) and e(V) matrices (dwlsmv_m11_fit(): every
*!              table row, fixed rows with exact zeros in V). The WHOLE e(V) is used (derivation
*!              ES5(d)): the block may sit inside a larger model
*!     canon    the echelon canonical text the fit used
*!     rbn      the rotated e(b) (dwlsmv_m11_efa_rotate(): every column of bn but the block's
*!              variances, the block's loadings, factor correlations, paths and covariances rotated)
*!     lamn, phin   the rotated Lambda (the block items' rows) and Phi, the GPA stall point (A3.15)
*!     efalist  efa()'s namelist (labels the rotated columns)
*! and the local rot_eps. Fills vrn with the rotated covariance J ACOV_u J' over EVERY column of rbn,
*! in rbn's order and with rbn's stripes on rows and columns, and the local rot_cond (the condition
*! number of the bordered matrix [Delta*'W Delta*, R'; R, 0], A3.2: stored, no cutoff, no note).
*!
*! Returns a status:
*!     0  vrn filled (A3.5, A3.13, ES5(d): J ACOV_u J' at the stall point)
*!     1  the section 4.8 rank cut fails, on the echelon chart (the chart re-check below, (i) alone) or
*!        on W^1/2 Delta* Z of the rotated table (A3.2), or R lacks full row rank
*!     2  A3.4: R G_T is singular (degenerate critical point), or Delta*, R, W hold a missing value
*!     3  A3.4: the unrotated e(V) holds a missing value (any element, whole echelon e(V))
*!     6  chart (spec Module 12, Gate C, "Re-check at theta-hat"): W^1/2 Delta_E(theta-hat) of the
*!        echelon parameterization AND the block's m x m anchor submatrix A_1 are both rank deficient
*!        under the section 4.8 relative criterion. The local rot_anchors names the anchor items.
*!        Evaluated first, before any rotated quantity; with (i) alone the status is 1 (nose "rank")
*!
*! Nothing is posted here and nothing is withheld here: dwlsmv.ado turns the status into e()
*! and the message. The status 1 to 3 and 6 paths post the rotated e(b) without e(V) (A3.2, A3.4).
*!
*! THE MAP (derivation ES5(b), ES5(d)). The rotated e(b) is rho(theta_u) with theta_u the whole echelon
*! vector (every column of bn) and J = d rho / d theta_u' of nr x nb. Its rows, by the class of the rbn
*! column (the classification is dwlsmv_m11_efa_rotate()'s, kind 1 to 10):
*!   kinds 1, 5, 7  rotated block loading, threshold, block factor correlation: release A's rows,
*!                  Jf = dwlsmv_rotse_jfull(J0, nth) on the columns (tau, a); zero elsewhere
*!   kind 3         B_oe*: dB* = dB^E (T')^-1 - B* Y' Phi^-1, dY = -H da: the entries of (T')^-1 on
*!                  the same row's B^E columns, and -(B* Y_t' Phi^-1) on the a column t
*!   kind 8         Psi_eo*, stored as Psi_oe* = Psi_oe^E T: dPsi* = dPsi^E T + Psi* Phi^-1 Y: the
*!                  entries of T' on the same row's Psi^E columns, Psi_oe* Phi^-1 Y_t on column t
*!   kinds 2, 4, 9, 10   the unit row of the column itself (outside loadings, a shared item's
*!                  included; paths among outside factors; outside variances and covariances;
*!                  every residual covariance)
*! H = (R G_T)^-1 R G_u on the a columns (route 1 of the brief: the same formula J0 = G_u - G_T H
*! is built from, dwlsmv_m11_efa_se_H()); Y is dwlsmv_rotse_GT()'s coordinate, dLambda = -Lambda Y'
*! Phi^-1, dPhi = Y + Y', the same Y as ES5(b)'s dB* and dPsi* (T'dT with a zero diagonal).
*! V* = J Vu J' with the core x core block replaced by release A's chain on (tau, a), so that a pure
*! block gives release A's covariance bit for bit.
*!
*! THE A3.2 CUT in the larger model. dwlsmv_rotse_rank() is run on Delta* over EVERY free column of the
*! rotated table (thresholds, the p m block loadings, the m(m-1)/2 block correlations, then every other
*! free row in table order: n* = n_u + m(m-1)) with R = [0, R_blk, 0]. ES5(e)(i): the bordered system is
*! nonsingular iff Delta_u has full column rank and R G_T is nonsingular, both tested separately (the
*! chart re-check (i), and the luinv of R G_T), so this cut adds no new criterion; it is kept because
*! e(rot_cond) is the condition number of the same bordered matrix and the cut is release A's check on
*! the same object.
*!
*! TEST HOOKS: PRIVATE TEST INSTRUMENTATION, not part of the API, not in the help, names reserved. If the
*! externals dwlsmv_m11_efa_J and dwlsmv_m11_efa_H exist (only a test creates them, with crexternal()), the
*! full J and H are copied into them on the status 0 path. Conditions (owner, 2026-12-07), each held:
*! (1) the copy happens only if the test created the external: findexternal() never creates one;
*! (2) normal estimation allocates and copies nothing: J and H are computed for V anyway, and with the
*!     externals absent the hook is two NULL lookups;
*! (3) it cannot change results or return codes: the copy comes after V is final, reads nothing back, and
*!     assigning through the pointer cannot abort (a pre-existing external of another type is retyped;
*!     probed 2026-12-07, StataMP 18);
*! (4) asserted: test_esem_se.do (hook inert, each C4 case: no external created when absent, status,
*!     rot_cond and V bit for bit with and without it) and test_esem_post.do 3.1h (a production fit creates
*!     neither external).
*!
*! ORDERS. theta_u = (tau in the fit's table order, then the free echelon loadings a = A[i,j],
*! i >= j, j outer, i the position among the block items) is built by NAME from the fit's stripe, so the
*! order of the fit's table is not assumed; but bn's column i IS table row i (dwlsmv_m11_fit()), which the
*! Delta* and chart steps use and check. theta* = (tau, vec Lambda column-major, phi strict lower triangle
*! column-major) is dwlsmv_rotse.mata's. A is the block items' rows only (shared items in, outside items
*! out), its column k the k-th factor of the factor line that efa() names; the rotated column k is named by
*! the k-th name of efa() (dwlsmv_m11_efa_rotate()'s rule; the two orders are assumed equal).
*!
*! W = diag(Gamma)^-1 (spec W_D), the fit's weighting; e(V) scale, so ACOV_u is the fit's e(V)
*! (the product J ACOV_u J' is linear in it, dwlsmv_rotse_cov()).
*!
*! Load order: dwlsmv_types, dwlsmv_rotse, dwlsmv_geomin (via rotse), dwlsmv_delta_cols,
*! dwls_identify, dwls_delta, dwlsmv_numrank, dwlsmv_m11_efa_rotate (dwlsmv_m11_efa_pos and
*! dwlsmv_m11_efa_psiends). All load from src/mata in the library build.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

// The chart re-check (spec Module 12, Gate C). DE: Delta of the echelon parameterization over its free
// columns at theta-hat; w: the diagonal of W (positive); A1: the block's m x m anchor submatrix of
// unrotated loadings. (i): W^1/2 DE has rank below its column count; (ii): A1 has rank below m; both by
// dwlsmv_numrank(), the ONE 1e-8 relative criterion (spec 4.8). Returns 0 if neither or (ii) alone,
// 1 if (i) and not (ii), 6 if (i) and (ii). (ii) alone is not a code: the model is then identified in
// the echelon chart's own Delta and nothing is withheld.
real scalar dwlsmv_m11_efa_chart(real matrix DE, real colvector w, real matrix A1)
{
    real matrix X, V
    real colvector sv
    real scalar r, d1, d2

    if (rows(DE) < 1 | cols(DE) < 1 | rows(w) != rows(DE) | rows(A1) < 1 | cols(A1) != rows(A1)) {
        errprintf("dwlsmv_m11_efa_chart(): DE %g x %g, w %g x 1, A1 %g x %g\n",
                  rows(DE), cols(DE), rows(w), rows(A1), cols(A1))
        _error(3498, "dwlsmv_m11_efa_chart(): arguments do not conform")
    }
    if (missing(DE) | missing(w) | missing(A1)) {
        _error(3498, "dwlsmv_m11_efa_chart(): missing value")
    }
    if (any(w :<= 0)) {
        _error(3498, "dwlsmv_m11_efa_chart(): nonpositive weight")
    }
    X  = sqrt(w) :* DE
    sv = J(0, 1, 0)
    V  = J(0, 0, 0)
    // numrank() is called on a matrix with at least as many rows as columns
    r  = dwlsmv_numrank((rows(X) < cols(X) ? X' : X), sv, V)
    d1 = (r < cols(X))
    r  = dwlsmv_numrank(A1, sv, V)
    d2 = (r < cols(A1))
    if (d1 & d2) {
        return(6)
    }
    if (d1) {
        return(1)
    }
    return(0)
}

// H = (R G_T)^-1 R G_u, m(m-1) x n_a (ES5(b)): dY = -H da, Y in dwlsmv_rotse_off() order. Missing if
// R G_T is singular. m = 1: no rows. The same objects dwlsmv_rotse_J() builds J0 = G_u - G_T H from.
real matrix dwlsmv_m11_efa_se_H(real matrix A, real matrix L, real matrix Phi, real scalar eps)
{
    real matrix Gu, GT, R

    Gu = dwlsmv_rotse_Gu(L, dwlsmv_rotse_minv(A, L))
    if (cols(L) == 1) {
        return(J(0, cols(Gu), 0))
    }
    GT = dwlsmv_rotse_GT(L, Phi)
    R  = dwlsmv_rotse_R(L, Phi, eps)
    return(luinv(R * GT) * (R * Gu))
}

// The class of every column of an echelon e(b) stripe, as dwlsmv_m11_efa_rotate() reads it:
//   1 block loading   2 outside loading   3 path block -> outside factor   4 other path
//   5 threshold   6 block variance   7 covariance of two block factors
//   8 covariance of a block factor with an exogenous outside factor
//   9 other variance or covariance   10 residual covariance
// s1, s2: the block factor name(s) of kinds 1, 3, 7, 8 (s2 of kind 7); ri: the outside factor's
// position in outf for kinds 3 and 8. A copy of the rotate routine's classification: keep the two in step.
real colvector dwlsmv_m11_efa_se_kind(string matrix stp, string rowvector ind, string rowvector fac,
                                      string rowvector blk, string rowvector outf,
                                      string colvector s1, string colvector s2, real colvector ri)
{
    real colvector kind
    string matrix pe
    string scalar e1, e2
    real scalar i, ablk, zblk

    kind = J(rows(stp), 1, 0)
    s1   = J(rows(stp), 1, "")
    s2   = J(rows(stp), 1, "")
    ri   = J(rows(stp), 1, 0)
    for (i = 1; i <= rows(stp); i++) {
        e1 = stp[i, 1]
        e2 = stp[i, 2]
        if (e1 == "/") {
            pe = dwlsmv_m11_efa_psiends(e2)
            if (anyof(ind, pe[1, 1])) {
                kind[i] = 10
            }
            else {
                ablk = anyof(blk, pe[1, 1])
                zblk = anyof(blk, pe[1, 2])
                if (substr(e2, 1, 4) == "var(") {
                    kind[i] = (ablk ? 6 : 9)
                }
                else if (ablk & zblk) {
                    kind[i] = 7
                    s1[i]   = pe[1, 1]
                    s2[i]   = pe[1, 2]
                }
                else if (ablk | zblk) {
                    if (pe[2, 1] == "1" | pe[2, 2] == "1") {
                        errprintf("dwlsmv: %s is a covariance of the block with an error term\n", e2)
                        _error(3498, "dwlsmv: internal error, the block covaries with an error term")
                    }
                    kind[i] = 8
                    s1[i]   = (ablk ? pe[1, 1] : pe[1, 2])
                    ri[i]   = dwlsmv_m11_efa_pos(outf, (ablk ? pe[1, 2] : pe[1, 1]))
                }
                else {
                    kind[i] = 9
                }
            }
        }
        else if (substr(e1, 1, 1) == "/") {
            if (substr(e2, 1, 3) != "cut") {
                errprintf("dwlsmv: e(b) column %s:%s is not classified\n", e1, e2)
                _error(3498, "dwlsmv: internal error, an e(b) column is not classified")
            }
            kind[i] = 5
        }
        else if (anyof(ind, e1)) {
            if (anyof(blk, e2)) {
                kind[i] = 1
                s1[i]   = e2
            }
            else if (anyof(outf, e2)) {
                kind[i] = 2
            }
            else {
                errprintf("dwlsmv: e(b) column %s:%s is not classified\n", e1, e2)
                _error(3498, "dwlsmv: internal error, an e(b) column is not classified")
            }
        }
        else if (anyof(fac, e1)) {
            if (anyof(blk, e1)) {
                errprintf("dwlsmv: e(b) column %s:%s is a path into the block\n", e1, e2)
                _error(3498, "dwlsmv: internal error, a path into the block")
            }
            if (anyof(blk, e2)) {
                kind[i] = 3
                s1[i]   = e2
                ri[i]   = dwlsmv_m11_efa_pos(outf, e1)
            }
            else {
                kind[i] = 4
            }
        }
        else {
            errprintf("dwlsmv: e(b) column %s:%s is not classified\n", e1, e2)
            _error(3498, "dwlsmv: internal error, an e(b) column is not classified")
        }
    }
    return(kind)
}

real scalar dwlsmv_m11_efa_se(string scalar bn, string scalar vn, string scalar canon,
                              string scalar rbn, string scalar lamn, string scalar phin,
                              string scalar vrn, string scalar efalist)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_statmap vector maps
    string rowvector lines, fac, ind, lab, blk, outf, bi
    string colvector s1, s2
    string matrix stp, rst
    real rowvector b, rb, isb
    real matrix A, A1, L, Phi, Vu, ACOVu, Vs, Vg, Ds, R, J0, Jm, Jf, Minv, Mm, Pi, DE, H, Yt, DB, DP
    real matrix Brot, Prot, o
    real colvector kind, ri, rmap, rkind, tcol, acol, uc, pidx, cidx, sel, oth, vals, w, ix, theta, c38
    real scalar i, j, k, l, g, c, q, t, m, no, p, nth, na, nr, nb, nstar, eps, ok, ratio, cnd, chart
    real scalar mc
    pointer() scalar pJ, pH

    st_local("rot_anchors", "")
    st    = *findexternal("dwlsmv_m11_st")
    lines = select(tokens(canon, ";"), tokens(canon, ";") :!= ";")
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    lab   = tokens(efalist)
    b     = st_matrix(bn)
    stp   = st_matrixcolstripe(bn)
    rb    = st_matrix(rbn)
    rst   = st_matrixcolstripe(rbn)
    eps   = strtoreal(st_local("rot_eps"))
    L     = st_matrix(lamn)
    Phi   = st_matrix(phin)
    nb    = cols(b)
    nr    = cols(rb)

    // the block (the factors of efa(), in the factor line's order) and the outside factors
    isb = J(1, cols(fac), 0)
    for (k = 1; k <= cols(fac); k++) {
        isb[k] = anyof(lab, fac[k])
    }
    // select() returns 0 x 0 when nothing is selected (seen 2026-12-07 at m = 1, a pure block):
    // keep both as row vectors
    blk  = J(1, 0, "")
    outf = J(1, 0, "")
    for (k = 1; k <= cols(fac); k++) {
        if (isb[k]) {
            blk = blk, fac[k]
        }
        else {
            outf = outf, fac[k]
        }
    }
    m    = cols(blk)
    no   = cols(outf)
    if (m < 1) {
        _error(3498, "dwlsmv: internal error, the EFA block has no factor (efa_se)")
    }
    if (cols(L) != m | rows(Phi) != m | cols(Phi) != m | missing(eps) | rows(stp) != nb | rows(rst) != nr) {
        _error("dwlsmv: internal error, the rotated solution does not conform (efa_se)")
    }

    // every column of bn by class; the block items (a loading row on the first block factor), in the
    // indicator line's order
    kind = dwlsmv_m11_efa_se_kind(stp, ind, fac, blk, outf, s1, s2, ri)
    bi   = J(1, 0, "")
    for (j = 1; j <= cols(ind); j++) {
        if (any((kind :== 1) :& (stp[., 1] :== ind[j]) :& (s1 :== blk[1]))) {
            bi = bi, ind[j]
        }
    }
    p = cols(bi)
    if (rows(L) != p | p < m) {
        _error("dwlsmv: internal error, the rotated solution does not conform (efa_se)")
    }

    // the unrotated A (Phi = I) from bn's block loadings, as dwlsmv_m11_efa_rotate() reads it
    A = J(p, m, .)
    for (i = 1; i <= nb; i++) {
        if (kind[i] == 1) {
            j = dwlsmv_m11_efa_pos(bi, stp[i, 1])
            k = dwlsmv_m11_efa_pos(blk, s1[i])
            if (j > 0 & k > 0) {
                A[j, k] = b[i]
            }
        }
    }
    if (missing(A)) {
        _error("dwlsmv: internal error, a loading of the EFA block is not in e(b) (efa_se)")
    }

    // each rbn column is a bn column of the same name (the rotated e(b) renames nothing)
    rmap  = J(nr, 1, .)
    rkind = J(nr, 1, .)
    for (c = 1; c <= nr; c++) {
        ix = selectindex((stp[., 1] :== rst[c, 1]) :& (stp[., 2] :== rst[c, 2]))
        if (length(ix) != 1) {
            _error("dwlsmv: internal error, a rotated column is not a column of the fit (efa_se)")
        }
        rmap[c]  = ix
        rkind[c] = kind[ix]
        if (kind[ix] == 6) {
            _error("dwlsmv: internal error, a block variance is in the rotated e(b) (efa_se)")
        }
    }

    // ---- theta_u = (tau, a) by name --------------------------------------------------
    tcol = selectindex(kind :== 5)
    nth  = rows(tcol)
    acol = J(0, 1, .)
    for (j = 1; j <= m; j++) {
        for (i = j; i <= p; i++) {
            ix = selectindex((kind :== 1) :& (stp[., 1] :== bi[i]) :& (stp[., 2] :== blk[j]))
            if (length(ix) != 1) {
                _error("dwlsmv: internal error, a free loading is not unique in e(b) (efa_se)")
            }
            acol = acol \ ix
        }
    }
    na    = rows(acol)
    uc    = tcol \ acol
    nstar = nth + p * m + m * (m - 1) / 2

    // ---- the permutation from theta* to the posted rotated e(b), for the core columns -------
    pidx = J(nr, 1, 0)
    for (c = 1; c <= nr; c++) {
        mc = rmap[c]
        if (kind[mc] == 5) {
            pidx[c] = selectindex(tcol :== mc)
        }
        else if (kind[mc] == 1) {
            j = dwlsmv_m11_efa_pos(bi, rst[c, 1])
            k = dwlsmv_m11_efa_pos(lab, rst[c, 2])
            if (j == 0 | k == 0) {
                _error("dwlsmv: internal error, a rotated loading is not in the block (efa_se)")
            }
            pidx[c] = nth + (k - 1) * p + j
        }
        else if (kind[mc] == 7) {
            j = dwlsmv_m11_efa_pos(lab, s1[mc])
            k = dwlsmv_m11_efa_pos(lab, s2[mc])
            if (j == 0 | k == 0) {
                _error("dwlsmv: internal error, a factor correlation is not in efa() (efa_se)")
            }
            pidx[c] = nth + p * m + dwlsmv_rotse_phidx(j, k, m)
        }
    }
    cidx = selectindex(pidx :> 0)
    if (rows(cidx) != nstar) {
        _error("dwlsmv: internal error, the rotated e(b) has the wrong size (efa_se)")
    }
    if (any(sort(pidx[cidx], 1) :!= (1::nstar))) {
        _error("dwlsmv: internal error, the rotated e(b) is not a permutation of theta* (efa_se)")
    }

    // ---- the echelon table: bn's column i is table row i -----------------------------------
    par  = dwls_identify(subinstr(canon, ";", char(10)), st.map)
    maps = st.map
    if (par.nall != nb) {
        _error("dwlsmv: internal error, the echelon table differs from e(b) (efa_se)")
    }
    for (i = 1; i <= nb; i++) {
        if ((par.ptype[i] == 4) != (kind[i] == 5)) {
            _error("dwlsmv: internal error, the thresholds differ from e(b)'s (efa_se)")
        }
    }
    if (rows(select(par.fidx, par.free :== 1)) != par.npar) {
        _error("dwlsmv: internal error, the free rows of the table (efa_se)")
    }
    Vu = st_matrix(vn)
    if (rows(Vu) != nb | cols(Vu) != nb) {
        _error("dwlsmv: internal error, the unrotated e(V) does not match e(b) (efa_se)")
    }

    // ---- the chart re-check at theta-hat, before any rotated quantity -----------------------
    theta = J(par.npar, 1, .)
    for (i = 1; i <= nb; i++) {
        if (par.free[i]) {
            theta[par.fidx[i]] = b[i]
        }
    }
    DE = dwls_delta(theta, par, maps)
    w  = 1 :/ diagonal(st.Gamma)
    if (missing(DE) | missing(w) | missing(theta)) {
        return(2)
    }
    if (any(w :<= 0)) {
        return(2)
    }
    A1    = A[|1, 1 \ m, m|]
    chart = dwlsmv_m11_efa_chart(DE, w, A1)
    if (chart == 6) {
        st_local("rot_anchors", invtokens(bi[1..m]))
        return(6)
    }
    if (chart == 1) {
        return(1)
    }

    // A3.4: a missing value in the unrotated covariance (a singular bread) means no SEs
    if (missing(Vu)) {
        return(3)
    }
    ACOVu = Vu[uc, uc]

    // ---- Delta* at the rotated point, RS7 route 1, over every free rotated column ---------
    // the rotated value of every row of the table: rbn's by name, the block's variances (fixed) bn's
    vals = b'
    for (c = 1; c <= nr; c++) {
        vals[rmap[c]] = rb[c]
    }
    sel = selectindex(par.ptype :== 4)
    for (k = 1; k <= m; k++) {
        for (j = 1; j <= p; j++) {
            ix = selectindex((kind :== 1) :& (stp[., 1] :== bi[j]) :& (stp[., 2] :== lab[k]))
            if (length(ix) != 1) {
                _error("dwlsmv: internal error, a loading row is not unique in the table (efa_se)")
            }
            sel = sel \ ix
        }
    }
    for (l = 1; l <= m - 1; l++) {
        for (k = l + 1; k <= m; k++) {
            ix = selectindex((kind :== 7) :& (((s1 :== lab[l]) :& (s2 :== lab[k])) :|
                                              ((s1 :== lab[k]) :& (s2 :== lab[l]))))
            if (length(ix) != 1) {
                _error("dwlsmv: internal error, a factor covariance row is not unique in the table (efa_se)")
            }
            sel = sel \ ix
        }
    }
    oth = selectindex((par.free :== 1) :& ((kind :== 2) :| (kind :== 3) :| (kind :== 4) :|
                                           (kind :== 8) :| (kind :== 9) :| (kind :== 10)))
    sel = sel \ oth
    if (rows(sel) != par.npar + m * (m - 1)) {
        _error("dwlsmv: internal error, Delta* does not have n_u + m(m-1) columns (efa_se)")
    }
    Ds = dwlsmv_delta_cols(vals, par, st.map, sel)
    R  = (J(m * (m - 1), nth, 0), dwlsmv_rotse_R(L, Phi, eps), J(m * (m - 1), rows(oth), 0))
    if (missing(Ds) | missing(R)) {
        return(2)
    }

    // ---- A3.2: the rank cut on W^1/2 Delta* Z, and the condition number ------------------
    ok = dwlsmv_rotse_rank(Ds, w, R, ratio, cnd)
    st_local("rot_cond", strofreal(cnd, "%21.0g"))
    if (!ok) {
        return(1)
    }

    // ---- the core block: release A's chain on (tau, a) -------------------------------------
    Vs = dwlsmv_rotse(A, L, Phi, eps, nth, ACOVu, J0)
    if (missing(Vs)) {
        return(2)
    }

    // ---- the rows of J for the whole rotated e(b) -----------------------------------------
    Minv = dwlsmv_rotse_minv(A, L)
    Mm   = luinv(Minv)
    Pi   = luinv(Phi)
    H    = dwlsmv_m11_efa_se_H(A, L, Phi, eps)
    if (missing(Minv) | missing(Mm) | missing(Pi) | missing(H)) {
        return(2)
    }
    Jf = dwlsmv_rotse_jfull(J0, nth)
    Jm = J(nr, nb, 0)
    for (c = 1; c <= nr; c++) {
        mc = rmap[c]
        if (pidx[c] > 0) {
            Jm[c, uc'] = Jf[pidx[c], .]
        }
        else if (kind[mc] == 2 | kind[mc] == 4 | kind[mc] == 9 | kind[mc] == 10) {
            Jm[c, mc] = 1
        }
    }

    // B_oe* and Psi_oe*: the rotated paths and covariances as the posted values (B*, Psi*)
    c38 = selectindex((rkind :== 3) :| (rkind :== 8))
    if (rows(c38) > 0) {
        Brot = J(no, m, 0)
        Prot = J(m, no, 0)
        for (q = 1; q <= rows(c38); q++) {
            c  = c38[q]
            mc = rmap[c]
            l  = dwlsmv_m11_efa_pos(lab, s1[mc])
            g  = ri[mc]
            if (l == 0 | g == 0) {
                _error("dwlsmv: internal error, a path or covariance of the block is not placed (efa_se)")
            }
            if (kind[mc] == 3) {
                Brot[g, l] = rb[c]
            }
            else {
                Prot[l, g] = rb[c]
            }
        }
        // the direct terms: d B*[g,l] / d B^E[g,k] = (T')^-1 [k,l], d Psi*[l,g] / d Psi^E[g,k] = T'[l,k]
        for (q = 1; q <= rows(c38); q++) {
            c  = c38[q]
            mc = rmap[c]
            l  = dwlsmv_m11_efa_pos(lab, s1[mc])
            g  = ri[mc]
            for (k = 1; k <= m; k++) {
                if (kind[mc] == 3) {
                    ix = selectindex((kind :== 3) :& (ri :== g) :& (s1 :== blk[k]))
                    if (length(ix) == 1) {
                        Jm[c, ix] = Minv[k, l]
                    }
                }
                else {
                    ix = selectindex((kind :== 8) :& (ri :== g) :& (s1 :== blk[k]))
                    if (length(ix) == 1) {
                        Jm[c, ix] = Mm[l, k]
                    }
                }
            }
        }
        // the a columns, through Y: dY = -H da, one column t at a time
        o = dwlsmv_rotse_off(m)
        for (t = 1; t <= na; t++) {
            Yt = J(m, m, 0)
            for (q = 1; q <= rows(o); q++) {
                Yt[o[q, 1], o[q, 2]] = -H[q, t]
            }
            DB = -(Brot * Yt') * Pi
            DP = (Prot' * Pi) * Yt
            for (q = 1; q <= rows(c38); q++) {
                c  = c38[q]
                mc = rmap[c]
                l  = dwlsmv_m11_efa_pos(lab, s1[mc])
                g  = ri[mc]
                if (kind[mc] == 3) {
                    Jm[c, acol[t]] = DB[g, l]
                }
                else {
                    Jm[c, acol[t]] = DP[g, l]
                }
            }
        }
    }

    // ---- J Vu J', symmetrized; the core block is release A's, bit for bit ------------------
    Vg = Jm * Vu * Jm'
    Vg = (Vg + Vg') / 2
    Vg[cidx, cidx] = Vs[pidx[cidx], pidx[cidx]]

    pJ = findexternal("dwlsmv_m11_efa_J")
    if (pJ != NULL) {
        *pJ = Jm
    }
    pH = findexternal("dwlsmv_m11_efa_H")
    if (pH != NULL) {
        *pH = H
    }
    st_matrix(vrn, Vg)
    st_matrixcolstripe(vrn, rst)
    st_matrixrowstripe(vrn, rst)
    return(0)
}

end
