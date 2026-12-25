*! dwlsmv -- Module 11: rotate the fitted EFA block and build its e() (0.3.0, Unit 6; release C, unit C5)
*!
*! Release C form (session 13, unit C5: the whole table) executed under StataMP 18 on 2026-12-07:
*! tests/unit/test_esem_rotate.do. The 0.3.0 form (pure block) was executed under StataMP 18 on
*! 2026-10-29: tests/unit/test_efa_surface.do.
*!
*!     void dwlsmv_m11_efa_rotate(string scalar bn, string scalar canon,
*!                                string scalar epsilon, string scalar rstarts,
*!                                string scalar newbn, string scalar lamn,
*!                                string scalar phin, string scalar efalist)
*!
*! bn is the Stata matrix dwlsmv_m11_fit() filled from the echelon fit
*! (dwlsmv_m11_efa_canon()'s text, canon): EVERY table row, fixed ones included (the echelon
*! anchors, fixed 0, and the within-block covariances, fixed 0, are columns of bn). Reads A
*! (Phi = I) from bn's block loadings, rotates it with dwlsmv_geomin(), and fills:
*!
*!     newbn  e(b), in three groups, each in bn's order: (1) every loading y:F, the block's
*!            rotated and every outside loading unchanged; (2) every other row but the block's
*!            variances: the rotated paths G:F from the block, the factor correlations
*!            /cov(F,G) of the block, the rotated covariances /cov(F,G) of a block factor
*!            with an exogenous outside factor, then every outside path, variance, covariance
*!            and residual covariance /cov(e.y1,e.y2) unchanged; (3) the thresholds /y:cutk
*!            unchanged. For a pure block that is release A's e(b) exactly: loadings, the
*!            factor correlations, thresholds. The block's variances (fixed at 1) are not
*!            posted (spec Module 12, Gate C: e(b) gains no new names). The covariance e(V) is
*!            NOT built here: dwlsmv_m11_efa_se(), called by dwlsmv.ado after this routine.
*!     lamn   e(Lambda), (block items) x m: rows the block's items in the indicator line's
*!            order, shared items included, columns the factors of efa(); for a pure block
*!            every indicator
*!     phin   e(Phi), m x m
*!
*! and the locals rot_starts, rot_converged, rot_minima, rot_atbest, rot_Q,
*! rot_gpnorm, rot_eps, rot_gap (dwlsmv_geomin()'s info, in order). Rotated
*! column k carries the k-th factor name of efa(): the rotation
*! defines columns only up to sign and order, which dwlsmv_geomin() fixes.
*!
*! The whole table (release C, derivation ES1(a); M = T', T the final dwlsmv_geomin() matrix with
*! the sign and the order applied, so Lambda = A (M)^-1, Phi = M M'): the block items' loadings
*! A (Phi = I) become A M^-1; the paths B_oe from the block to the outside factors become
*! B_oe M^-1; the covariances Psi_eo of the block with the exogenous outside factors become
*! M Psi_eo; nothing else moves (the outside loadings, a shared item's included, the outside
*! paths, variances and covariances, the thresholds, every residual covariance). A is p_e x m:
*! the items with a loading row on the block, shared items included, in the indicator line's
*! order, outside items not rows of A; key 1 of the column order counts positions among them.
*! The unrotated B_oe and Psi_oe = Psi_eo' go to dwlsmv_geomin() as key 5's data. The block is
*! the factors of efa() in the factor line's order (the order of the echelon anchors); the
*! rotated column named by the k-th name of efa() is the k-th rotated column (release A's rule).
*!
*! epsilon "" means Mplus's rule (.0001 / .001 / .01 at m = 2 / 3 / >= 4, m the block's); rstarts
*! "" means 30. dwlsmv.ado has already checked both.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

// position of x in v, 0 if absent
real scalar dwlsmv_m11_efa_pos(string rowvector v, string scalar x)
{
    real rowvector k

    k = selectindex(v :== x)
    if (length(k) == 0) {
        return(0)
    }
    return(k[1])
}

// the two ends of a psi name, "var(a)" or "cov(a,z)", with any "e." prefix removed:
// row 1 the ends, row 2 "1" where the end had the prefix (an endogenous factor's error term)
string matrix dwlsmv_m11_efa_psiends(string scalar nm)
{
    string scalar inner, a, z
    real scalar c, ea, ez

    inner = substr(nm, 5, strlen(nm) - 5)
    c     = strpos(inner, ",")
    if (c == 0) {
        a = inner
        z = inner
    }
    else {
        a = substr(inner, 1, c - 1)
        z = substr(inner, c + 1, .)
    }
    ea = (substr(a, 1, 2) == "e.")
    ez = (substr(z, 1, 2) == "e.")
    if (ea) {
        a = substr(a, 3, .)
    }
    if (ez) {
        z = substr(z, 3, .)
    }
    return((a, z \ strofreal(ea), strofreal(ez)))
}

void dwlsmv_m11_efa_rotate(string scalar bn, string scalar canon,
                           string scalar epsilon, string scalar rstarts,
                           string scalar newbn, string scalar lamn,
                           string scalar phin, string scalar efalist)
{
    string rowvector lines, fac, ind, lab, blk, outf, bi
    string colvector s1, s2
    string matrix stp, nst, pe
    string scalar e1, e2
    real rowvector b, info, nb, isb
    real colvector kind, ri
    real matrix A, L, Phi, Tb, B0, Q0, Brot, Prot
    real scalar i, j, k, g, p, m, no, eps, ns, n, ablk, zblk, kg, c1, c2

    lines = select(tokens(canon, ";"), tokens(canon, ";") :!= ";")
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    lab   = tokens(efalist)
    b     = st_matrix(bn)
    stp   = st_matrixcolstripe(bn)
    // which stage an abort came from, for dwlsmv.ado: only an abort inside
    // dwlsmv_geomin() (its arguments are already valid) is non-convergence
    st_local("rot_stage", "read")

    // the block: the factors of efa(), in the factor line's order; the outside factors: the rest
    isb = J(1, cols(fac), 0)
    for (k = 1; k <= cols(fac); k++) {
        isb[k] = anyof(lab, fac[k])
    }
    blk  = select(fac, isb)
    outf = select(fac, !isb)
    m    = cols(blk)
    no   = cols(outf)
    if (m < 1) {
        _error(3498, "dwlsmv: internal error, the EFA block has no factor")
    }

    // classify every column of bn
    //   1 block loading   2 outside loading   3 path block -> outside factor   4 other path
    //   5 threshold   6 block variance (dropped)   7 covariance of two block factors
    //   8 covariance of a block factor with an exogenous outside factor
    //   9 other variance or covariance   10 residual covariance
    // ri: kind 1 the item's row in A (filled below), 3 and 8 the outside factor's position;
    // s1, s2: the block factor name(s) of kinds 1, 3, 7, 8
    kind = J(cols(b), 1, 0)
    ri   = J(cols(b), 1, 0)
    s1   = J(cols(b), 1, "")
    s2   = J(cols(b), 1, "")
    for (i = 1; i <= cols(b); i++) {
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
                    // a block factor with an outside one: an endogenous outside factor's error term
                    // cannot covary with the block (sem refuses it, Gate C D4)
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

    // the block's items: those with a loading row on the first block factor (fixed 0 anchors are
    // rows), in the indicator line's order; A's rows are these only
    bi = J(1, 0, "")
    for (j = 1; j <= cols(ind); j++) {
        for (i = 1; i <= cols(b); i++) {
            if (kind[i] == 1) {
                if (stp[i, 1] == ind[j]) {
                    if (s1[i] == blk[1]) {
                        bi = bi, ind[j]
                    }
                }
            }
        }
    }
    p = cols(bi)

    A  = J(p, m, .)
    B0 = J(no, m, 0)
    Q0 = J(no, m, 0)
    for (i = 1; i <= cols(b); i++) {
        if (kind[i] == 1) {
            j = dwlsmv_m11_efa_pos(bi, stp[i, 1])
            k = dwlsmv_m11_efa_pos(blk, s1[i])
            if (j == 0) {
                errprintf("dwlsmv: %s loads on %s but not on %s\n", stp[i, 1], s1[i], blk[1])
                _error(3498, "dwlsmv: internal error, an item loads on some block factors only")
            }
            ri[i]   = j
            A[j, k] = b[i]
        }
        else if (kind[i] == 3) {
            B0[ri[i], dwlsmv_m11_efa_pos(blk, s1[i])] = b[i]
        }
        else if (kind[i] == 8) {
            Q0[ri[i], dwlsmv_m11_efa_pos(blk, s1[i])] = b[i]
        }
    }
    if (missing(A)) {
        _error("dwlsmv: internal error, a loading of the EFA block is not in e(b)")
    }

    // set before rotating, so dwlsmv.ado can say it if the rotation fails:
    // an indicator whose unrotated communality exceeds 1 (negative Theta)
    st_local("rot_inadm", strofreal(any(rowsum(A:^2) :> 1)))

    eps = (epsilon == "" ? (m == 2 ? 1e-4 : (m == 3 ? 1e-3 : 1e-2)) : strtoreal(epsilon))
    ns  = (rstarts == "" ? 30 : strtoreal(rstarts))
    st_local("rot_stage", "rotate")
    if (no > 0) {
        // the final T and key 5's data (the unrotated B_oe and Psi_oe); maxit missing = default
        L = dwlsmv_geomin(A, eps, ns, Phi, info, ., Tb, B0, Q0)
    }
    else {
        L = dwlsmv_geomin(A, eps, ns, Phi, info)
    }
    st_local("rot_stage", "post")

    // the paths and the covariances of the block with the outside factors, M = T'
    if (no > 0) {
        Brot = B0 * luinv(Tb')
        Prot = Tb' * Q0'
    }

    // newbn: the three groups, each in bn's order; the block's variances are dropped
    n   = 0
    nb  = J(1, cols(b), .)
    nst = J(cols(b), 2, "")
    for (g = 1; g <= 3; g++) {
        for (i = 1; i <= cols(b); i++) {
            if (kind[i] == 6) {
                continue
            }
            kg = 2
            if (kind[i] <= 2) {
                kg = 1
            }
            else if (kind[i] == 5) {
                kg = 3
            }
            if (kg != g) {
                continue
            }
            n++
            nst[n, .] = stp[i, .]
            nb[n]     = b[i]
            if (kind[i] == 1) {
                nb[n] = L[ri[i], dwlsmv_m11_efa_pos(lab, s1[i])]
            }
            else if (kind[i] == 7) {
                c1    = dwlsmv_m11_efa_pos(lab, s1[i])
                c2    = dwlsmv_m11_efa_pos(lab, s2[i])
                nb[n] = Phi[c1, c2]
            }
            else if (kind[i] == 3) {
                nb[n] = Brot[ri[i], dwlsmv_m11_efa_pos(lab, s1[i])]
            }
            else if (kind[i] == 8) {
                nb[n] = Prot[dwlsmv_m11_efa_pos(lab, s1[i]), ri[i]]
            }
        }
    }
    st_matrix(newbn, nb[1, 1..n])
    st_matrixcolstripe(newbn, nst[1..n, .])
    st_matrix(lamn, L)
    st_matrixrowstripe(lamn, (J(p, 1, ""), bi'))
    st_matrixcolstripe(lamn, (J(m, 1, ""), lab'))
    st_matrix(phin, Phi)
    st_matrixrowstripe(phin, (J(m, 1, ""), lab'))
    st_matrixcolstripe(phin, (J(m, 1, ""), lab'))

    st_local("rot_starts",    strofreal(info[1], "%21.0g"))
    st_local("rot_converged", strofreal(info[2], "%21.0g"))
    st_local("rot_minima",    strofreal(info[3], "%21.0g"))
    st_local("rot_atbest",    strofreal(info[4], "%21.0g"))
    st_local("rot_Q",         strofreal(info[5], "%21.0g"))
    st_local("rot_gpnorm",    strofreal(info[6], "%21.0g"))
    st_local("rot_eps",       strofreal(info[7], "%21.0g"))
    st_local("rot_gap",       strofreal(info[8], "%21.0g"))
}

end
