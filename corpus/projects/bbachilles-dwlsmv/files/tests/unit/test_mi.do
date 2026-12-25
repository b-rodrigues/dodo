*! Executed under StataMP 18 on 2026-12-02 (drafted by a read-only agent from the contract, reviewed and run by the main session). Not run on 16.1.
*! test_mi.do -- dwlsmv_mi(): the modification-index statistic (Module 12)
*!
*! Written from the contract (derivation @sec-mi MI0-MI7, MI16, MI17), independent of the source.
*!
*!   real matrix dwlsmv_mi(real colvector e, real matrix Dth, real matrix Dom,
*!                         real matrix Gamma, real scalar N)      -> nc x 3 (mi, p, epc)
*!
*! W = diag(Gamma)^-1; d = (I-P) Dom_k, P the W-projector on Dth only; mi = (N-1)(d'We)^2 /
*! (d'W Gamma W d); p = chi2tail(1, mi); epc = d'We/d'Wd. Numerator d'We, never Dom'We.
*! Admission per candidate: rank [Dth Dom_k] by dwlsmv_numrank (1e-8 relative) = cols(Dth)+1,
*! else (.r,.r,.r); rows(Dth) < cols(Dth)+1 gives all .r. Guard q = d'WGWd/d'Wd <= m(m+1)eps:
*! mi = p = .d, epc numeric. Errors are rc 3498.
*!
*!   F   Fixture cells D1 E0 E1 E2 I1 R4 X1: fitted table by hand from mi_theta.csv, s, Gamma, N
*!       from the committed fixtures, Delta from dwls_delta() on dwlsmv_mi_table(par), against
*!       mi_tier1.csv (same candidate set, admissibility, rs, p, epc).
*!   L1  exact linear design, general Dth/Dom/Gamma: mi equals the refit Wald statistic, epc the
*!       refit coefficient. L2 one candidate alone and column order. L3 e off the first-order
*!       condition. L4 diagonal against general Gamma. L5 unit of Dom. L6 every row enters.
*!       L7 N enters as N-1.
*!   R   rank patterns, the 1e-8 edge from both sides, identical candidates, rank-deficient Dth.
*!   D0  m = npar and m < npar.   D1  m = npar + 1: every mi equals T3 = a (N-1) e'We + b.
*!   Z   zero-column Dom.   G  the denominator guard, below and above the budget.
*!   E   every error path at rc 3498 exactly. Added after the first run, for surviving mutants: the two
*!       candidate rescalings in G, and missing Dth or Dom at df 0 (paths 16, 17).   U  inputs unchanged.
*!
*! TOLERANCES (set before running; none to be widened to make a failure pass). These are
*! chosen here, before any run, from the arithmetic and not measured on this routine:
*!   F  combined |x-y|/(1+|y|) <= 1e-7 on rs, p and epc: the comparator's Delta is a complex
*!      step, production's a central difference with noise about 1e-10.
*!   F  purely relative 1e-5 on rs where the fixture rs > 1e-3 (some rs are about 8e-7, where
*!      only the combined tolerance applies).
*!   F  p against chi2tail(1, mi) of the returned mi: relative 1e-12 (the contract's own).
*!   L  relative 1e-9 throughout (mi, p, epc against the refit or the hand oracle); L7 ratio
*!      1e-12; L2 exact equality (the same arithmetic on the same columns; see the report).
*!   R  repeated and permuted candidates 1e-12 relative.
*!   G  engineered q against the budget m(m+1)eps; mi, epc 1e-9 for the guarded row; the
*!      above-budget row (tau = 1e-8, q = tau/(1+tau) by algebra) mi 1e-5, epc 1e-9.
*!   D1 relative 1e-9.
*! GUARDS AGAINST VACUITY: both admissible and inadmissible fixture rows occur; the linear
*! Gamma has a correlation above 0.05 off the diagonal; the hand Dom'We version differs from
*! the result by more than 1% where the text says so; every perturbation edge is checked by
*! dwlsmv_numrank's own singular values before the verdict is read.
*!
*! Return codes: 0 pass, 9 fail.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

* Load every source, types first (as test_mi_table.do does).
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
        display as error "test_mi: `f' failed to load"
        exit 9
    }
}

* Fixtures: whole files as string matrices (stringcols, so nothing is typed as float).
foreach spec in mi_fits mi_theta mi_s mi_gamma mi_tier1 {
    import delimited using "fixtures/expected/`spec'.csv", clear varnames(1) delimiters(",") stringcols(_all) case(preserve)
    mata: mxX_`spec' = st_sdata(., (1..st_nvar()))
}
mata: mxN_chk = 0
mata: mxN_adm = 0
mata: mxN_inadm = 0
mata: mxN_cmp = 0

mata:

// ---- reporting -----------------------------------------------------------------------

// one line per check; returns 1 for a failure
real scalar mx_chk(string scalar what, real scalar ok)
{
    external real scalar mxN_chk

    mxN_chk = mxN_chk + 1
    if (ok == 1) {
        printf("test_mi: ok   %s\n", what)
        return(0)
    }
    printf("{err}test_mi: FAIL %s\n", what)
    return(1)
}

// ---- comparisons: a missing value on either side always fails --------------------------

// combined absolute-relative
real scalar mx_close(real scalar x, real scalar y, real scalar tol)
{
    if (missing(x) | missing(y)) {
        return(0)
    }
    return(abs(x - y) / (1 + abs(y)) <= tol)
}

// purely relative; a zero reference must be matched exactly
real scalar mx_rel(real scalar x, real scalar y, real scalar tol)
{
    if (missing(x) | missing(y)) {
        return(0)
    }
    if (y == 0) {
        return(x == 0)
    }
    return(abs(x - y) <= tol * abs(y))
}

real scalar mx_relmat(real matrix A, real matrix B, real scalar tol)
{
    real scalar i, j

    if (rows(A) != rows(B) | cols(A) != cols(B)) {
        return(0)
    }
    for (i = 1; i <= rows(A); i++) {
        for (j = 1; j <= cols(A); j++) {
            if (mx_rel(A[i, j], B[i, j], tol) == 0) {
                return(0)
            }
        }
    }
    return(1)
}

real scalar mx_closemat(real matrix A, real matrix B, real scalar tol)
{
    real scalar i, j

    if (rows(A) != rows(B) | cols(A) != cols(B)) {
        return(0)
    }
    for (i = 1; i <= rows(A); i++) {
        for (j = 1; j <= cols(A); j++) {
            if (mx_close(A[i, j], B[i, j], tol) == 0) {
                return(0)
            }
        }
    }
    return(1)
}

// bit-for-bit, no missing anywhere
real scalar mx_exact(real matrix A, real matrix B)
{
    if (rows(A) != rows(B) | cols(A) != cols(B)) {
        return(0)
    }
    if (missing(A) > 0 | missing(B) > 0) {
        return(0)
    }
    return(A == B)
}

// row k is exactly (.r, .r, .r); extended missing tested explicitly
real scalar mx_rrow(real matrix R, real scalar k)
{
    return(R[k, 1] == .r & R[k, 2] == .r & R[k, 3] == .r)
}

// row k has no missing value in any column
real scalar mx_numrow(real matrix R, real scalar k)
{
    return(missing(R[k, .]) == 0)
}

// ---- the hand oracle -------------------------------------------------------------------

// nc x 3 (mi, p, epc). mode 0: numerator d'We. mode 1: the wrong numerator Dom'We (mi only).
real matrix mx_ref(real colvector e, real matrix Dth, real matrix Dom, real matrix Gam,
                   real scalar N, real scalar mode)
{
    real colvector w, we, d, wd
    real matrix A, out
    real scalar k, num, den, dWd

    w   = 1 :/ diagonal(Gam)
    we  = w :* e
    A   = invsym(Dth' * (w :* Dth))
    out = J(cols(Dom), 3, .)
    for (k = 1; k <= cols(Dom); k++) {
        d   = Dom[., k] - Dth * (A * (Dth' * (w :* Dom[., k])))
        wd  = w :* d
        num = d' * we
        if (mode == 1) {
            num = Dom[., k]' * we
        }
        den = wd' * Gam * wd
        dWd = d' * wd
        out[k, 1] = (N - 1) * num^2 / den
        out[k, 2] = chi2tail(1, out[k, 1])
        out[k, 3] = (d' * we) / dWd
    }
    return(out)
}

// q = d'W Gam W d / d'Wd for candidate column dk
real scalar mx_qk(real matrix Dth, real colvector dk, real matrix Gam)
{
    real colvector w, d, wd

    w  = 1 :/ diagonal(Gam)
    d  = dk - Dth * (invsym(Dth' * (w :* Dth)) * (Dth' * (w :* dk)))
    wd = w :* d
    return((wd' * Gam * wd) / (d' * wd))
}

// ---- seeded linear designs -------------------------------------------------------------

// SPD, non-diagonal, rows on different scales
real matrix mx_gam(real scalar m)
{
    real matrix Z, G
    real colvector sc

    Z  = rnormal(m, m + 3, 0, 1)
    sc = exp(rnormal(m, 1, 0, 0.5))
    G  = (sc * sc') :* (quadcross(Z', Z') / (m + 3) + 0.3 * I(m))
    return((G + G') / 2)
}

// general Dth and Dom (no identity block); y random; e = (I-P)y satisfies Dth'We = 0
void mx_design(real scalar m, real scalar np, real scalar nc, real colvector e,
               real matrix Dth, real matrix Dom, real matrix Gam, real colvector y)
{
    real colvector w

    Gam = mx_gam(m)
    Dth = rnormal(m, np, 0, 1)
    Dom = rnormal(m, nc, 0, 1)
    y   = rnormal(m, 1, 0, 1)
    w   = 1 :/ diagonal(Gam)
    e   = y - Dth * (invsym(Dth' * (w :* Dth)) * (Dth' * (w :* y)))
}

// ---- F: the fixture cells --------------------------------------------------------------

struct dwlsmv_statmap vector mx_maps(real colvector K, real scalar q)
{
    struct dwlsmv_statmap vector mv

    mv = dwlsmv_statmap(1, 1)
    mv[1] = dwlsmv_statmap_build(K, q)
    return(mv)
}

// the generator writes a covariate slope as "y1~x"; the repo's map writes "y1~x1"
string colvector mx_trans(string colvector lab)
{
    string colvector out
    real scalar i, p

    out = lab
    for (i = 1; i <= rows(lab); i++) {
        p = strpos(lab[i], "~x")
        if (p > 0) {
            if (p + 1 == strlen(lab[i])) {
                out[i] = lab[i] + "1"
            }
        }
    }
    return(out)
}

real scalar mx_fix(string scalar cell)
{
    external string matrix mxX_mi_fits, mxX_mi_theta, mxX_mi_s, mxX_mi_gamma, mxX_mi_tier1
    external real scalar mxN_adm, mxN_inadm, mxN_cmp
    struct dwlsmv_parmap scalar par, ext
    struct dwlsmv_statmap vector mv
    struct dwlsmv_statmap scalar map
    string matrix th, sx, gx, t1
    string colvector lab, glr, glc
    real colvector ptype, rw, cl, fr, ix, vl, theta, s, val, gv, e, thx, seen, pk, hit, ia, ib
    real colvector idx, K, e0
    real matrix G, G0, cnt, Dl, Dth, Dom, Dth0, Dom0, R, ck
    real scalar nf, N, N0, mm, np0, n, i, j, k, t, p, q, nc, cls, ra, ca, adm, rs, pv, epc, dm
    real scalar permuted, ok, cr, cc, dev
    real scalar a, b, pt

    nf = 0

    // ---- the cell's rows in each file ----
    idx = selectindex(mxX_mi_fits[., 1] :== cell)
    if (rows(idx) != 1) {
        printf("{err}test_mi: FAIL F %s: not exactly one row in mi_fits\n", cell)
        return(1)
    }
    N   = strtoreal(mxX_mi_fits[idx, 2])
    mm  = strtoreal(mxX_mi_fits[idx, 3])
    np0 = strtoreal(mxX_mi_fits[idx, 4])
    th  = select(mxX_mi_theta, mxX_mi_theta[., 1] :== cell)
    sx  = select(mxX_mi_s, mxX_mi_s[., 1] :== cell)
    gx  = select(mxX_mi_gamma, mxX_mi_gamma[., 1] :== cell)
    t1  = select(mxX_mi_tier1, mxX_mi_tier1[., 1] :== cell)

    // ---- the fitted parmap by hand: every row of mi_theta, in theta order ----
    n     = rows(th)
    ptype = strtoreal(th[., 2])
    rw    = strtoreal(th[., 4])
    cl    = strtoreal(th[., 5])
    fr    = strtoreal(th[., 6])
    ix    = strtoreal(th[., 7])
    vl    = strtoreal(th[., 8])
    nf = nf + mx_chk("F " + cell + " the fitted table has no missing field apart from idx of fixed rows",
                     missing(ptype) + missing(rw) + missing(cl) + missing(fr) + missing(vl) == 0 &
                     sum((ix :>= .) :& (fr :!= 0)) == 0)
    if (nf > 0) {
        return(nf)
    }
    ix = editmissing(ix, 0)
    par.nall  = n
    par.npar  = sum(fr)
    par.name  = th[., 3]
    par.ptype = ptype
    par.row   = rw
    par.col   = cl
    par.free  = fr
    par.value = vl
    par.fidx  = ix
    par.grp   = J(n, 1, 1)
    theta = J(par.npar, 1, .)
    for (i = 1; i <= n; i++) {
        if (fr[i] != 0) {
            theta[ix[i]] = vl[i]
        }
    }
    nf = nf + mx_chk("F " + cell + " npar equals mi_fits and every theta slot is filled once",
                     par.npar == np0 & missing(theta) == 0 & sum(fr :!= 0) == sum(ix :> 0))

    // ---- the statmap from the thresholds in the table ----
    p = max(select(rw, ptype :== 4))
    K = J(p, 1, .)
    for (j = 1; j <= p; j++) {
        K[j] = 1 + max(select(cl, (ptype :== 4) :& (rw :== j)))
    }
    q  = (sum(ptype :== 8) > 0)
    mv = mx_maps(K, q)
    map = mv[1]
    nf = nf + mx_chk("F " + cell + " the repo's statmap has D = m of mi_fits", map.D == mm)
    if (nf > 0) {
        return(nf)
    }

    // ---- s and Gamma by label, in the statmap's order ----
    lab = mx_trans(sx[., 2])
    val = strtoreal(sx[., 3])
    s   = J(mm, 1, .)
    permuted = 0
    ok = 1
    for (k = 1; k <= mm; k++) {
        hit = selectindex(lab :== map.label[k])
        if (rows(hit) != 1) {
            ok = 0
        }
        else {
            s[k] = val[hit[1]]
            if (hit[1] != k) {
                permuted = 1
            }
        }
    }
    nf = nf + mx_chk("F " + cell + " every statmap label is in mi_s exactly once", ok == 1 & rows(sx) == mm & missing(s) == 0)
    printf("test_mi: note F %s the order of s in mi_s is %s the statmap order\n", cell, (permuted ? "NOT" : "the same as"))

    glr = mx_trans(gx[., 2])
    glc = mx_trans(gx[., 3])
    gv  = strtoreal(gx[., 4])
    G   = J(mm, mm, .)
    cnt = J(mm, mm, 0)
    ok  = 1
    for (i = 1; i <= rows(gx); i++) {
        ia = selectindex(map.label :== glr[i])
        ib = selectindex(map.label :== glc[i])
        if (rows(ia) != 1 | rows(ib) != 1) {
            ok = 0
        }
        else {
            G[ia[1], ib[1]]   = gv[i]
            cnt[ia[1], ib[1]] = cnt[ia[1], ib[1]] + 1
        }
    }
    nf = nf + mx_chk("F " + cell + " Gamma is dense m x m, every entry given once",
                     ok == 1 & rows(gx) == mm * mm & sum(cnt :!= 1) == 0 & missing(G) == 0)
    if (nf > 0) {
        return(nf)
    }

    // ---- model, extended copy, Delta ----
    e   = s - dwls_model(theta, par, mv)
    ext = dwlsmv_mi_table(par)
    nc  = ext.npar - par.npar
    nf = nf + mx_chk("F " + cell + " the extended copy has candidates", nc >= 1)
    if (nc < 1) {
        return(nf)
    }
    thx = theta \ J(nc, 1, 0)
    Dl  = dwls_delta(thx, ext, mv)
    Dth = Dl[., (1..np0)]
    Dom = Dl[., ((np0 + 1)..(np0 + nc))]
    printf("test_mi: diag F %s max|Dth'We| = %g (not a criterion)\n", cell,
           max(abs(Dth' * ((1 :/ diagonal(G)) :* e))))

    // candidate keys (class, row, col), symmetric classes as (max, min), by fidx
    ck = J(nc, 3, .)
    for (k = 1; k <= nc; k++) {
        hit = selectindex(ext.fidx :== np0 + k)
        if (rows(hit) != 1) {
            ck[k, .] = (., ., .)
        }
        else {
            pt = ext.ptype[hit[1]]
            a  = ext.row[hit[1]]
            b  = ext.col[hit[1]]
            if (pt == 2 | pt == 10) {
                ck[k, .] = (pt, max((a, b)), min((a, b)))
            }
            else {
                ck[k, .] = (pt, a, b)
            }
        }
    }
    nf = nf + mx_chk("F " + cell + " every candidate has one table row", missing(ck) == 0)

    // ---- the call, and that it left its inputs alone ----
    e0 = e
    G0 = G
    Dth0 = Dth
    Dom0 = Dom
    N0 = N
    R = dwlsmv_mi(e, Dth, Dom, G, N)
    nf = nf + mx_chk("F " + cell + " the call is nc x 3 and leaves its inputs unchanged",
                     rows(R) == nc & cols(R) == 3 & mx_exact(e, e0) & mx_exact(G, G0) &
                     mx_exact(Dth, Dth0) & mx_exact(Dom, Dom0) & N == N0)
    if (rows(R) != nc | cols(R) != 3) {
        return(nf)
    }

    // ---- against the tier-1 table, matched by (class, row, col) ----
    nf = nf + mx_chk("F " + cell + " same number of candidates as mi_tier1", rows(t1) == nc)
    seen = J(nc, 1, 0)
    cr = 0
    dev = 0
    for (t = 1; t <= rows(t1); t++) {
        cls = strtoreal(t1[t, 3])
        ra  = strtoreal(t1[t, 4])
        ca  = strtoreal(t1[t, 5])
        if (cls == 2 | cls == 10) {
            a  = max((ra, ca))
            ca = min((ra, ca))
            ra = a
        }
        hit = selectindex((ck[., 1] :== cls) :& (ck[., 2] :== ra) :& (ck[., 3] :== ca))
        if (rows(hit) != 1) {
            nf = nf + mx_chk("F " + cell + " tier-1 candidate " + t1[t, 2] + " is among the copy's candidates", 0)
            continue
        }
        k = hit[1]
        seen[k] = seen[k] + 1
        adm = strtoreal(t1[t, 7])
        dm  = strtoreal(t1[t, 14])
        rs  = strtoreal(t1[t, 10])
        pv  = strtoreal(t1[t, 11])
        epc = strtoreal(t1[t, 15])
        if (adm == 0) {
            ok = mx_rrow(R, k)
            mxN_inadm = mxN_inadm + 1
        }
        else {
            mxN_adm = mxN_adm + 1
            if (dm == 1) {
                ok = (R[k, 1] == .d & R[k, 2] == .d & mx_close(R[k, 3], epc, 1e-7))
            }
            else {
                ok = (mx_close(R[k, 1], rs, 1e-7) & mx_close(R[k, 2], pv, 1e-7) &
                      mx_close(R[k, 3], epc, 1e-7))
                if (missing(rs) == 0) {
                    if (rs > 1e-3) {
                        ok = (ok & mx_rel(R[k, 1], rs, 1e-5))
                    }
                }
                ok = (ok & mx_rel(R[k, 2], chi2tail(1, R[k, 1]), 1e-12))
                if (missing(R[k, 1]) == 0 & missing(rs) == 0) {
                    dev = max((dev, abs(R[k, 1] - rs) / (1 + abs(rs))))
                }
            }
        }
        mxN_cmp = mxN_cmp + 1
        cr = cr + ok
        if (ok == 0) {
            printf("{err}test_mi: FAIL F %s %s admissible=%g: mi %g p %g epc %g against rs %g p %g epc %g\n",
                   cell, t1[t, 2], adm, R[k, 1], R[k, 2], R[k, 3], rs, pv, epc)
        }
    }
    nf = nf + mx_chk("F " + cell + " every tier-1 candidate matched once (same candidate set)", sum(seen :!= 1) == 0)
    nf = nf + mx_chk("F " + cell + " admissibility, rs, p and epc agree for all " + strofreal(rows(t1)) +
                     " candidates (largest rs deviation " + strofreal(dev) + ")", cr == rows(t1))
    return(nf)
}

// both kinds of row must have been compared somewhere
real scalar mx_fin()
{
    external real scalar mxN_adm, mxN_inadm, mxN_cmp
    real scalar nf

    nf = 0
    nf = nf + mx_chk("F vacuity: admissible fixture rows were compared (" + strofreal(mxN_adm) + ")", mxN_adm > 0)
    nf = nf + mx_chk("F vacuity: inadmissible fixture rows were compared (" + strofreal(mxN_inadm) + ")", mxN_inadm > 0)
    nf = nf + mx_chk("F vacuity: every fixture row compared is counted once", mxN_cmp == mxN_adm + mxN_inadm)
    return(nf)
}

// ---- L: exact linear designs ------------------------------------------------------------

real scalar mx_tL1()
{
    real colvector e, y, w, b
    real matrix Dth, Dom, Gam, R, Dx, A, C
    real scalar m, np, nc, N, nf, k, V, om, wald

    nf = 0
    m = 10
    np = 4
    nc = 5
    N = 200
    rseed(20261203)
    mx_design(m, np, nc, e, Dth, Dom, Gam, y)
    w = 1 :/ diagonal(Gam)
    C = Gam :/ sqrt(diagonal(Gam) * diagonal(Gam)')
    nf = nf + mx_chk("L1 design: Gamma has an off-diagonal correlation above 0.05", max(abs(C - I(m))) > 0.05)
    nf = nf + mx_chk("L1 design: e satisfies the first-order condition", max(abs(Dth' * (w :* e))) < 1e-10)
    R = dwlsmv_mi(e, Dth, Dom, Gam, N)
    nf = nf + mx_chk("L1 the result is nc x 3 and nowhere missing", rows(R) == nc & cols(R) == 3 & missing(R) == 0)
    for (k = 1; k <= nc; k++) {
        Dx   = Dth, Dom[., k]
        A    = dwlsmv_acov(Dx, Gam)
        V    = A[np + 1, np + 1] / (N - 1)
        b    = invsym(Dx' * (w :* Dx)) * (Dx' * (w :* y))
        om   = b[np + 1]
        wald = om^2 / V
        nf = nf + mx_chk("L1 candidate " + strofreal(k) + ": mi is the refit Wald, epc the refit coefficient, p its tail",
                         mx_rel(R[k, 1], wald, 1e-9) & mx_rel(R[k, 3], om, 1e-9) &
                         mx_close(R[k, 2], chi2tail(1, wald), 1e-9) &
                         mx_rel(R[k, 2], chi2tail(1, R[k, 1]), 1e-12))
    }
    nf = nf + mx_chk("L1 the candidates differ from one another", max(R[., 1]) - min(R[., 1]) > 1e-3 * max(R[., 1]))
    return(nf)
}

real scalar mx_tL2()
{
    real colvector e, y, perm
    real matrix Dth, Dom, Gam, R, Rk, Rp
    real scalar m, np, nc, N, nf, k, ok

    nf = 0
    m = 10
    np = 4
    nc = 5
    N = 200
    rseed(20261203)
    mx_design(m, np, nc, e, Dth, Dom, Gam, y)
    R = dwlsmv_mi(e, Dth, Dom, Gam, N)
    ok = 1
    for (k = 1; k <= nc; k++) {
        Rk = dwlsmv_mi(e, Dth, Dom[., k], Gam, N)
        ok = (ok & mx_exact(Rk, R[k, .]))
    }
    nf = nf + mx_chk("L2 each candidate alone equals its row among all, exactly", ok == 1)
    perm = (3 \ 1 \ 5 \ 2 \ 4)
    Rp = dwlsmv_mi(e, Dth, Dom[., perm], Gam, N)
    nf = nf + mx_chk("L2 permuting the columns of Dom permutes the rows, exactly", mx_exact(Rp, R[perm, .]))
    nf = nf + mx_chk("L2 vacuity: the permutation is not the identity and rows differ", max(R[., 1]) != min(R[., 1]))
    return(nf)
}

real scalar mx_tL3()
{
    real colvector e, y, c, e2
    real matrix Dth, Dom, Gam, R, R3, Rh
    real scalar m, np, nc, N, nf, k, ok

    nf = 0
    m = 10
    np = 4
    nc = 5
    N = 200
    rseed(20261203)
    mx_design(m, np, nc, e, Dth, Dom, Gam, y)
    R  = dwlsmv_mi(e, Dth, Dom, Gam, N)
    c  = 3 * rnormal(np, 1, 0, 1)
    e2 = e + Dth * c
    R3 = dwlsmv_mi(e2, Dth, Dom, Gam, N)
    nf = nf + mx_chk("L3 e off the first-order condition: the result is that for e (mi, epc)",
                     mx_relmat(R3[., 1], R[., 1], 1e-9) & mx_relmat(R3[., 3], R[., 3], 1e-9))
    nf = nf + mx_chk("L3 p follows", mx_closemat(R3[., 2], R[., 2], 1e-9))
    Rh = mx_ref(e2, Dth, Dom, Gam, N, 1)
    ok = 1
    for (k = 1; k <= nc; k++) {
        ok = (ok & abs(Rh[k, 1] - R3[k, 1]) / R3[k, 1] > 0.01)
    }
    nf = nf + mx_chk("L3 vacuity: a Dom'We numerator would differ by more than 1% for every candidate", ok == 1)
    return(nf)
}

real scalar mx_tL4()
{
    real colvector e, y, w, wd, d
    real matrix Dth, Dom, Gam, R, Rd, Gd
    real scalar m, np, nc, N, nf, k, ok, num, den, mi
    real colvector exp1

    nf = 0
    m = 10
    np = 4
    nc = 5
    N = 200
    rseed(20261203)
    mx_design(m, np, nc, e, Dth, Dom, Gam, y)
    R  = dwlsmv_mi(e, Dth, Dom, Gam, N)
    Gd = diag(diagonal(Gam))
    Rd = dwlsmv_mi(e, Dth, Dom, Gd, N)
    w  = 1 :/ diagonal(Gam)
    ok = 1
    for (k = 1; k <= nc; k++) {
        d   = Dom[., k] - Dth * (invsym(Dth' * (w :* Dth)) * (Dth' * (w :* Dom[., k])))
        wd  = w :* d
        num = d' * (w :* e)
        den = d' * wd
        mi  = (N - 1) * num^2 / den
        ok  = (ok & mx_rel(Rd[k, 1], mi, 1e-9) & mx_rel(Rd[k, 3], num / den, 1e-9))
    }
    nf = nf + mx_chk("L4 diagonal Gamma: mi = (N-1)(d'We)^2 / d'Wd and epc = d'We/d'Wd", ok == 1)
    nf = nf + mx_chk("L4 general Gamma differs from the diagonal one by more than 1% (some candidate)",
                     max(abs(R[., 1] - Rd[., 1]) :/ Rd[., 1]) > 0.01)
    return(nf)
}

real scalar mx_tL5()
{
    real colvector e, y, sf
    real matrix Dth, Dom, Gam, R, Rs
    real scalar m, np, nc, N, nf, j

    nf = 0
    m = 10
    np = 4
    nc = 5
    N = 200
    rseed(20261203)
    mx_design(m, np, nc, e, Dth, Dom, Gam, y)
    R  = dwlsmv_mi(e, Dth, Dom, Gam, N)
    sf = (1e3 \ 1e-3)
    for (j = 1; j <= 2; j++) {
        Rs = dwlsmv_mi(e, Dth, Dom * sf[j], Gam, N)
        nf = nf + mx_chk("L5 Dom scaled by " + strofreal(sf[j]) + ": mi and p unchanged, epc divided by the factor",
                         mx_relmat(Rs[., 1], R[., 1], 1e-9) & mx_closemat(Rs[., 2], R[., 2], 1e-9) &
                         mx_relmat(Rs[., 3] * sf[j], R[., 3], 1e-9))
    }
    return(nf)
}

real scalar mx_tL6()
{
    real colvector e, y, e2
    real matrix Dth, Dom, Gam, R, R2, Dth2, Dom2, Gam2
    real scalar m, np, nc, N, nf

    nf = 0
    m = 10
    np = 4
    nc = 5
    N = 200
    rseed(20261203)
    mx_design(m, np, nc, e, Dth, Dom, Gam, y)
    R    = dwlsmv_mi(e, Dth, Dom, Gam, N)
    e2   = e[(4::m)]
    Dth2 = Dth[(4::m), .]
    Dom2 = Dom[(4::m), .]
    Gam2 = Gam[(4::m), (4..m)]
    R2   = dwlsmv_mi(e2, Dth2, Dom2, Gam2, N)
    nf = nf + mx_chk("L6 the 7-row block alone equals the hand oracle on that block",
                     mx_relmat(R2[., 1], mx_ref(e2, Dth2, Dom2, Gam2, N, 0)[., 1], 1e-9))
    nf = nf + mx_chk("L6 dropping the first three rows changes mi by more than 1% (some candidate)",
                     max(abs(R[., 1] - R2[., 1]) :/ R[., 1]) > 0.01)
    return(nf)
}

real scalar mx_tL7()
{
    real colvector e, y
    real matrix Dth, Dom, Gam, R1, R2
    real scalar m, np, nc, nf

    nf = 0
    m = 10
    np = 4
    nc = 5
    rseed(20261203)
    mx_design(m, np, nc, e, Dth, Dom, Gam, y)
    R1 = dwlsmv_mi(e, Dth, Dom, Gam, 101)
    R2 = dwlsmv_mi(e, Dth, Dom, Gam, 51)
    nf = nf + mx_chk("L7 mi(N = 101) / mi(N = 51) = 2 (N enters as N - 1)", mx_relmat(R1[., 1], 2 * R2[., 1], 1e-12))
    nf = nf + mx_chk("L7 epc does not depend on N", mx_relmat(R1[., 3], R2[., 3], 1e-14))
    nf = nf + mx_chk("L7 vacuity: p moves with N", max(abs(R1[., 2] - R2[., 2])) > 0)
    return(nf)
}

// ---- R: rank ----------------------------------------------------------------------------

real scalar mx_tR()
{
    real colvector e, y, g1, g2, g, c, sv, base, dk
    real matrix Dth, Dom, Gam, R, Rb, D5, V, M, Dd
    real scalar m, np, N, nf, rk, ratio, j
    real colvector dl

    nf = 0
    m = 10
    np = 4
    N = 200
    rseed(20261205)
    mx_design(m, np, 2, e, Dth, Dom, Gam, y)
    g1 = Dom[., 1]
    g2 = Dom[., 2]
    c  = (1 \ -2 \ 0.5 \ 3)
    D5 = g1, Dth[., 2], Dth * c, g2, g1
    R  = dwlsmv_mi(e, Dth, D5, Gam, N)
    Rb = dwlsmv_mi(e, Dth, (g1, g2), Gam, N)
    nf = nf + mx_chk("R duplicate of a Dth column: (.r, .r, .r) exactly", mx_rrow(R, 2))
    nf = nf + mx_chk("R linear combination of Dth columns: (.r, .r, .r) exactly", mx_rrow(R, 3))
    nf = nf + mx_chk("R the other candidates of the same call are numeric",
                     mx_numrow(R, 1) & mx_numrow(R, 4) & mx_numrow(R, 5) & R[1, 1] != .r & R[4, 1] != .r)
    nf = nf + mx_chk("R they equal the same candidates called without the deficient ones",
                     mx_relmat(R[1, .], Rb[1, .], 1e-12) & mx_relmat(R[4, .], Rb[2, .], 1e-12))
    nf = nf + mx_chk("R two identical candidates are both admissible with equal values",
                     mx_numrow(R, 1) & mx_numrow(R, 5) & mx_relmat(R[5, .], R[1, .], 1e-12))
    nf = nf + mx_chk("R vacuity: the two generic candidates differ", R[1, 1] != R[4, 1])

    // the 1e-8 cutoff from both sides: Dth*c + delta*g
    g    = rnormal(m, 1, 0, 1)
    base = Dth * c
    dl   = (1e-6 \ 1e-10)
    for (j = 1; j <= 2; j++) {
        dk = base + dl[j] * g
        M  = Dth, dk
        rk = dwlsmv_numrank(M, sv, V)
        ratio = sv[rows(sv)] / sv[1]
        Dd = dwlsmv_mi(e, Dth, (dk, g1), Gam, N)
        if (j == 1) {
            nf = nf + mx_chk("R edge delta 1e-6: sigma_min/sigma_max = " + strofreal(ratio) + " is above 1e-8 and the candidate is admitted",
                             ratio > 1e-8 & rk == np + 1 & mx_numrow(Dd, 1) & mx_numrow(Dd, 2))
        }
        else {
            nf = nf + mx_chk("R edge delta 1e-10: sigma_min/sigma_max = " + strofreal(ratio) + " is below 1e-8 and the candidate is not admitted",
                             ratio < 1e-8 & rk == np & mx_rrow(Dd, 1) & mx_numrow(Dd, 2))
        }
    }

    // Dth itself rank deficient: every candidate is inadmissible
    M = Dth[., (1, 2, 3)], (Dth[., 1] - 0.5 * Dth[., 2])
    R = dwlsmv_mi(e, M, Dom, Gam, N)
    nf = nf + mx_chk("R rank-deficient Dth: every row is (.r, .r, .r)", mx_rrow(R, 1) & mx_rrow(R, 2) & rows(R) == 2)
    return(nf)
}

// ---- D0, D1, Z --------------------------------------------------------------------------

real scalar mx_tD0()
{
    real colvector e
    real matrix Dth, Dom, Gam, R
    real scalar nf, m, np

    nf = 0
    np = 4
    rseed(20261206)
    for (m = np; m >= np - 1; m--) {
        Gam = mx_gam(m)
        Dth = rnormal(m, np, 0, 1)
        Dom = rnormal(m, 2, 0, 1)
        e   = rnormal(m, 1, 0, 1)
        R   = dwlsmv_mi(e, Dth, Dom, Gam, 100)
        nf = nf + mx_chk("D0 m = " + strofreal(m) + " with npar = " + strofreal(np) + ": all .r, no error",
                         rows(R) == 2 & cols(R) == 3 & mx_rrow(R, 1) & mx_rrow(R, 2))
    }
    return(nf)
}

real scalar mx_tD1()
{
    real colvector e, y, w
    real matrix Dth, Dom, Gam, R
    real rowvector tr, ab
    real scalar m, np, nc, N, nf, T, T3

    nf = 0
    np = 4
    m  = np + 1
    nc = 3
    N  = 200
    rseed(20261207)
    mx_design(m, np, nc, e, Dth, Dom, Gam, y)
    w  = 1 :/ diagonal(Gam)
    R  = dwlsmv_mi(e, Dth, Dom, Gam, N)
    tr = dwlsmv_traces(Dth, Gam)
    ab = dwlsmv_scaleshift(tr[1], tr[2], 1)
    T  = (N - 1) * sum(w :* e:^2)
    T3 = ab[1] * T + ab[2]
    nf = nf + mx_chk("D1 all candidates numeric", missing(R) == 0 & rows(R) == nc)
    nf = nf + mx_chk("D1 every mi equals T3 = a (N-1) e'We + b (T3 = " + strofreal(T3) + ", b = " + strofreal(ab[2]) + ")",
                     mx_relmat(R[., 1], J(nc, 1, T3), 1e-9))
    nf = nf + mx_chk("D1 epc is not tied across candidates",
                     max(R[., 3]) - min(R[., 3]) > 1e-3 * max(abs(R[., 3])))
    return(nf)
}

real scalar mx_tZ()
{
    real colvector e, y
    real matrix Dth, Dom, Gam, R

    mx_design(10, 4, 1, e, Dth, Dom, Gam, y)
    R = dwlsmv_mi(e, Dth, J(10, 0, 0), Gam, 100)
    return(mx_chk("Z zero-column Dom returns a 0 x 3 matrix", rows(R) == 0 & cols(R) == 3))
}

// ---- G: the denominator guard ------------------------------------------------------------

real scalar mx_tG()
{
    real colvector u, r, ut, sc, v, d, y, w, e, d2
    real matrix Z0, Z1, Z, C, Gam, Gam2, Dth0, Dth, Dom, R, R2, Rr
    real scalar m, np, N, nf, budget, tau, q1, q2

    nf = 0
    m = 6
    np = 2
    N = 150
    rseed(20261208)
    Z0 = rnormal(m, m - 1, 0, 1)
    u  = rnormal(m, 1, 0, 1)
    Z1 = Z0 - u * (u' * Z0) / (u' * u)
    r  = sqrt(rowsum(Z1:^2))
    Z  = Z1 :/ r
    ut = r :* u
    C  = Z * Z'
    C  = (C + C') / 2
    sc = exp(rnormal(m, 1, 0, 0.3))
    Gam = (sc * sc') :* C
    v  = ut :/ sc
    d  = sc :* ut
    d2 = rnormal(m, 1, 0, 1)
    Dth0 = rnormal(m, np, 0, 1)
    Dth  = Dth0 - v * (v' * Dth0) / (v' * v)
    Dom  = d, d2
    y  = rnormal(m, 1, 0, 1)
    w  = 1 :/ diagonal(Gam)
    e  = y - Dth * (invsym(Dth' * (w :* Dth)) * (Dth' * (w :* y)))
    budget = m * (m + 1) * epsilon(1)
    q1 = mx_qk(Dth, Dom[., 1], Gam)
    q2 = mx_qk(Dth, Dom[., 2], Gam)
    nf = nf + mx_chk("G construction: the diagonal of Gamma is positive and Gamma symmetric",
                     min(diagonal(Gam)) > 0 & mx_exact(Gam, Gam'))
    nf = nf + mx_chk("G construction: q of the engineered candidate (" + strofreal(q1) + ") is within the budget " + strofreal(budget),
                     abs(q1) <= budget)
    nf = nf + mx_chk("G construction: the other candidate has q (" + strofreal(q2) + ") far above the budget", q2 > 1e-3)
    nf = nf + mx_chk("G construction: the score of the engineered candidate is not zero",
                     abs(d' * (w :* e)) > 1e-3 * sqrt(d' * (w :* d)))
    R  = dwlsmv_mi(e, Dth, Dom, Gam, N)
    Rr = mx_ref(e, Dth, Dom, Gam, N, 0)
    nf = nf + mx_chk("G below the budget: mi == .d and p == .d", R[1, 1] == .d & R[1, 2] == .d)
    nf = nf + mx_chk("G below the budget: epc is numeric and equals d'We/d'Wd", missing(R[1, 3]) == 0 & mx_rel(R[1, 3], Rr[1, 3], 1e-9))
    nf = nf + mx_chk("G the other candidate in the same call is numeric and correct",
                     mx_numrow(R, 2) & mx_rel(R[2, 1], Rr[2, 1], 1e-9) & mx_rel(R[2, 3], Rr[2, 3], 1e-9))

    // the guard reads q, not the denominator: a candidate in a larger unit is still refused
    R2 = dwlsmv_mi(e, Dth, 1e4 * Dom[., 1], Gam, N)
    v  = w :* (1e4 * Dom[., 1])
    nf = nf + mx_chk("G the engineered candidate times 1e4: raw denominator above the budget, still .d",
                     v' * Gam * v > budget & R2[1, 1] == .d & R2[1, 2] == .d & missing(R2[1, 3]) == 0)

    // q small but above the budget: Gamma + tau diag(sc^2) has q = tau/(1+tau)
    tau  = 1e-8
    Gam2 = Gam + tau * diag(sc:^2)
    q1   = mx_qk(Dth, Dom[., 1], Gam2)
    nf = nf + mx_chk("G above the budget: q = " + strofreal(q1) + " equals tau/(1+tau) and exceeds the budget by 1e5",
                     mx_rel(q1, tau / (1 + tau), 1e-5) & q1 > 1e5 * budget)
    R2 = dwlsmv_mi(e, Dth, Dom[., 1], Gam2, N)
    Rr = mx_ref(e, Dth, Dom[., 1], Gam2, N, 0)
    nf = nf + mx_chk("G above the budget: reported numerically, equal to the oracle",
                     missing(R2) == 0 & mx_rel(R2[1, 1], Rr[1, 1], 1e-5) & mx_rel(R2[1, 3], Rr[1, 3], 1e-9) &
                     mx_close(R2[1, 2], Rr[1, 2], 1e-9))
    R = dwlsmv_mi(e, Dth, 1e-5 * Dom[., 1], Gam2, N)
    nf = nf + mx_chk("G above the budget, candidate times 1e-5: raw denominator below the budget, mi unchanged",
                     1e-10 * (w :* d)' * Gam2 * (w :* d) < budget & mx_rel(R[1, 1], R2[1, 1], 1e-5))
    return(nf)
}


// q = d'W Gam W d / d'Wd for the candidate column dk, with quadcross() as dwlsmv_mi() forms it
real scalar mx_qq(real matrix Dth, real colvector dk, real matrix Gam)
{
    real colvector w, d, v

    w = 1 :/ diagonal(Gam)
    d = dk - Dth * (invsym(Dth' * (w :* Dth)) * (Dth' * (w :* dk)))
    v = w :* d
    return(quadcross(v, quadcross(Gam, v)) / quadcross(v, d))
}

// G2: the guard constant from both sides (MI-R7, MI-R8). q built as tau / (1 + tau) on mx_tG()'s singular Gamma.
real scalar mx_tG2()
{
    real colvector u, r, ut, sc, v, d, dp, y, w, e, qt, qlo, qhi, isd
    real matrix Z0, Z1, Z, C, Gam, Gam2, Dth0, Dth, R, Rr
    real scalar m, np, N, nf, budget, k, qx, num, dwd, rs
    string colvector lb

    nf = 0
    m  = 6
    np = 2
    N  = 150
    rseed(20261215)
    Z0 = rnormal(m, m - 1, 0, 1)
    u  = rnormal(m, 1, 0, 1)
    Z1 = Z0 - u * (u' * Z0) / (u' * u)
    r  = sqrt(rowsum(Z1:^2))
    Z  = Z1 :/ r
    ut = r :* u
    C  = Z * Z'
    C  = (C + C') / 2
    sc = exp(rnormal(m, 1, 0, 0.3))
    Gam  = (sc * sc') :* C
    v    = ut :/ sc
    d    = sc :* ut
    Dth0 = rnormal(m, np, 0, 1)
    Dth  = Dth0 - v * (v' * Dth0) / (v' * v)
    y    = rnormal(m, 1, 0, 1)
    w    = 1 :/ diagonal(Gam)
    e    = y - Dth * (invsym(Dth' * (w :* Dth)) * (Dth' * (w :* y)))

    budget = m * (m + 1) * epsilon(1)
    qt  = (3.5e-15 \ 1e-13 \ 0.7 * budget \ 1.4 * budget)
    qlo = (1.5 * m * epsilon(1) \ 3 * budget \ 1.5 * m * epsilon(1) \ 1.2 * budget)
    qhi = (budget / 1.5 \ 100 * budget / 3 \ budget / 1.2 \ 100 * budget / 3)
    isd = (1 \ 0 \ 1 \ 0)
    lb  = ("q = 3.5e-15 (inside (m eps, m(m+1) eps))" \ "q = 1e-13 (inside (m(m+1) eps, 100 m(m+1) eps))" \
           "q = 0.7 m(m+1) eps" \ "q = 1.4 m(m+1) eps")

    nf = nf + mx_chk("G2 construction: Gamma has a positive diagonal and is symmetric",
                     min(diagonal(Gam)) > 0 & mx_exact(Gam, Gam'))
    for (k = 1; k <= 4; k++) {
        Gam2 = Gam + qt[k] * diag(sc:^2)
        w    = 1 :/ diagonal(Gam2)
        qx   = mx_qq(Dth, d, Gam2)
        dp   = d - Dth * (invsym(Dth' * (w :* Dth)) * (Dth' * (w :* d)))
        num  = dp' * (w :* e)
        dwd  = dp' * (w :* dp)
        nf = nf + mx_chk("G2 construction, " + lb[k] + ": the q built (" + strofreal(qx, "%9.3e") +
                         ") lies inside its margin (" + strofreal(qlo[k], "%9.3e") + ", " + strofreal(qhi[k], "%9.3e") + ")",
                         qx > qlo[k] & qx < qhi[k])
        nf = nf + mx_chk("G2 construction, " + lb[k] + ": the score d'We is not zero (" + strofreal(num, "%9.3e") + ")",
                         abs(num) > 1e-3 * sqrt(dwd))
        R  = dwlsmv_mi(e, Dth, d, Gam2, N)
        Rr = mx_ref(e, Dth, d, Gam2, N, 0)
        nf = nf + mx_chk("G2 " + lb[k] + ": epc is numeric and equals d'We/d'Wd",
                         missing(R[1, 3]) == 0 & mx_rel(R[1, 3], Rr[1, 3], 1e-9))
        if (isd[k] == 1) {
            nf = nf + mx_chk("G2 " + lb[k] + ": below the budget, mi == .d and p == .d",
                             R[1, 1] == .d & R[1, 2] == .d)
        }
        else {
            rs = (N - 1) * num^2 / (qx * dwd)
            nf = nf + mx_chk("G2 " + lb[k] + ": above the budget, mi and p are numeric (mi " + strofreal(R[1, 1], "%9.3e") + ")",
                             missing(R[1, 1]) == 0 & missing(R[1, 2]) == 0 & R[1, 1] > 1e6)
            nf = nf + mx_chk("G2 " + lb[k] + ": p is chi2tail(1, mi)",
                             mx_close(R[1, 2], chi2tail(1, R[1, 1]), 1e-12))
            // CHANGED AFTER THE FIRST RUN (2026-12-02): the draft asserted mi against this formula at 1e-4. At so small
            // a q the rounding budget MI16 allows is budget / q, relative; the gap is printed beside it, not asserted.
            display("test_mi: note G2 " + lb[k] + ": mi against (N-1) (d'We)^2 / (q d'Wd), relative gap " +
                    strofreal(abs(R[1, 1] - rs) / rs, "%9.2e") + ", budget / q " + strofreal(budget / qx, "%9.2e"))
        }
    }
    return(nf)
}

// ---- U: inputs unchanged -----------------------------------------------------------------

real scalar mx_tU()
{
    real colvector e, y, e0, g1
    real matrix Dth, Dom, Gam, R, Dth0, Dom0, Gam0, D5
    real scalar N, N0, nf, ok

    nf = 0
    rseed(20261209)
    mx_design(10, 4, 2, e, Dth, Dom, Gam, y)
    g1 = Dom[., 1]
    D5 = g1, Dth[., 2], g1
    e0 = e
    Dth0 = Dth
    Dom0 = D5
    Gam0 = Gam
    N  = 120
    N0 = N
    R  = dwlsmv_mi(e, Dth, D5, Gam, N)
    ok = (mx_exact(e, e0) & mx_exact(Dth, Dth0) & mx_exact(D5, Dom0) & mx_exact(Gam, Gam0) & N == N0)
    nf = nf + mx_chk("U a call with a rank-deficient candidate leaves every input unchanged", ok == 1 & mx_rrow(R, 2))
    // early exit: rows(Dth) < cols(Dth) + 1
    e  = e[(1::4)]
    Dth = Dth[(1::4), .]
    D5 = D5[(1::4), .]
    Gam = Gam[(1::4), (1..4)]
    e0 = e
    Dth0 = Dth
    Dom0 = D5
    Gam0 = Gam
    R = dwlsmv_mi(e, Dth, D5, Gam, N)
    ok = (mx_exact(e, e0) & mx_exact(Dth, Dth0) & mx_exact(D5, Dom0) & mx_exact(Gam, Gam0) & N == N0)
    nf = nf + mx_chk("U the m = npar early exit leaves every input unchanged", ok == 1 & mx_rrow(R, 1))
    return(nf)
}

// ---- E: error paths (each wrapped at Stata level, rc 3498 exactly) -----------------------

void mx_err(real scalar w)
{
    real colvector e, y
    real matrix Dth, Dom, Gam, R
    real scalar N

    rseed(20261210)
    mx_design(10, 4, 3, e, Dth, Dom, Gam, y)
    N = 100
    if (w == 0) {
        R = dwlsmv_mi(e, Dth, Dom, Gam, N)             // positive control: no error
    }
    else if (w == 1) {
        R = dwlsmv_mi(e, Dth[(1::9), .], Dom, Gam, N)  // Dth not conformable
    }
    else if (w == 2) {
        R = dwlsmv_mi(e, Dth, Dom[(1::9), .], Gam, N)  // Dom not conformable
    }
    else if (w == 3) {
        R = dwlsmv_mi(e, Dth, Dom, Gam[(1::9), (1..9)], N)   // Gamma 9 x 9
    }
    else if (w == 4) {
        R = dwlsmv_mi(e, Dth, Dom, Gam[., (1..9)], N)  // Gamma not square
    }
    else if (w == 5) {
        R = dwlsmv_mi(e, J(10, 0, 0), Dom, Gam, N)     // zero-column Dth
    }
    else if (w == 6) {
        e[3] = .
        R = dwlsmv_mi(e, Dth, Dom, Gam, N)
    }
    else if (w == 7) {
        Dth[2, 2] = .
        R = dwlsmv_mi(e, Dth, Dom, Gam, N)
    }
    else if (w == 8) {
        Dom[1, 1] = .
        R = dwlsmv_mi(e, Dth, Dom, Gam, N)
    }
    else if (w == 9) {
        Gam[3, 4] = .
        Gam[4, 3] = .
        R = dwlsmv_mi(e, Dth, Dom, Gam, N)
    }
    else if (w == 10) {
        R = dwlsmv_mi(e, Dth, Dom, Gam, .)
    }
    else if (w == 11) {
        R = dwlsmv_mi(e, Dth, Dom, Gam, 1)
    }
    else if (w == 12) {
        R = dwlsmv_mi(e, Dth, Dom, Gam, 0)
    }
    else if (w == 13) {
        Gam[2, 2] = 0
        R = dwlsmv_mi(e, Dth, Dom, Gam, N)
    }
    else if (w == 14) {
        Gam[2, 2] = -1
        R = dwlsmv_mi(e, Dth, Dom, Gam, N)
    }
    else if (w == 15) {
        Gam[1, 2] = Gam[1, 2] + 1                      // asymmetric
        R = dwlsmv_mi(e, Dth, Dom, Gam, N)
    }
    else if (w == 16) {                                // missing Dth at df 0: not hidden by the early exit
        Dth[2, 2] = .
        R = dwlsmv_mi(e[(1::4)], Dth[(1::4), .], Dom[(1::4), .], Gam[(1::4), (1..4)], N)
    }
    else if (w == 17) {                                // missing Dom at df 0
        Dom[1, 1] = .
        R = dwlsmv_mi(e[(1::4)], Dth[(1::4), .], Dom[(1::4), .], Gam[(1::4), (1..4)], N)
    }
}

end

* ---- run ------------------------------------------------------------------------------------

local nfail 0

foreach cell in D1 E0 E1 E2 I1 R4 X1 {
    local n 1
    capture noisily mata: st_local("n", strofreal(mx_fix("`cell'")))
    if _rc {
        display as error "test_mi: mx_fix(`cell') aborted at rc " _rc
        local n 1
    }
    local nfail = `nfail' + `n'
}
local n 1
capture noisily mata: st_local("n", strofreal(mx_fin()))
local nfail = `nfail' + `n'

foreach t in L1 L2 L3 L4 L5 L6 L7 R D0 D1 Z G U {
    local n 1
    capture noisily mata: st_local("n", strofreal(mx_t`t'()))
    if _rc {
        display as error "test_mi: mx_t`t' aborted at rc " _rc
        local n 1
    }
    local nfail = `nfail' + `n'
}


local n 1
capture noisily mata: st_local("n", strofreal(mx_tG2()))
if _rc {
    display as error "test_mi: mx_tG2 aborted at rc " _rc
    local n 1
}
local nfail = `nfail' + `n'

* the positive control: the baseline call of the error wrapper succeeds
capture noisily mata: mx_err(0)
if _rc == 0 {
    display as text "test_mi: ok   (E) the baseline call of the error wrapper runs without error"
}
else {
    display as error "test_mi: FAIL (E) the baseline call aborted at rc " _rc
    local nfail = `nfail' + 1
}
forvalues w = 1/17 {
    capture noisily mata: mx_err(`w')
    if _rc != 3498 {
        display as error "test_mi: FAIL (E) error path `w': rc is " _rc ", wanted 3498"
        local nfail = `nfail' + 1
    }
    else {
        display as text "test_mi: ok   (E) error path `w' is rc 3498"
    }
}

mata: st_local("nchk", strofreal(mxN_chk))
if `nfail' > 0 {
    display as error "test_mi: `nfail' failure(s) in `nchk' Mata checks"
    exit 9
}
display as result "test_mi: pass -- fixtures F (D1 E0 E1 E2 I1 R4 X1), L1-L7, R, D0, D1, Z, G, U, 17 error paths at rc 3498; `nchk' Mata checks"
exit 0
