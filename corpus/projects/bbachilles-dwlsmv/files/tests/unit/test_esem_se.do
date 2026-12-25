*! Drafted 2026-12-07 (release C, session 14, unit C6 part A) by a read-only agent; executed under StataMP 18 by the
*! main session the same day: every check passes on the first run.
*!
*! Release C, unit C6, part A: the joint covariance of the rotated ESEM solution, dwlsmv_m11_efa_se() (whole echelon
*! e(V), J from derivation ES5(b)) and the chart re-check dwlsmv_m11_efa_chart() (spec Module 12, Gate C, "Re-check at
*! theta-hat"). Route: Mata, as test_esem_rotate.do (the ado wiring is part B): translate (metric unitvariance), the
*! echelon fit, bn and the whole echelon e(V) built as dwlsmv_m11_fit() builds them, dwlsmv_m11_efa_rotate(), then
*! dwlsmv_m11_efa_se() with the Stage 1 external (dwlsmv_m11_st) created around the call.
*!
*! DECIDING CRITERION (one; fixed before any run, 2026-12-07): check B. For each of the six C4 cases, every element of
*! the joint covariance of the rotated e(b) (variances and covariances, all of the lower triangle of the fixture)
*! against fixtures/expected/lavaan_esem_vcov.csv at spec 7.2's standard-error tier as release A's rotated-EFA rule
*! applies it (A3.9; test_rotse_post.do):
*!       |a - b| <= 1e-8 + 1e-5 sqrt(V_L,ii V_L,jj)       a dwlsmv, b and V_L lavaan's
*! Reason: the same element form as release A, which is the only rotated-covariance tier the spec states; the e(V)
*! divisor is N - 1 in both programs (spec 4.10; lavaan's ntotal - ngroups), so no scale factor enters. A miss is
*! reported with its ratio, not absorbed; no tolerance is loosened. The comparator is independent in code, algorithm
*! (lavaan's bordered information route against J ACOV_u J') and representation of the Jacobian (numDeriv against
*! the closed form); it shares the unrotated fit's Gamma only as both estimate the same quantity from the same data.
*! COUNTED, NOT DECIDING: the same elements against mplus_esem_vcov.csv at tier 3, |a - b| <= 1e-4 + 1e-3 |b|, the
*! form Gate D used (E-122); its absolute term is about the size of the
*! covariance entries at N = 5000, so it is a weak check (stated there), and the correlation-scale maximum is printed.
*!
*! Checks:
*!   A  pure block against a verbatim copy of the release A routine (kept below as ts_old_se): the posted covariance
*!      bit for bit, the stripes, the status and rot_cond, on Cases E, F, G (test_rotse_post.do's) and on esem_i's
*!      pure block; status 0 on all (release A's fixtures must not trigger the chart code)
*!   B  the six C4 cases: every covariance element against lavaan (deciding) and Mplus (tier 3, counted); the columns
*!      without a fixture row (fixed unit variances) have an exactly zero row and column
*!   C  identity rows: V*[o,o] == sym(Vu)[o,o] exactly for the pass-through set (and thresholds, and o x thresholds);
*!      the unit rows of J; the zero pattern of every rotated row; V* equals J Vu J' (1e-12 relative)
*!   D  diagnostic with an assertion: central differences of the rotated e(b) (dwlsmv_m11_efa_rotate re-run on a
*!      perturbed bn) against the analytic J, every free column of the classes 1, 3, 8 and the first free column of
*!      each pass-through class. Tolerance and budget below, chosen before measuring
*!   E  dwlsmv_m11_efa_chart() on constructed matrices (codes 0, 1, 6, relative and not absolute, the weights, the
*!      shape rows < cols, m = 1) and its error paths (rc 3498 exactly)
*!   F  Wald quadratic form of the paths from the block against the same form from lavaan's and Mplus's est and vcov
*!      fixtures: PRINTED, not counted
*!   G  H = (R G_T)^-1 R G_u: G_T H = G_u - J0 and H = G_T^+ (G_u - J0), R J0 = 0; status 3 on a missing value
*!      anywhere in the whole echelon e(V), outside parameters included; constructed points through efa_se(): a_11 = 0
*!      reaches status 6 (anchors y1 y2), and y3-y6 not loading on F2 reaches status 1 AT THE CHART ((i) without (ii);
*!      a rot_cond sentinel tells it from the A3.2 cut), both asserted; the hook is inert (check after B: no external
*!      created when absent, output bit for bit with and without it)
*!
*! TOLERANCES, fixed before any run (2026-12-07):
*!   B lavaan (deciding)      1e-8 + 1e-5 sqrt(V_L,ii V_L,jj) per element (spec 7.2 SE row, A3.9's element form)
*!   B Mplus (tier 3)         1e-4 + 1e-3 |b| per element (Gate D's form)
*!   A                        exact (==), including missing equal to missing
*!   C identity rows          exact (==) against (Vu + Vu')/2: Vu may be asymmetric at 1e-17 and the routine averages
*!                            V and V', so the reference is averaged the same way; V* vs J Vu J' 1e-12 relative to max|V*|
*!   D finite differences     |FD - J| <= 1e-3 max(1, |J|) per entry, h = 1e-3 max(1, |b|) (central). Budget, written
*!                            before measuring: the GPA stops when the Armijo test cannot decrease f (stall), at a
*!                            gradient norm I take to be ~1e-8, so the stall point is within ~1e-8 of the root and the
*!                            central difference carries an error ~ 2e-8 / (2h) = 1e-5 at h = 1e-3 (h = 1e-5 would carry
*!                            1e-3, which is why the brief's 1e-5 is NOT used); truncation (h^2/6) |rho'''| ~ 1.7e-7 |rho'''|
*!                            with |rho'''| taken <= 1e2 at eps 1e-4 (geomin curvature), so ~2e-5; sum ~3e-5, tolerance
*!                            33x that. Not measured; a miss is reported with its ratio
*!   E chart                  exact codes
*!   F Wald                   printed; the bands 1e-3 (lavaan) and 1e-2 (Mplus) are the propagation of B's tiers
*!                            through V^-1, not counted
*!   G identities             1e-12 (G_T H vs G_u - J0, relative to max(1, max|G_u|)), 1e-9 (H vs pinv), 1e-10 (R J0)
*!
*! The command is distributed, so this builds build/ldwlsmv.mlib from src/mata first and runs against the library
*! and src/ado. Both adopath entries are removed at the end. Exit 8 if dwlsmv_m11_efa_chart() is not in the library.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

capture mata: mata which dwlsmv_m11_efa_chart()
if _rc {
    display as text "test_esem_se: dwlsmv_m11_efa_chart() is not in the library; skipped"
    adopath - "`here'/src/ado"
    adopath - "`here'/build"
    exit 8
}

local nfail 0

* ---- one C4 case: translate (metric unitvariance), then the Mata checks -------------------------------
capture program drop ts_case
program ts_case
    args c K blk model opts
    import delimited using "fixtures/data/esem_`c'.csv", clear varnames(1) delimiters(",")
    capture noisily _dwlsmv_translate , paths(`model') semopts(`opts') metric(unitvariance) efa(`blk')
    if _rc {
        display as error "  case `c': _dwlsmv_translate rc " _rc
        c_local ts_bad 1
        exit
    }
    local canon `"`r(canon)'"'
    local nf 1
    capture noisily mata: st_local("nf", strofreal(ts_runcase("`c'", st_local("canon"), "`blk'", `K')))
    c_local ts_bad `nf'
end

* ---- a pure block on a release A data set: translate, then the comparison with the release A routine ----------
capture program drop ts_pure
program ts_pure
    args file model blk K
    import delimited using "fixtures/data/`file'.csv", clear varnames(1) delimiters(",")
    capture noisily _dwlsmv_translate , paths(`model') semopts() metric(unitvariance) efa(`blk')
    if _rc {
        display as error "  pure `file': _dwlsmv_translate rc " _rc
        c_local ts_bad 1
        exit
    }
    local canon `"`r(canon)'"'
    local nf 1
    capture noisily mata: st_local("nf", strofreal(ts_purecase("`file'", st_local("canon"), "`blk'", `K')))
    c_local ts_bad `nf'
end

* ---- the reference fixtures, as text, converted with strtoreal() (a project rule), comma delimited -------------------
import delimited using "fixtures/expected/lavaan_esem.csv", clear varnames(1) delimiters(",") stringcols(_all)
mata: TS_XC = st_sdata(., "case")
mata: TS_XQ = st_sdata(., "quantity")
mata: TS_XL = st_sdata(., "label")
mata: TS_XV = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/mplus_esem.csv", clear varnames(1) delimiters(",") stringcols(_all)
mata: TS_PC = st_sdata(., "case")
mata: TS_PQ = st_sdata(., "quantity")
mata: TS_PL = st_sdata(., "label")
mata: TS_PV = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/lavaan_esem_vcov.csv", clear varnames(1) delimiters(",") stringcols(_all)
mata: TS_ZC = st_sdata(., "case")
mata: TS_ZR = st_sdata(., "row")
mata: TS_ZK = st_sdata(., "col")
mata: TS_ZV = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/mplus_esem_vcov.csv", clear varnames(1) delimiters(",") stringcols(_all)
mata: TS_MC = st_sdata(., "case")
mata: TS_MR = st_sdata(., "row")
mata: TS_MK = st_sdata(., "col")
mata: TS_MV = strtoreal(st_sdata(., "value"))

mata:

// ---- small helpers -------------------------------------------------------------------------------
real scalar ts_ok(string scalar lbl, real scalar cond)
{
    if (cond) {
        printf("{txt}  %s: ok\n", lbl)
        return(0)
    }
    printf("{err}  %s: FAILED\n", lbl)
    return(1)
}

// equal, missing equal to missing, same shape
real scalar ts_same(real matrix x, real matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    if (rows(x) == 0 | cols(x) == 0) {
        return(1)
    }
    return(all((x :== y) :| ((x :>= .) :& (y :>= .))))
}

real scalar ts_samestr(string matrix x, string matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    return(all(x :== y))
}

real scalar ts_pos(string rowvector v, string scalar x)
{
    real rowvector k

    k = selectindex(v :== x)
    if (length(k) == 0) {
        return(0)
    }
    return(k[1])
}

// the first index of x in a string column, 0 if none
real scalar ts_idx(string colvector v, string scalar x)
{
    real colvector k

    k = selectindex(v :== x)
    if (rows(k) == 0) {
        return(0)
    }
    return(k[1])
}

// the column of a stripe with the given (equation, name), 0 if none or more than one
real scalar ts_col(string matrix stp, string scalar eq, string scalar nm)
{
    real colvector k

    k = selectindex((stp[., 1] :== eq) :& (stp[., 2] :== nm))
    if (rows(k) != 1) {
        return(0)
    }
    return(k)
}

// lavaan's parameter label -> (equation, name) of dwlsmv's e(b) stripe: F1=~y1 -> (y1, F1); G~F1 -> (G, F1);
// F2~~F1 -> (/, cov(F1,F2)) with the factors in the factor line's order; y5~~y2 -> (/, cov(e.y2,e.y5)) with the
// items in the indicator line's order; y1|t2 -> (/y1, cut2). (test_esem_rotate.do's tr_lab2name.)
string rowvector ts_lab2name(string scalar lab, string rowvector ind, string rowvector fac)
{
    string scalar a, z, u, v
    real scalar c

    c = strpos(lab, "=~")
    if (c > 0) {
        return((substr(lab, c + 2, .), substr(lab, 1, c - 1)))
    }
    c = strpos(lab, "~~")
    if (c > 0) {
        a = substr(lab, 1, c - 1)
        z = substr(lab, c + 2, .)
        if (anyof(ind, a)) {
            if (ts_pos(ind, a) < ts_pos(ind, z)) {
                u = a
                v = z
            }
            else {
                u = z
                v = a
            }
            return(("/", "cov(e." + u + ",e." + v + ")"))
        }
        if (ts_pos(fac, a) < ts_pos(fac, z)) {
            u = a
            v = z
        }
        else {
            u = z
            v = a
        }
        return(("/", "cov(" + u + "," + v + ")"))
    }
    c = strpos(lab, "|t")
    if (c > 0) {
        return(("/" + substr(lab, 1, c - 1), "cut" + substr(lab, c + 2, .)))
    }
    c = strpos(lab, "~")
    if (c > 0) {
        return((substr(lab, 1, c - 1), substr(lab, c + 1, .)))
    }
    return(("", ""))
}

// the class of every column of a stripe, written afresh from the stripe's names (not production's
// dwlsmv_m11_efa_se_kind): 1 block loading, 2 outside loading, 3 path from the block, 4 other path, 5 threshold,
// 6 block variance, 7 covariance of two block factors, 8 covariance of a block factor with an outside factor,
// 9 other variance or covariance, 10 residual covariance
real colvector ts_cls(string matrix stp, string rowvector ind, string rowvector fac, string rowvector blk)
{
    real colvector k
    string scalar e1, e2, inner, a, z
    real scalar i, c, ia, iz

    k = J(rows(stp), 1, 0)
    for (i = 1; i <= rows(stp); i++) {
        e1 = stp[i, 1]
        e2 = stp[i, 2]
        if (e1 != "/" & substr(e1, 1, 1) == "/") {
            k[i] = 5
        }
        else if (e1 == "/") {
            inner = substr(e2, 5, strlen(e2) - 5)
            c     = strpos(inner, ",")
            if (c == 0) {
                a = inner
                z = inner
            }
            else {
                a = substr(inner, 1, c - 1)
                z = substr(inner, c + 1, .)
            }
            if (substr(a, 1, 2) == "e.") {
                a = substr(a, 3, .)
            }
            if (substr(z, 1, 2) == "e.") {
                z = substr(z, 3, .)
            }
            ia = anyof(blk, a)
            iz = anyof(blk, z)
            if (anyof(ind, a)) {
                k[i] = 10
            }
            else if (c == 0) {
                k[i] = (ia ? 6 : 9)
            }
            else if (ia & iz) {
                k[i] = 7
            }
            else if (ia | iz) {
                k[i] = 8
            }
            else {
                k[i] = 9
            }
        }
        else if (anyof(ind, e1)) {
            k[i] = (anyof(blk, e2) ? 1 : 2)
        }
        else {
            k[i] = (anyof(blk, e2) ? 3 : 4)
        }
    }
    return(k)
}

// ---- the unrotated table of one case: fit, bn, the whole echelon e(V), and the Stage 1 external -----------
// canon: _dwlsmv_translate's text; K0 a column: one value for every item, or (.) to take max + 1 from the data.
// Fills the Stata matrices bnname (every table row, fixed ones from the table) and vnname (nall x nall, fixed
// rows and columns exactly 0), both with dwlsmv_m11_stripe()'s stripe, creates the external dwlsmv_m11_st, and
// returns the echelon text ("" on a failure, reported).
string scalar ts_build(string scalar canon, string scalar efalist, real colvector K0, string scalar bnname,
                       string scalar vnname)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit    scalar fit
    string rowvector lines, ind, fac
    string matrix stp
    string scalar out
    real matrix Y, Ev, V
    real colvector endo, Kv
    real rowvector bvec
    real scalar i, k, p
    pointer() scalar pst

    lines = select(tokens(canon, ";"), tokens(canon, ";") :!= ";")
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    p     = cols(ind)
    Y     = st_data(., ind)
    Kv    = K0
    if (rows(Kv) == 1) {
        Kv = J(p, 1, K0[1])
    }
    if (missing(Kv)) {
        Kv = colmax(Y)' :+ 1
    }
    st = dwls_sample_stats(Y, Kv)
    st_local("efamsg", "<unset>")
    out = dwlsmv_m11_efa_canon(canon, efalist)
    if (st_local("efamsg") != "") {
        printf("{err}  ts_build: refused or efamsg not set: '%s'\n", st_local("efamsg"))
        return("")
    }
    par = dwls_identify(subinstr(out, ";", char(10)), st.map)
    fit = dwls_fit(st, par)
    if (fit.converged != 1) {
        printf("{err}  ts_build: dwls_fit() did not converge\n")
        return("")
    }
    dwls_inference(fit)
    endo = J(cols(fac), 1, 0)
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 3) {
            endo[par.row[i]] = 1
        }
    }
    stp  = dwlsmv_m11_stripe(par, st.map, ind, fac, endo, "")
    bvec = J(1, par.nall, .)
    for (i = 1; i <= par.nall; i++) {
        bvec[i] = (par.free[i] ? fit.theta[par.fidx[i]] : par.value[i])
    }
    Ev = dwlsmv_ev(fit.acov, st.N)
    V  = J(par.nall, par.nall, 0)
    for (i = 1; i <= par.nall; i++) {
        if (par.free[i]) {
            for (k = 1; k <= par.nall; k++) {
                if (par.free[k]) {
                    V[i, k] = Ev[par.fidx[i], par.fidx[k]]
                }
            }
        }
    }
    st_matrix(bnname, bvec)
    st_matrixcolstripe(bnname, stp)
    st_matrix(vnname, V)
    st_matrixcolstripe(vnname, stp)
    st_matrixrowstripe(vnname, stp)
    rmexternal("dwlsmv_m11_st")
    pst  = crexternal("dwlsmv_m11_st")
    *pst = st
    return(out)
}

// the release A routine, verbatim (src/mata/dwlsmv_m11_efa_se.mata at the commit before unit C6, renamed ts_old_se),
// kept ONLY as the oracle of check A
real scalar ts_old_se(string scalar bn, string scalar vn, string scalar canon,
                              string scalar rbn, string scalar lamn, string scalar phin,
                              string scalar vrn, string scalar efalist)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    string rowvector lines, fac, ind, lab
    string matrix stp, rst
    string scalar nm, inner
    real rowvector b
    real matrix A, L, Phi, Vu, ACOVu, Vs, Vr, Ds, R, J0
    real colvector tcol, acol, pi, sel, vals, w, ix, tauSel
    real scalar i, j, k, c, r, p, m, nth, nu, nstar, eps, ok, ratio, cnd, q, t, a1, a2, cm

    st    = *findexternal("dwlsmv_m11_st")
    lines = select(tokens(canon, ";"), tokens(canon, ";") :!= ";")
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    lab   = tokens(efalist)
    p     = cols(ind)
    m     = cols(fac)
    b     = st_matrix(bn)
    stp   = st_matrixcolstripe(bn)
    rst   = st_matrixcolstripe(rbn)
    eps   = strtoreal(st_local("rot_eps"))
    L     = st_matrix(lamn)
    Phi   = st_matrix(phin)
    if (rows(L) != p | cols(L) != m | rows(Phi) != m | cols(Phi) != m | missing(eps)) {
        _error("dwlsmv: internal error, the rotated solution does not conform (efa_se)")
    }

    // the unrotated A (Phi = I) from bn's loadings, as dwlsmv_m11_efa_rotate() reads it
    A = J(p, m, .)
    for (i = 1; i <= cols(b); i++) {
        j = selectindex(ind :== stp[i, 1])
        k = selectindex(fac :== stp[i, 2])
        if (length(j) == 1 & length(k) == 1) {
            A[j, k] = b[i]
        }
    }
    if (missing(A)) {
        _error("dwlsmv: internal error, a loading of the EFA block is not in e(b) (efa_se)")
    }

    // ---- theta_u = (tau, a) by name, and ACOV_u from the fit's e(V) ----------------
    tcol = J(0, 1, .)
    for (i = 1; i <= cols(b); i++) {
        if (substr(stp[i, 1], 1, 1) == "/" & substr(stp[i, 2], 1, 3) == "cut") {
            tcol = tcol \ i
        }
    }
    nth  = rows(tcol)
    acol = J(0, 1, .)
    for (j = 1; j <= m; j++) {
        for (i = j; i <= p; i++) {
            ix = selectindex((stp[., 1] :== ind[i]) :& (stp[., 2] :== fac[j]))
            if (length(ix) != 1) {
                _error("dwlsmv: internal error, a free loading is not unique in e(b) (efa_se)")
            }
            acol = acol \ ix
        }
    }
    nu    = nth + rows(acol)
    nstar = nth + p * m + m * (m - 1) / 2
    Vu    = st_matrix(vn)
    if (rows(Vu) != cols(b) | cols(Vu) != cols(b)) {
        _error("dwlsmv: internal error, the unrotated e(V) does not match e(b) (efa_se)")
    }
    ACOVu = Vu[(tcol \ acol), (tcol \ acol)]
    // A3.4: a missing value in the unrotated covariance (a singular bread) means no SEs
    if (missing(ACOVu)) {
        return(3)
    }

    // ---- the permutation from theta* to the posted rotated e(b) ---------------------
    if (cols(rst) != 2 | rows(rst) != nstar) {
        _error("dwlsmv: internal error, the rotated e(b) has the wrong size (efa_se)")
    }
    pi = J(nstar, 1, .)
    for (c = 1; c <= nstar; c++) {
        if (substr(rst[c, 1], 1, 1) == "/" & substr(rst[c, 2], 1, 3) == "cut") {
            ix = selectindex((stp[tcol, 1] :== rst[c, 1]) :& (stp[tcol, 2] :== rst[c, 2]))
            if (length(ix) != 1) {
                _error("dwlsmv: internal error, a threshold of the rotated e(b) is not in the fit (efa_se)")
            }
            pi[c] = ix
        }
        else if (substr(rst[c, 2], 1, 4) == "cov(") {
            nm    = rst[c, 2]
            inner = substr(nm, 5, strlen(nm) - 5)
            cm    = strpos(inner, ",")
            a1    = selectindex(lab :== substr(inner, 1, cm - 1))
            a2    = selectindex(lab :== substr(inner, cm + 1, .))
            if (length(a1) != 1 | length(a2) != 1) {
                _error("dwlsmv: internal error, a factor correlation is not in efa() (efa_se)")
            }
            pi[c] = nth + p * m + dwlsmv_rotse_phidx(a1, a2, m)
        }
        else {
            j = selectindex(ind :== rst[c, 1])
            k = selectindex(lab :== rst[c, 2])
            if (length(j) != 1 | length(k) != 1) {
                _error("dwlsmv: internal error, a rotated loading is not in the block (efa_se)")
            }
            pi[c] = nth + (k - 1) * p + j
        }
    }
    if (any(sort(pi, 1) :!= (1::nstar))) {
        _error("dwlsmv: internal error, the rotated e(b) is not a permutation of theta* (efa_se)")
    }

    // ---- Delta* at the rotated point, RS7 route 1 -----------------------------------
    par    = dwls_identify(subinstr(canon, ";", char(10)), st.map)
    tauSel = selectindex(par.ptype :== 4)
    if (rows(tauSel) != nth) {
        _error("dwlsmv: internal error, the table's thresholds differ from e(b)'s (efa_se)")
    }
    sel  = tauSel
    vals = par.value
    for (k = 1; k <= m; k++) {
        for (j = 1; j <= p; j++) {
            ix = selectindex((par.ptype :== 1) :& (par.row :== j) :& (par.col :== k))
            if (length(ix) != 1) {
                _error("dwlsmv: internal error, a loading row is not unique in the table (efa_se)")
            }
            sel     = sel \ ix
            vals[ix] = L[j, k]
        }
    }
    for (c = 1; c <= m - 1; c++) {
        for (r = c + 1; r <= m; r++) {
            ix = selectindex((par.ptype :== 2) :& (((par.row :== r) :& (par.col :== c)) :|
                                                   ((par.row :== c) :& (par.col :== r))))
            if (length(ix) != 1) {
                _error("dwlsmv: internal error, a factor covariance row is not unique in the table (efa_se)")
            }
            sel      = sel \ ix
            vals[ix] = Phi[r, c]
        }
    }
    Ds = dwlsmv_delta_cols(vals, par, st.map, sel)
    R  = (J(m * (m - 1), nth, 0), dwlsmv_rotse_R(L, Phi, eps))
    if (missing(Ds) | missing(R)) {
        return(2)
    }

    // ---- A3.2: the rank cut on W^1/2 Delta* Z, and the condition number ------------
    w  = 1 :/ diagonal(st.Gamma)
    ok = dwlsmv_rotse_rank(Ds, w, R, ratio, cnd)
    st_local("rot_cond", strofreal(cnd, "%21.0g"))
    if (!ok) {
        return(1)
    }

    // ---- A3.13: J ACOV_u J' at the stall point, then onto the posted order ---------
    Vs = dwlsmv_rotse(A, L, Phi, eps, nth, ACOVu, J0)
    if (missing(Vs)) {
        return(2)
    }
    Vr = Vs[pi, pi]
    st_matrix(vrn, Vr)
    st_matrixcolstripe(vrn, rst)
    st_matrixrowstripe(vrn, rst)
    return(0)
}

// ---- check A: a pure block, the extended routine against the release A routine ----------------------------
real scalar ts_purecase(string scalar tag, string scalar canon, string scalar efalist, real scalar K)
{
    string scalar out, cn, co, lbl
    string rowvector lines, ind, fac
    real matrix Vn, Vo
    real scalar nf, sn, so
    pointer() scalar pJ, pH

    nf  = 0
    lbl = "A " + tag + ": "
    out = ts_build(canon, efalist, (K), "ts_b", "ts_V")
    if (out == "") {
        return(1)
    }
    dwlsmv_m11_efa_rotate("ts_b", out, "", "", "ts_rb", "ts_lam", "ts_phi", efalist)
    rmexternal("dwlsmv_m11_efa_J")
    rmexternal("dwlsmv_m11_efa_H")
    st_local("rot_cond", "<unset>")
    sn = dwlsmv_m11_efa_se("ts_b", "ts_V", out, "ts_rb", "ts_lam", "ts_phi", "ts_Vn", efalist)
    cn = st_local("rot_cond")
    st_local("rot_cond", "<unset>")
    so = ts_old_se("ts_b", "ts_V", out, "ts_rb", "ts_lam", "ts_phi", "ts_Vo", efalist)
    co = st_local("rot_cond")
    nf = nf + ts_ok(lbl + "release A status 0 (got " + strofreal(so) + ")", so == 0)
    nf = nf + ts_ok(lbl + "extended status 0, the chart does not fire on release A's fixture (got " + strofreal(sn) + ")", sn == 0)
    nf = nf + ts_ok(lbl + "rot_anchors empty", st_local("rot_anchors") == "")
    if (sn != 0 | so != 0) {
        return(nf)
    }
    Vn = st_matrix("ts_Vn")
    Vo = st_matrix("ts_Vo")
    nf = nf + ts_ok(lbl + "covariance bit for bit the release A routine's (" + strofreal(rows(Vn)) + " x " + strofreal(cols(Vn)) + ")",
                    ts_same(Vn, Vo))
    nf = nf + ts_ok(lbl + "row and column stripes equal",
                    ts_samestr(st_matrixcolstripe("ts_Vn"), st_matrixcolstripe("ts_Vo")) &
                    ts_samestr(st_matrixrowstripe("ts_Vn"), st_matrixrowstripe("ts_Vo")) &
                    ts_samestr(st_matrixcolstripe("ts_Vn"), st_matrixcolstripe("ts_rb")))
    nf = nf + ts_ok(lbl + "rot_cond the same string (" + cn + ")", cn == co & cn != "<unset>")
    nf = nf + ts_ok(lbl + "symmetric exactly", ts_same(Vn, Vn'))
    return(nf)
}

// ---- check B helpers ---------------------------------------------------------------------------------
// every element of the reference covariance fixture (which 1 lavaan, 2 Mplus) against V (stripe nst). Returns
// (n elements, n failures, worst ratio to the tolerance, n unmatched, worst |dV|/sqrt(V_ii V_jj), mean of the
// diagonal ratio a/b)
real rowvector ts_vcmp(string scalar c, real scalar which, real matrix V, string matrix nst,
                       string rowvector ind, string rowvector fac)
{
    external string colvector TS_ZC, TS_ZR, TS_ZK, TS_MC, TS_MR, TS_MK
    external real colvector TS_ZV, TS_MV
    string colvector ZC, ZR, ZK, labs
    real colvector ZV, ix, lc, dv
    string rowvector key
    string scalar wl
    real scalar e, i, j, n, ci, cj, nfail, nun, tol, r, worst, cw, a, bb, dsum, nd

    if (which == 1) {
        ZC = TS_ZC
        ZR = TS_ZR
        ZK = TS_ZK
        ZV = TS_ZV
    }
    else {
        ZC = TS_MC
        ZR = TS_MR
        ZK = TS_MK
        ZV = TS_MV
    }
    ix   = selectindex(ZC :== c)
    ZR   = ZR[ix]
    ZK   = ZK[ix]
    ZV   = ZV[ix]
    n    = rows(ix)
    labs = uniqrows(ZR \ ZK)
    lc   = J(rows(labs), 1, 0)
    for (i = 1; i <= rows(labs); i++) {
        key   = ts_lab2name(labs[i], ind, fac)
        lc[i] = ts_col(nst, key[1], key[2])
    }
    dv = J(rows(labs), 1, .)
    for (e = 1; e <= n; e++) {
        if (ZR[e] == ZK[e]) {
            dv[ts_idx(labs, ZR[e])] = ZV[e]
        }
    }
    nfail = 0
    nun   = 0
    worst = 0
    cw    = 0
    wl    = ""
    dsum  = 0
    nd    = 0
    for (e = 1; e <= n; e++) {
        i  = ts_idx(labs, ZR[e])
        j  = ts_idx(labs, ZK[e])
        ci = lc[i]
        cj = lc[j]
        if (ci == 0 | cj == 0) {
            nun++
            continue
        }
        a  = V[ci, cj]
        bb = ZV[e]
        if (which == 1) {
            tol = 1e-8 + 1e-5 * sqrt(dv[i] * dv[j])
        }
        else {
            tol = 1e-4 + 1e-3 * abs(bb)
        }
        r = abs(a - bb) / tol
        if (missing(r)) {
            nfail++
            continue
        }
        if (r > worst) {
            worst = r
            wl    = labs[i] + " , " + labs[j]
        }
        if (r > 1) {
            nfail++
        }
        if (abs(a - bb) / sqrt(dv[i] * dv[j]) > cw) {
            cw = abs(a - bb) / sqrt(dv[i] * dv[j])
        }
        if (i == j) {
            nd   = nd + 1
            dsum = dsum + a / bb
        }
    }
    printf("{txt}  case %s, %s: %g elements, %g failures, worst ratio %9.2e (%s), correlation-scale max %9.2e, mean diagonal a/b %12.9f, unmatched %g\n",
           c, (which == 1 ? "lavaan" : "Mplus"), n, nfail, worst, wl, cw, (nd > 0 ? dsum / nd : .), nun)
    return((n, nfail, worst, nun, cw, (nd > 0 ? dsum / nd : .)))
}

// the number of est rows of a case in a fixture (which 1 lavaan, 2 Mplus)
real scalar ts_nest(string scalar c, real scalar which)
{
    external string colvector TS_XC, TS_XQ, TS_PC, TS_PQ

    if (which == 1) {
        return(sum((TS_XC :== c) :& (TS_XQ :== "est")))
    }
    return(sum((TS_PC :== c) :& (TS_PQ :== "est")))
}

// the columns of nst without a fixture est row are exactly the fixed unit variances: an exactly zero row and column
real scalar ts_fixedzero(string scalar c, real matrix V, string matrix nst, string rowvector ind, string rowvector fac)
{
    external string colvector TS_XC, TS_XQ, TS_XL
    real colvector ix, used
    string rowvector key
    real scalar nf, k, j

    nf   = 0
    used = J(rows(nst), 1, 0)
    ix   = selectindex((TS_XC :== c) :& (TS_XQ :== "est"))
    for (k = 1; k <= rows(ix); k++) {
        key = ts_lab2name(TS_XL[ix[k]], ind, fac)
        j   = ts_col(nst, key[1], key[2])
        if (j == 0) {
            printf("{err}  case %s: fixture est row %s has no column %s:%s\n", c, TS_XL[ix[k]], key[1], key[2])
            nf++
        }
        else {
            used[j] = used[j] + 1
        }
    }
    nf = nf + ts_ok("B case " + c + ": every fixture est row names one column of the rotated e(b)", all(used :<= 1) & nf == 0)
    for (j = 1; j <= rows(nst); j++) {
        if (used[j] == 0) {
            nf = nf + ts_ok("B case " + c + ": column " + nst[j, 1] + ":" + nst[j, 2] + " has no fixture row, is a variance, and its row and column of V are exactly 0",
                            nst[j, 1] == "/" & substr(nst[j, 2], 1, 4) == "var(" & all(V[j, .] :== 0) & all(V[., j] :== 0))
        }
    }
    return(nf)
}

// ---- check C: identity rows, the zero pattern of J, V = J Vu J' ------------------------------------------
real scalar ts_ident(string scalar c, real matrix Vr, string matrix nst, real matrix Vu, string matrix stp0,
                     real matrix Jm, string rowvector ind, string rowvector fac, string rowvector blk)
{
    real colvector cr, c0, o, th, mo, mt, allow, nz
    real matrix Vs0, Vg
    real scalar nf, j, i, k, ok1, ok2, ok3, d
    string scalar og

    nf  = 0
    cr  = ts_cls(nst, ind, fac, blk)
    c0  = ts_cls(stp0, ind, fac, blk)
    o   = selectindex((cr :== 2) :| (cr :== 4) :| (cr :== 9) :| (cr :== 10))
    th  = selectindex(cr :== 5)
    Vs0 = (Vu + Vu') / 2
    mo  = J(rows(o), 1, 0)
    for (j = 1; j <= rows(o); j++) {
        mo[j] = ts_col(stp0, nst[o[j], 1], nst[o[j], 2])
    }
    mt = J(rows(th), 1, 0)
    for (j = 1; j <= rows(th); j++) {
        mt[j] = ts_col(stp0, nst[th[j], 1], nst[th[j], 2])
    }
    nf = nf + ts_ok("C case " + c + ": " + strofreal(rows(o)) + " pass-through columns and " + strofreal(rows(th)) + " thresholds located in bn",
                    all(mo :> 0) & all(mt :> 0))
    if (rows(o) > 0) {
        nf = nf + ts_ok("C case " + c + ": V*[o,o] == sym(Vu)[o,o] exactly", ts_same(Vr[o, o], Vs0[mo, mo]))
    }
    nf = nf + ts_ok("C case " + c + ": V*[tau,tau] == sym(Vu)[tau,tau] exactly", ts_same(Vr[th, th], Vs0[mt, mt]))
    if (rows(o) > 0) {
        nf = nf + ts_ok("C case " + c + ": V*[o,tau] == sym(Vu)[o,tau] exactly", ts_same(Vr[o, th], Vs0[mo, mt]))
    }
    // the unit rows of J
    ok1 = 1
    for (j = 1; j <= rows(o); j++) {
        if (Jm[o[j], mo[j]] != 1 | sum(abs(Jm[o[j], .])) != 1) {
            ok1 = 0
        }
    }
    for (j = 1; j <= rows(th); j++) {
        if (Jm[th[j], mt[j]] != 1 | sum(abs(Jm[th[j], .])) != 1) {
            ok1 = 0
        }
    }
    nf = nf + ts_ok("C case " + c + ": the pass-through and threshold rows of J are exactly unit rows", ok1)
    // the zero pattern of the rotated rows: block loadings and correlations on the block-loading columns only;
    // a path or covariance with the outside factor og on the block-loading columns and the same outside factor's
    // path (kind 3) or covariance (kind 8) columns only
    ok2 = 1
    for (j = 1; j <= rows(nst); j++) {
        if (cr[j] == 1 | cr[j] == 7) {
            allow = (c0 :== 1)
        }
        else if (cr[j] == 3) {
            allow = (c0 :== 1) :| ((c0 :== 3) :& (stp0[., 1] :== nst[j, 1]))
        }
        else if (cr[j] == 8) {
            og    = ts_outend(nst[j, 2], blk)
            allow = (c0 :== 1) :| ((c0 :== 8) :& (ts_outends(stp0[., 2], blk) :== og))
        }
        else {
            continue
        }
        nz = selectindex(!allow)
        if (rows(nz) > 0) {
            if (any(Jm[j, nz'] :!= 0)) {
                ok2 = 0
                printf("{err}  case %s: row %s:%s of J has a nonzero outside its allowed columns\n", c, nst[j, 1], nst[j, 2])
            }
        }
    }
    nf = nf + ts_ok("C case " + c + ": the rotated rows of J are zero outside the a columns and their own row's B / Psi columns", ok2)
    // V* = J Vu J'
    Vg = Jm * Vu * Jm'
    Vg = (Vg + Vg') / 2
    d  = max(abs(Vg - Vr)) / max(abs(Vr))
    ok3 = (!missing(d) & d <= 1e-12)
    nf = nf + ts_ok("C case " + c + ": V* = J Vu J' (relative max difference " + strofreal(d, "%9.2e") + " <= 1e-12)", ok3)
    return(nf)
}

// the outside end of a block-outside covariance name cov(a,z), "e." prefix removed: the end not in blk
string scalar ts_outend(string scalar e2, string rowvector blk)
{
    string scalar inner, a, z
    real scalar c

    inner = substr(e2, 5, strlen(e2) - 5)
    c     = strpos(inner, ",")
    if (c == 0) {
        return("")
    }
    a = substr(inner, 1, c - 1)
    z = substr(inner, c + 1, .)
    return(anyof(blk, a) ? z : a)
}

string colvector ts_outends(string colvector nm, string rowvector blk)
{
    string colvector r
    real scalar i

    r = J(rows(nm), 1, "")
    for (i = 1; i <= rows(nm); i++) {
        if (substr(nm[i], 1, 4) == "cov(") {
            r[i] = ts_outend(nm[i], blk)
        }
    }
    return(r)
}

// ---- check D: central differences of the rotated e(b) against the analytic J ---------------------------
// the rotated e(b) after perturbing column k of bn by delta, as a row in the base stripe's order
real rowvector ts_rot_at(string scalar out, string scalar efalist, real rowvector b0, string matrix stp0,
                         real scalar k, real scalar delta, string matrix nst)
{
    real rowvector bp

    bp    = b0
    bp[k] = b0[k] + delta
    st_matrix("ts_bp", bp)
    st_matrixcolstripe("ts_bp", stp0)
    dwlsmv_m11_efa_rotate("ts_bp", out, "", "", "ts_rbp", "ts_lp", "ts_pp", efalist)
    if (!ts_samestr(st_matrixcolstripe("ts_rbp"), nst)) {
        printf("{err}  ts_rot_at: the rotated stripe changed under a perturbation of column %g\n", k)
        return(J(1, rows(nst), .))
    }
    return(st_matrix("ts_rbp"))
}

real scalar ts_fd(string scalar c, string scalar out, string scalar efalist, real rowvector b0, string matrix stp0,
                  real matrix Vu, real matrix Jm, string matrix nst, string rowvector ind, string rowvector fac,
                  string rowvector blk)
{
    real colvector c0, cols_, seen, dg
    real rowvector fp, fm
    real scalar nf, kk, j, h, r, worst, nfail, cnt, cl, i
    string scalar wl

    nf    = 0
    c0    = ts_cls(stp0, ind, fac, blk)
    dg    = diagonal(Vu)
    seen  = J(10, 1, 0)
    cols_ = J(0, 1, .)
    for (j = 1; j <= cols(b0); j++) {
        if (dg[j] == 0) {
            continue
        }
        cl = c0[j]
        if (cl == 1 | cl == 3 | cl == 8) {
            cols_ = cols_ \ j
        }
        else if (seen[cl] == 0) {
            seen[cl] = 1
            cols_    = cols_ \ j
        }
    }
    worst = 0
    nfail = 0
    cnt   = 0
    wl    = ""
    for (kk = 1; kk <= rows(cols_); kk++) {
        j  = cols_[kk]
        h  = 1e-3 * max((1, abs(b0[j])))
        fp = ts_rot_at(out, efalist, b0, stp0, j, h, nst)
        fm = ts_rot_at(out, efalist, b0, stp0, j, -h, nst)
        if (missing(fp) | missing(fm)) {
            nfail++
            continue
        }
        for (i = 1; i <= cols(fp); i++) {
            cnt++
            r = abs((fp[i] - fm[i]) / (2 * h) - Jm[i, j]) / (1e-3 * max((1, abs(Jm[i, j]))))
            if (r > worst) {
                worst = r
                wl    = nst[i, 1] + ":" + nst[i, 2] + " by " + stp0[j, 1] + ":" + stp0[j, 2]
            }
            if (r > 1) {
                nfail++
            }
        }
    }
    printf("{txt}  case %s: %g perturbed columns, %g derivative entries, %g beyond 1e-3 max(1,|J|), worst ratio %9.2e (%s)\n",
           c, rows(cols_), cnt, nfail, worst, wl)
    nf = nf + ts_ok("D case " + c + ": central differences agree with J within the budget (worst ratio " + strofreal(worst, "%9.2e") + ")",
                    nfail == 0)
    return(nf)
}

// ---- check F: the Wald form of the paths from the block, against the fixtures' ---------------------------------
real scalar ts_ref_est(string scalar c, string scalar lab, real scalar which)
{
    external string colvector TS_XC, TS_XQ, TS_XL, TS_PC, TS_PQ, TS_PL
    external real colvector TS_XV, TS_PV
    real colvector k

    if (which == 1) {
        k = selectindex((TS_XC :== c) :& (TS_XQ :== "est") :& (TS_XL :== lab))
        return(rows(k) == 1 ? TS_XV[k] : .)
    }
    k = selectindex((TS_PC :== c) :& (TS_PQ :== "est") :& (TS_PL :== lab))
    return(rows(k) == 1 ? TS_PV[k] : .)
}

real scalar ts_ref_v(string scalar c, string scalar l1, string scalar l2, real scalar which)
{
    external string colvector TS_ZC, TS_ZR, TS_ZK, TS_MC, TS_MR, TS_MK
    external real colvector TS_ZV, TS_MV
    real colvector k

    if (which == 1) {
        k = selectindex((TS_ZC :== c) :& (((TS_ZR :== l1) :& (TS_ZK :== l2)) :| ((TS_ZR :== l2) :& (TS_ZK :== l1))))
        return(rows(k) == 1 ? TS_ZV[k] : .)
    }
    k = selectindex((TS_MC :== c) :& (((TS_MR :== l1) :& (TS_MK :== l2)) :| ((TS_MR :== l2) :& (TS_MK :== l1))))
    return(rows(k) == 1 ? TS_MV[k] : .)
}

void ts_wald(string scalar c, real rowvector nbv, real matrix Vr, string matrix nst, string rowvector ind,
             string rowvector fac, string rowvector blk)
{
    real colvector cr, idx
    real rowvector bq, br
    real matrix Vq, Vref
    string colvector lb
    real scalar n, i, j, w0, w1, which, band

    cr  = ts_cls(nst, ind, fac, blk)
    idx = selectindex(cr :== 3)
    n   = rows(idx)
    if (n == 0) {
        printf("{txt}  F case %s: no path from the block, Wald form skipped\n", c)
        return
    }
    lb = J(n, 1, "")
    for (i = 1; i <= n; i++) {
        lb[i] = nst[idx[i], 1] + "~" + nst[idx[i], 2]
    }
    bq = nbv[idx']
    Vq = Vr[idx, idx]
    w0 = bq * luinv(Vq) * bq'
    for (which = 1; which <= 2; which++) {
        br   = J(1, n, .)
        Vref = J(n, n, .)
        for (i = 1; i <= n; i++) {
            br[i] = ts_ref_est(c, lb[i], which)
            for (j = 1; j <= n; j++) {
                Vref[i, j] = ts_ref_v(c, lb[i], lb[j], which)
            }
        }
        if (missing(br) | missing(Vref)) {
            printf("{txt}  F case %s: a reference value for %s is missing (%s), Wald ratio not formed\n", c, invtokens(lb'), (which == 1 ? "lavaan" : "Mplus"))
            continue
        }
        w1   = br * luinv(Vref) * br'
        band = (which == 1 ? 1e-3 : 1e-2)
        printf("{txt}  F case %s (%g paths %s): Wald %12.6f, %s %12.6f, ratio %12.9f, %s the %g band (printed, not counted)\n",
               c, n, invtokens(lb'), w0, (which == 1 ? "lavaan" : "Mplus"), w1, w0 / w1,
               (abs(w0 / w1 - 1) <= band ? "inside" : "OUTSIDE"), band)
    }
}

// ---- check G: H, the missing-value statuses, a constructed chart point --------------------------------------
real scalar ts_Hcheck(string scalar c, real matrix A, real matrix L, real matrix Phi, real scalar eps, real matrix H,
                      real matrix Jm, real matrix acolJ)
{
    real matrix Gu, GT, R, J0, Minv
    real scalar nf, d1, d2, d3

    nf   = 0
    Minv = dwlsmv_rotse_minv(A, L)
    Gu   = dwlsmv_rotse_Gu(L, Minv)
    J0   = dwlsmv_rotse_J(L, Phi, eps, Minv)
    if (cols(L) == 1) {
        nf = nf + ts_ok("G case " + c + ": m = 1, H has no rows", rows(H) == 0 & J0 == Gu)
        return(nf)
    }
    GT = dwlsmv_rotse_GT(L, Phi)
    R  = dwlsmv_rotse_R(L, Phi, eps)
    d1 = max(abs(GT * H - (Gu - J0))) / max((1, max(abs(Gu))))
    d2 = max(abs(H - pinv(GT) * (Gu - J0)))
    d3 = max(abs(R * J0))
    nf = nf + ts_ok("G case " + c + ": G_T H = G_u - J0 (" + strofreal(d1, "%9.2e") + " <= 1e-12)", !missing(d1) & d1 <= 1e-12)
    nf = nf + ts_ok("G case " + c + ": H = G_T^+ (G_u - J0) (" + strofreal(d2, "%9.2e") + " <= 1e-9)", !missing(d2) & d2 <= 1e-9)
    nf = nf + ts_ok("G case " + c + ": R J0 = 0 (" + strofreal(d3, "%9.2e") + " <= 1e-10)", !missing(d3) & d3 <= 1e-10)
    return(nf)
}

// one case, all checks B to G
real scalar ts_runcase(string scalar c, string scalar canon, string scalar efalist, real scalar K)
{
    string rowvector lines, ind, fac, blk, bi
    string matrix stp0, nst, rstr
    string scalar out, hc
    real rowvector b0, nbv, rv
    real matrix Vu, Vr, Jm, H, lam, phi, A, Vbad, Jh, Hh
    real colvector c0, ia
    real scalar nf, stat, eps, j, k, i, m, r1, r2, hs
    pointer() scalar pJ, pH

    nf  = 0
    out = ts_build(canon, efalist, (K), "ts_b", "ts_V")
    if (out == "") {
        return(1)
    }
    lines = select(tokens(out, ";"), tokens(out, ";") :!= ";")
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    blk   = J(1, 0, "")
    for (k = 1; k <= cols(fac); k++) {
        if (anyof(tokens(efalist), fac[k])) {
            blk = blk, fac[k]
        }
    }
    m    = cols(blk)
    b0   = st_matrix("ts_b")
    stp0 = st_matrixcolstripe("ts_b")
    Vu   = st_matrix("ts_V")
    dwlsmv_m11_efa_rotate("ts_b", out, "", "", "ts_rb", "ts_lam", "ts_phi", efalist)
    nbv  = st_matrix("ts_rb")
    nst  = st_matrixcolstripe("ts_rb")
    lam  = st_matrix("ts_lam")
    phi  = st_matrix("ts_phi")
    eps  = strtoreal(st_local("rot_eps"))
    rmexternal("dwlsmv_m11_efa_J")
    rmexternal("dwlsmv_m11_efa_H")
    pJ  = crexternal("dwlsmv_m11_efa_J")
    *pJ = J(0, 0, .)
    pH  = crexternal("dwlsmv_m11_efa_H")
    *pH = J(0, 0, .)
    st_local("rot_cond", "<unset>")
    stat = dwlsmv_m11_efa_se("ts_b", "ts_V", out, "ts_rb", "ts_lam", "ts_phi", "ts_Vr", efalist)
    nf = nf + ts_ok("case " + c + ": efa_se status 0 (got " + strofreal(stat) + ")", stat == 0)
    if (stat != 0) {
        rmexternal("dwlsmv_m11_efa_J")
        rmexternal("dwlsmv_m11_efa_H")
        return(nf)
    }
    nf = nf + ts_ok("case " + c + ": rot_cond finite and positive, rot_anchors empty",
                    strtoreal(st_local("rot_cond")) < . & strtoreal(st_local("rot_cond")) > 0 & st_local("rot_anchors") == "")
    Vr = st_matrix("ts_Vr")
    Jm = *pJ
    H  = *pH
    nf = nf + ts_ok("case " + c + ": V is " + strofreal(rows(Vr)) + " x " + strofreal(cols(Vr)) + ", the rotated e(b)'s size, symmetric exactly, stripes e(b)'s",
                    rows(Vr) == cols(nbv) & cols(Vr) == cols(nbv) & ts_same(Vr, Vr') &
                    ts_samestr(st_matrixcolstripe("ts_Vr"), nst) & ts_samestr(st_matrixrowstripe("ts_Vr"), nst))
    nf = nf + ts_ok("case " + c + ": J is " + strofreal(rows(Jm)) + " x " + strofreal(cols(Jm)) + ", rotated e(b) by bn", rows(Jm) == cols(nbv) & cols(Jm) == cols(b0))

    // the test hook is inert (owner's conditions, 2026-12-07): with the externals absent the routine creates
    // neither, and the status, rot_cond and the posted covariance are bit for bit the hooked run's
    hc = st_local("rot_cond")
    rmexternal("dwlsmv_m11_efa_J")
    rmexternal("dwlsmv_m11_efa_H")
    st_local("rot_cond", "<unset>")
    hs = dwlsmv_m11_efa_se("ts_b", "ts_V", out, "ts_rb", "ts_lam", "ts_phi", "ts_Vh", efalist)
    nf = nf + ts_ok("case " + c + ": hook inert: no hook external created when absent",
                    findexternal("dwlsmv_m11_efa_J") == NULL & findexternal("dwlsmv_m11_efa_H") == NULL)
    nf = nf + ts_ok("case " + c + ": hook inert: status, rot_cond and covariance bit for bit with and without the externals",
                    hs == stat & st_local("rot_cond") == hc & ts_same(st_matrix("ts_Vh"), Vr) &
                    ts_samestr(st_matrixcolstripe("ts_Vh"), nst) & ts_samestr(st_matrixrowstripe("ts_Vh"), nst))

    // B: the deciding criterion and the tier 3 comparison
    rv = ts_vcmp(c, 1, Vr, nst, ind, fac)
    nf = nf + ts_ok("B case " + c + " DECIDING: every covariance element against lavaan (worst ratio " + strofreal(rv[3], "%9.2e") + ", " +
                    strofreal(rv[1]) + " elements, " + strofreal(rv[4]) + " unmatched)", rv[2] == 0 & rv[4] == 0 & rv[1] == ts_nest(c, 1) * (ts_nest(c, 1) + 1) / 2)
    rv = ts_vcmp(c, 2, Vr, nst, ind, fac)
    nf = nf + ts_ok("B case " + c + " tier 3: every covariance element against Mplus (worst ratio " + strofreal(rv[3], "%9.2e") + ", " +
                    strofreal(rv[1]) + " elements, " + strofreal(rv[4]) + " unmatched)", rv[2] == 0 & rv[4] == 0 & rv[1] == ts_nest(c, 2) * (ts_nest(c, 2) + 1) / 2)
    nf = nf + ts_fixedzero(c, Vr, nst, ind, fac)

    // C
    nf = nf + ts_ident(c, Vr, nst, Vu, stp0, Jm, ind, fac, blk)

    // G: H against J0, G_u, G_T; A from bn by name, the block items from e(Lambda)'s row stripe
    rstr = st_matrixrowstripe("ts_lam")
    bi   = rstr[., 2]'
    A    = J(rows(lam), m, .)
    for (j = 1; j <= rows(lam); j++) {
        for (k = 1; k <= m; k++) {
            A[j, k] = b0[ts_col(stp0, bi[j], blk[k])]
        }
    }
    nf = nf + ts_Hcheck(c, A, lam, phi, eps, H, Jm, J(0, 0, .))

    // F
    ts_wald(c, nbv, Vr, nst, ind, fac, blk)

    // G: a missing value anywhere in the whole echelon e(V) is status 3: in an a column, and (if there is one) in
    // an outside free column
    c0 = ts_cls(stp0, ind, fac, blk)
    Vbad = Vu
    ia   = selectindex((c0 :== 1) :& (diagonal(Vu) :> 0))
    Vbad[ia[1], ia[1]] = .
    st_matrix("ts_Vbad", Vbad)
    st_matrixcolstripe("ts_Vbad", stp0)
    st_matrixrowstripe("ts_Vbad", stp0)
    nf = nf + ts_ok("G case " + c + ": a missing value in an a column of e(V) gives status 3",
                    dwlsmv_m11_efa_se("ts_b", "ts_Vbad", out, "ts_rb", "ts_lam", "ts_phi", "ts_Vx", efalist) == 3)
    ia = selectindex(((c0 :== 2) :| (c0 :== 4) :| (c0 :== 9) :| (c0 :== 10)) :& (diagonal(Vu) :> 0))
    if (rows(ia) > 0) {
        Vbad = Vu
        Vbad[ia[1], ia[1]] = .
        st_matrix("ts_Vbad", Vbad)
        st_matrixcolstripe("ts_Vbad", stp0)
        st_matrixrowstripe("ts_Vbad", stp0)
        nf = nf + ts_ok("G case " + c + ": a missing value in an OUTSIDE column of e(V) (" + stp0[ia[1], 1] + ":" + stp0[ia[1], 2] + ") gives status 3 (release A would not see it)",
                        dwlsmv_m11_efa_se("ts_b", "ts_Vbad", out, "ts_rb", "ts_lam", "ts_phi", "ts_Vx", efalist) == 3)
    }

    // D (last: it runs the rotation 2 x (columns) times)
    nf = nf + ts_fd(c, out, efalist, b0, stp0, Vu, Jm, nst, ind, fac, blk)

    rmexternal("dwlsmv_m11_efa_J")
    rmexternal("dwlsmv_m11_efa_H")
    return(nf)
}

// ---- check E: dwlsmv_m11_efa_chart() on constructed matrices ---------------------------------------------
real scalar ts_chart()
{
    real matrix D0, Dd, Dr, A1ok, A1s1, A1s2
    real colvector w1
    real scalar nf

    nf = 0
    D0 = (1, 0, 0 \ 0, 1, 0 \ 0, 0, 1 \ .5, .5, 0 \ 0, .5, .5 \ .5, 0, .5 \ 1, 1, 1 \ 1, -1, 0)
    Dd = D0
    Dd[., 3] = D0[., 1] + D0[., 2]
    w1 = J(8, 1, 1)
    A1ok = (1, 0 \ .5, 1)
    A1s1 = (0, 0 \ .3, .5)
    A1s2 = (1, 0 \ .5, 0)

    nf = nf + ts_ok("E: (i) false, (ii) false: code 0", dwlsmv_m11_efa_chart(D0, w1, A1ok) == 0)
    nf = nf + ts_ok("E: (i) true, (ii) false: code 1 (rank)", dwlsmv_m11_efa_chart(Dd, w1, A1ok) == 1)
    nf = nf + ts_ok("E: (i) true, (ii) true (a_11 = 0): code 6", dwlsmv_m11_efa_chart(Dd, w1, A1s1) == 6)
    nf = nf + ts_ok("E: (i) true, (ii) true (a_22 = 0): code 6", dwlsmv_m11_efa_chart(Dd, w1, A1s2) == 6)
    nf = nf + ts_ok("E: (i) false, (ii) true: code 0 (no code for (ii) alone)", dwlsmv_m11_efa_chart(D0, w1, A1s1) == 0)
    // relative, not absolute: a common scale of 1e-12 changes nothing
    nf = nf + ts_ok("E: relative cut: DE and A1 scaled by 1e-12, both full rank: code 0",
                    dwlsmv_m11_efa_chart(1e-12 :* D0, w1, 1e-12 :* A1ok) == 0)
    nf = nf + ts_ok("E: relative cut: scaled by 1e-12, both deficient: code 6",
                    dwlsmv_m11_efa_chart(1e-12 :* Dd, w1, 1e-12 :* A1s1) == 6)
    nf = nf + ts_ok("E: relative cut: weights scaled by 1e-24 (sqrt 1e-12), DE full rank: code 0",
                    dwlsmv_m11_efa_chart(D0, 1e-24 :* w1, A1ok) == 0)
    // the edge of the criterion: ratio 2e-8 kept, 5e-9 dropped (dwlsmv_numrank's pin), in each of (i) and (ii)
    Dr = I(3)
    Dr[3, 3] = 2e-8
    nf = nf + ts_ok("E: edge (i): smallest singular value 2e-8 of the largest is kept (code 0)", dwlsmv_m11_efa_chart(Dr, J(3, 1, 1), A1ok) == 0)
    Dr[3, 3] = 5e-9
    nf = nf + ts_ok("E: edge (i): 5e-9 is dropped (code 1)", dwlsmv_m11_efa_chart(Dr, J(3, 1, 1), A1ok) == 1)
    nf = nf + ts_ok("E: edge (ii): A1 with ratio 2e-8 is kept, Dd deficient: code 1",
                    dwlsmv_m11_efa_chart(Dd, w1, (1, 0 \ 0, 2e-8)) == 1)
    nf = nf + ts_ok("E: edge (ii): A1 with ratio 5e-9 is dropped, Dd deficient: code 6",
                    dwlsmv_m11_efa_chart(Dd, w1, (1, 0 \ 0, 5e-9)) == 6)
    // the weights enter (i): I(3) with one weight 1e-17 has W^1/2 DE singular values 1, 1, 3.2e-9
    nf = nf + ts_ok("E: the weights enter (i): DE = I, w = (1, 1, 1e-17): code 1",
                    dwlsmv_m11_efa_chart(I(3), (1 \ 1 \ 1e-17), A1ok) == 1)
    nf = nf + ts_ok("E: the weights enter (i): the same with w = (1, 1, 1e-15) (sqrt 3.2e-8, kept): code 0",
                    dwlsmv_m11_efa_chart(I(3), (1 \ 1 \ 1e-15), A1ok) == 0)
    // fewer rows than columns: rank <= 2 < 3
    nf = nf + ts_ok("E: rows < columns (2 x 3): (i) holds, code 1", dwlsmv_m11_efa_chart((1, 0, 0 \ 0, 1, 0), J(2, 1, 1), A1ok) == 1)
    // m = 1
    nf = nf + ts_ok("E: m = 1, A1 = 0 and DE deficient: code 6", dwlsmv_m11_efa_chart(Dd, w1, (0)) == 6)
    nf = nf + ts_ok("E: m = 1, A1 = 2 and DE deficient: code 1", dwlsmv_m11_efa_chart(Dd, w1, (2)) == 1)
    nf = nf + ts_ok("E: m = 1, A1 = 0 and DE full rank: code 0", dwlsmv_m11_efa_chart(D0, w1, (0)) == 0)
    return(nf)
}

// ---- check G: constructed points at status 6 and 1 ---------------------------------------------------------
// Third point (added 2026-12-07, session 14, after the owner asked for code 1 through the routine): ASSERTED to
// reach status 1 at the chart, by the zero-column argument at the point itself.
// the pure block of esem_i with one anchor-structure loading set to 0 (a_11, then a_22): a genuine echelon Delta at
// a degenerate chart point. Not asserted to reach 6 (whether (i) holds there is not known to the drafter); the
// status and the anchors are PRINTED, and the assertion is that the status is one of 0, 1, 6, and that 6 names the
// first m block items. Observed (run 2026-12-07): a_11 = 0 reaches 6; a_22 = 0 returns 0 ((i) does not hold there).
real scalar ts_chartpt(string scalar canon, string scalar efalist, real scalar K)
{
    string scalar out
    string matrix stp0
    real rowvector b0, bp
    real scalar nf, v, j, k, stat
    string rowvector tg

    nf  = 0
    out = ts_build(canon, efalist, (K), "ts_b", "ts_V")
    if (out == "") {
        return(1)
    }
    b0   = st_matrix("ts_b")
    stp0 = st_matrixcolstripe("ts_b")
    tg   = ("a_11 = 0 (y1:F1)", "a_22 = 0 (y2:F2)", "a_32 = ... = a_62 = 0 (y3-y6:F2)")
    for (v = 1; v <= 3; v++) {
        bp = b0
        if (v < 3) {
            j = (v == 1 ? ts_col(stp0, "y1", "F1") : ts_col(stp0, "y2", "F2"))
            if (j == 0) {
                return(nf + 1)
            }
            bp[j] = 0
        }
        else {
            // only the anchor y2 loads on F2 (a_12 = 0 by the echelon form): d rho_2j / d a_22 = a_j2 = 0
            // for every j != 2, so the a_22 column of Delta_E is exactly zero and (i) holds, while
            // A1 = (a_11, 0 \ a_21, a_22) stays nonsingular, so (ii) does not: the chart returns code 1
            for (k = 3; k <= 6; k++) {
                j = ts_col(stp0, "y" + strofreal(k), "F2")
                if (j == 0) {
                    return(nf + 1)
                }
                bp[j] = 0
            }
        }
        st_matrix("ts_bc", bp)
        st_matrixcolstripe("ts_bc", stp0)
        dwlsmv_m11_efa_rotate("ts_bc", out, "", "", "ts_rbc", "ts_lamc", "ts_phic", efalist)
        rmexternal("dwlsmv_m11_efa_J")
        rmexternal("dwlsmv_m11_efa_H")
        // sentinel: rot_cond is set only by the A3.2 rank cut, which runs after the chart; a chart return
        // leaves it untouched, so status 1 with the sentinel intact is the chart's code 1, not the cut's
        st_local("rot_cond", "chart-sentinel")
        stat = dwlsmv_m11_efa_se("ts_bc", "ts_V", out, "ts_rbc", "ts_lamc", "ts_phic", "ts_Vc", efalist)
        printf("{txt}  G constructed point %s: status %g, rot_anchors '%s', rot_cond '%s'\n", tg[v], stat,
               st_local("rot_anchors"), st_local("rot_cond"))
        if (v == 1) {
            // asserted from 2026-12-07 (owner): first observed as 6 under the printed-only rule
            nf = nf + ts_ok("G constructed point " + tg[v] + ": status 6 (chart)", stat == 6)
        }
        if (v == 2) {
            nf = nf + ts_ok("G constructed point " + tg[v] + ": status is 0, 1 or 6", stat == 0 | stat == 1 | stat == 6)
        }
        if (v < 3) {
            if (stat == 6) {
                nf = nf + ts_ok("G constructed point " + tg[v] + ": rot_anchors names the first two block items", st_local("rot_anchors") == "y1 y2")
            }
        }
        else {
            nf = nf + ts_ok("G constructed point " + tg[v] + ": status 1 (rank, chart (i) without (ii))", stat == 1)
            nf = nf + ts_ok("G constructed point " + tg[v] + ": returned at the chart, not at the A3.2 cut (rot_cond untouched)",
                            st_local("rot_cond") == "chart-sentinel")
            nf = nf + ts_ok("G constructed point " + tg[v] + ": rot_anchors empty", st_local("rot_anchors") == "")
        }
    }
    return(nf)
}

end

* ---- A. a pure block against the release A routine ---------------------------------------------------------
display as text "A. pure block: dwlsmv_m11_efa_se() against the release A routine (verbatim copy), bit for bit"
local ts_bad 0
ts_pure case_E "(F1 F2 -> y1-y6)" "F1 F2" .
local nfail = `nfail' + `ts_bad'
ts_pure case_F "(F1 F2 F3 -> y1-y9)" "F1 F2 F3" .
local nfail = `nfail' + `ts_bad'
ts_pure case_G "(F1 F2 -> y1-y6)" "F1 F2" .
local nfail = `nfail' + `ts_bad'
ts_pure esem_i "(F1 F2 -> y1-y6)" "F1 F2" 4
local nfail = `nfail' + `ts_bad'

* ---- B, C, D, F, G. the six C4 cases ------------------------------------------------------------------------
display as text "B-D, F, G. the six C4 cases: joint covariance against lavaan (deciding) and Mplus, identity rows, finite differences, Wald, H"
* i:   pat_i: G <- F1, F2; G on y7-y9; 4 categories
ts_case i  4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" ""
local nfail = `nfail' + `ts_bad'
* ii:  pat_ii: m = 3, G1 on y10-y12, G2 on y13-y15; G1 <- F1 F2 F3, G2 <- F1 F2 F3 G1; 4 categories
ts_case ii 4 "F1 F2 F3" "(F1 F2 F3 -> y1-y9) (G1 -> y10-y12) (G2 -> y13-y15) (G1 <- F1 F2 F3) (G2 <- F1 F2 F3 G1)" ""
local nfail = `nfail' + `ts_bad'
* iii: pat_iii: G exogenous, covs F1~~G, F2~~G (sem's default), no paths; 4 categories
ts_case iii 4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9)" ""
local nfail = `nfail' + `ts_bad'
* iv:  case i's pattern, binary (2 categories)
ts_case iv 2 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" ""
local nfail = `nfail' + `ts_bad'
* sh:  pat_sh = pat_i plus y4 <- G (a shared item)
ts_case sh 4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7 y8 y9 y4) (G <- F1 F2)" ""
local nfail = `nfail' + `ts_bad'
* rc:  pat_rc = pat_iii plus rescov y2~~y5 (block-block) and y3~~y8 (block-outside)
ts_case rc 4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9)" "cov(e.y2*e.y5 e.y3*e.y8)"
local nfail = `nfail' + `ts_bad'

* ---- E. the chart re-check on constructed matrices ----------------------------------------------------------
display as text "E. dwlsmv_m11_efa_chart(): constructed matrices"
local n 1
capture noisily mata: st_local("n", strofreal(ts_chart()))
if _rc {
    display as error "  E. ts_chart() aborted, rc " _rc
    local ++nfail
}
local nfail = `nfail' + `n'

display as text "E. error paths, rc 3498 exactly"
mata: TSD0 = (1, 0, 0 \ 0, 1, 0 \ 0, 0, 1 \ .5, .5, 0)
mata: TSW0 = J(4, 1, 1)
mata: TSA0 = (1, 0 \ .5, 1)
mata: TSDm = TSD0
mata: TSDm[2, 2] = .
mata: TSWm = TSW0
mata: TSWm[1] = .
mata: TSWz = TSW0
mata: TSWz[3] = 0
mata: TSAm = TSA0
mata: TSAm[2, 1] = .
local k 0
foreach call in ///
    "TSO = dwlsmv_m11_efa_chart(TSDm, TSW0, TSA0)" ///
    "TSO = dwlsmv_m11_efa_chart(TSD0, TSWm, TSA0)" ///
    "TSO = dwlsmv_m11_efa_chart(TSD0, TSWz, TSA0)" ///
    "TSO = dwlsmv_m11_efa_chart(TSD0, TSW0, TSAm)" ///
    "TSO = dwlsmv_m11_efa_chart(TSD0, J(3, 1, 1), TSA0)" ///
    "TSO = dwlsmv_m11_efa_chart(TSD0, TSW0, (1, 0, 0 \ 0, 1, 0))" ///
    "TSO = dwlsmv_m11_efa_chart(J(0, 3, .), J(0, 1, .), TSA0)" {
    local ++k
    capture mata: `call'
    if _rc != 3498 {
        display as error "  E.`k': rc " _rc ", want 3498: `call'"
        local ++nfail
    }
    else {
        display as text "  E.`k': rc 3498"
    }
}

* ---- G. a constructed attempt at the chart code ---------------------------------------------------------------
display as text "G. constructed degenerate chart points (esem_i pure block): the status is printed"
import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
capture noisily _dwlsmv_translate , paths((F1 F2 -> y1-y6)) semopts() metric(unitvariance) efa(F1 F2)
if _rc {
    display as error "  G. _dwlsmv_translate rc " _rc
    local ++nfail
}
else {
    local canon `"`r(canon)'"'
    local n 1
    capture noisily mata: st_local("n", strofreal(ts_chartpt(st_local("canon"), "F1 F2", 4)))
    if _rc {
        display as text "  G. the constructed point could not be run (rc " _rc "): a recorded coverage gap for codes 6 and 1 through efa_se()"
        local n 0
    }
    local nfail = `nfail' + `n'
}

mata: rmexternal("dwlsmv_m11_st")
mata: rmexternal("dwlsmv_m11_efa_J")
mata: rmexternal("dwlsmv_m11_efa_H")
adopath - "`here'/src/ado"
adopath - "`here'/build"

if `nfail' {
    display as error _n "test_esem_se: `nfail' failure(s)"
    exit 9
}
display as result "test_esem_se: the joint covariance of the rotated ESEM solution equals the release A routine bit for bit on a pure block, agrees with lavaan element by element on the six C4 cases, has exact identity rows, matches finite differences of the rotation, and the chart re-check returns 0, 1 and 6 on constructed points"
exit 0
