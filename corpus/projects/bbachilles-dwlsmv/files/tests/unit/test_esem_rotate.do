*! Executed under StataMP 18 on 2026-12-07 (release C, session 13, unit C5; drafted by a read-only
*! agent, reviewed and run by the main session). The first run's two breaks were in check 3b's setup
*! (output arguments undeclared, then of the wrong shape) and are fixed there.
*!
*! Release C, unit C5: the rotation of an echelon ESEM fit through the WHOLE parameter table, with
*! Gate C's sign-and-order rule (keys 1-4 as release A, key 1 on positions among the block's own
*! items, key 5 on B_oe then Psi_eo), tested against lavaan (Gate E, fixtures/expected/lavaan_esem.csv).
*! dwlsmv_m11_efa_rotate(bn, canon, "", "", newbn, lamn, phin, efalist) is called on the unrotated
*! echelon e(b) of each C4 case. The ado wiring and the e() names are session 14's; dwlsmv.ado keeps its
*! interim refusal, so the route is Mata: dwlsmv_m11_efa_canon -> dwls_identify / dwls_fit /
*! dwls_inference as test_esem_canon.do check 4, then bn = every table row of the fit (fixed ones
*! included: the echelon anchors) with the stripe dwlsmv_m11_stripe() builds, as dwlsmv_m11_fit()
*! does. A public CFA written with the anchors fixed at 0 was NOT used: sem drops a fixed-0 loading
*! from its stripe, so the public stripe cannot match what the efa() path gives (not run).
*!
*! Checks:
*!   1  per C4 case (i ii iii iv sh rc), metric(unitvariance) (lavaan's G has unit disturbance
*!      variance): EVERY est row of the fixture against the rotated e(b) column of the same name,
*!      no alignment step (the fixtures are in dwlsmv's posted order and sign); the columns of e(b)
*!      with no est row are exactly the fixed unit variances; T3 and df; rmsea, cfi, tli; the
*!      order indices; e(Lambda), e(Phi) equal e(b)'s entries exactly; the implied covariance matrix
*!      Lambda Phi Lambda' + rescov is the same before and after the rotation (a check that
*!      needs no fixture and no T); an invariance run with the outside items permuted in the
*!      indicator line (cases i, ii, sh)
*!   2  release A regression: a pure block through the extended routine equals the release A routine
*!      (a verbatim copy of its body, kept below as the oracle) bit for bit, e(b) stripe, e(Lambda),
*!      e(Phi) and every local; the public `dwlsmv ..., efa()` fit posts the same e(b), e(Lambda),
*!      e(Phi) to 1e-8
*!   3  dwlsmv_geomin(): the optional outputs leave L, Phi and info unchanged; Tf; the error paths
*!      (rc 3498 exactly); dwlsmv_geomin_post() on a constructed exact tie (key 5 wired through the sign
*!      rule, the reflected B_oe)
*!   4  dwlsmv_geomin_colorder(): key 5 (es4-6's constructions: es5_k4, the ac construction), key 5
*!      after key 4, B before Psi, all rows, three identical columns, inert without a tie
*!   5  key 1 on the block's own positions through the routine; the rotated paths and covariances
*!      by invariants that need no T; unchanged parameters exact; the e(b) groups; m = 1
*!
*! Tolerances, fixed before any run (2026-12-07, the main session's choice recorded in the brief; those
*! marked * are the agent's proposal and open to the main session's veto before the first run):
*!   est rows against lavaan        1e-5 abs + 1e-4 rel (spec 7.2's theta-hat tier, as test_geomin.do and
*!                                  test_efa_surface.do), via dwlsmv_gapratio()'s formula
*!   T3                             1e-6 abs + 1e-5 rel (test_esem_canon.do); df exact
*!   rmsea, cfi, tli                1e-6 abs + 1e-5 rel (test_efa_surface.do:17 and :144-148)
*!   order indices, eps             exact (a mean of integers; eps to 1e-15)
*!   implied covariance invariance* 1e-9 absolute (both sides are one linear transformation of the same
*!                                  numbers; rounding is of order 1e-14)
*!   hand-built invariants*         1e-12 absolute
*!   public fit against the routine* mreldif 1e-8 (same estimator, two code paths to the same optimum)
*!   permuted indicator order*      the est tier above (an item permutation changes the order of sums)
*!   bit-for-bit statements         exact (==), the release A oracle, "unchanged" parameters, the 7-argument
*!                                  call against the 5-argument call
*! The (N-1)F against lavaan's T is not asserted; rot_Q against the fixture's Q is printed only.
*!
*! The command is distributed, so this builds build/ldwlsmv.mlib from src/mata first (as
*! test_esem_canon.do does) and runs against the library and src/ado. Both adopath entries are
*! removed at the end.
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
capture noisily do "tests/dwlsmv_assert.mata"
if _rc {
    display as error "test_esem_rotate: tests/dwlsmv_assert.mata failed to load"
    exit 9
}

local nfail 0

* ---- one C4 case: translate (metric unitvariance), then the Mata check -------------------------------
capture program drop tr_case
program tr_case
    args c K blk model opts perm
    import delimited using "fixtures/data/esem_`c'.csv", clear varnames(1) delimiters(",")
    capture noisily _dwlsmv_translate , paths(`model') semopts(`opts') metric(unitvariance) efa(`blk')
    if _rc {
        display as error "  case `c': _dwlsmv_translate rc " _rc
        c_local tr_bad 1
        exit
    }
    local canon `"`r(canon)'"'
    local nf 1
    capture noisily mata: st_local("nf", strofreal(tr_runcase("`c'", st_local("canon"), "`blk'", "`perm'", `K')))
    c_local tr_bad `nf'
end

* ---- reference fixture, read before any data replace it (stringcols, comma, strtoreal) ----------------
import delimited using "fixtures/expected/lavaan_esem.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TR_C = st_sdata(., "case")
mata: TR_Q = st_sdata(., "quantity")
mata: TR_L = st_sdata(., "label")
mata: TR_V = strtoreal(st_sdata(., "value"))

mata:

// ---- small helpers -------------------------------------------------------------------------------

real scalar tr_ok(string scalar lbl, real scalar cond)
{
    if (cond) {
        printf("{txt}  %s: ok\n", lbl)
        return(0)
    }
    printf("{err}  %s: FAILED\n", lbl)
    return(1)
}

// equal, missing equal to missing, same shape
real scalar tr_same(real matrix x, real matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    if (rows(x) == 0 | cols(x) == 0) {
        return(1)
    }
    return(all((x :== y) :| ((x :>= .) :& (y :>= .))))
}

real scalar tr_samestr(string matrix x, string matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    return(all(x :== y))
}

// the largest absolute difference, missing if either has a missing value
real scalar tr_maxdiff(real matrix x, real matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(.)
    }
    if (missing(x) | missing(y)) {
        return(.)
    }
    return(max(abs(x :- y)))
}

real scalar tr_pos(string rowvector v, string scalar x)
{
    real rowvector k

    k = selectindex(v :== x)
    if (length(k) == 0) {
        return(0)
    }
    return(k[1])
}

// the column of a stripe with the given (equation, name), 0 if none or more than one
real scalar tr_col(string matrix stp, string scalar eq, string scalar nm)
{
    real colvector k

    k = selectindex((stp[., 1] :== eq) :& (stp[., 2] :== nm))
    if (rows(k) != 1) {
        return(0)
    }
    return(k)
}

// the value of the column (eq, nm), missing if there is none
real scalar tr_v(real rowvector v, string matrix s, string scalar eq, string scalar nm)
{
    real scalar j

    j = tr_col(s, eq, nm)
    if (j == 0) {
        return(.)
    }
    return(v[j])
}

real scalar tr_get(string scalar c, string scalar q, string scalar l)
{
    external string colvector TR_C, TR_Q, TR_L
    external real colvector TR_V
    real colvector k

    k = selectindex((TR_C :== c) :& (TR_Q :== q) :& (TR_L :== l))
    if (rows(k) != 1) {
        return(.)
    }
    return(TR_V[k])
}

// lavaan's parameter label -> (equation, name) of dwlsmv's e(b) stripe: F1=~y1 -> (y1, F1); G~F1 -> (G, F1);
// F2~~F1 -> (/, cov(F1,F2)) with the factors in the factor line's order; y5~~y2 -> (/, cov(e.y2,e.y5)) with
// the items in the indicator line's order; y1|t2 -> (/y1, cut2)
string rowvector tr_lab2name(string scalar lab, string rowvector ind, string rowvector fac)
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
            if (tr_pos(ind, a) < tr_pos(ind, z)) {
                u = a
                v = z
            }
            else {
                u = z
                v = a
            }
            return(("/", "cov(e." + u + ",e." + v + ")"))
        }
        if (tr_pos(fac, a) < tr_pos(fac, z)) {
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

// ---- the unrotated table of one case: fit, bn, fit indices ------------------------------------------
// canon: _dwlsmv_translate's text (metric unitvariance); returns the echelon text ("" on a failure,
// reported); fills the Stata matrix bnname with every table row (free values from the fit, fixed ones
// from the table) and its stripe, as dwlsmv_m11_fit() does, and the external TR_FI = (T3, df, rmsea,
// cfi, tli)
string scalar tr_fit(string scalar canon, string scalar efalist, real scalar K, string scalar bnname)
{
    external real rowvector TR_FI
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit    scalar fit
    string rowvector lines, ind, fac
    string matrix stp
    string scalar out
    real matrix Y
    real colvector endo
    real rowvector bvec, fi, bb
    real scalar i, p

    lines = select(tokens(canon, ";"), tokens(canon, ";") :!= ";")
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    p     = cols(ind)
    Y     = st_data(., ind)
    st    = dwls_sample_stats(Y, J(p, 1, K))
    st_local("efamsg", "<unset>")
    out = dwlsmv_m11_efa_canon(canon, efalist)
    if (st_local("efamsg") != "") {
        printf("{err}  tr_fit: refused or efamsg not set: '%s'\n", st_local("efamsg"))
        return("")
    }
    par = dwls_identify(subinstr(out, ";", char(10)), st.map)
    fit = dwls_fit(st, par)
    if (fit.converged != 1) {
        printf("{err}  tr_fit: dwls_fit() did not converge\n")
        return("")
    }
    dwls_inference(fit)
    // dwlsmv_m11_fit()'s reading of which factors are endogenous: a beta row (no covariate here)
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
    st_matrix(bnname, bvec)
    st_matrixcolstripe(bnname, stp)
    bb = dwlsmv_fitidx_base(st)
    fi = dwlsmv_fitidx(fit.T3, fit.T3_df, st.N - 1, 1, bb[1], bb[2])
    TR_FI = (fit.T3, fit.T3_df, fi[1], fi[2], fi[3])
    return(out)
}

// the common part of the implied covariance matrix of the items from an e(b)-like vector and stripe:
// Lambda Phi Lambda' + the residual covariances, Phi = (I-B)^-1 Psi (I-B)^-1'. A block factor with no
// variance row (the rotated e(b) does not post it) has variance 1. Independent of dwlsmv's production
// parsing: it reads the names itself.
real matrix tr_sigma(real rowvector b, string matrix stp, string rowvector ind,
                     string rowvector fac, string rowvector blk)
{
    real matrix Lam, Bm, Psi, R, IBi
    real rowvector hasv
    string scalar e1, e2, inner, a, z
    real scalar i, p, n, c, ia, iz, k

    p    = cols(ind)
    n    = cols(fac)
    Lam  = J(p, n, 0)
    Bm   = J(n, n, 0)
    Psi  = J(n, n, 0)
    R    = J(p, p, 0)
    hasv = J(1, n, 0)
    for (i = 1; i <= cols(b); i++) {
        e1 = stp[i, 1]
        e2 = stp[i, 2]
        if (e1 != "/") {
            if (substr(e1, 1, 1) == "/") {
                continue
            }
            if (anyof(ind, e1)) {
                Lam[tr_pos(ind, e1), tr_pos(fac, e2)] = b[i]
            }
            else {
                Bm[tr_pos(fac, e1), tr_pos(fac, e2)] = b[i]
            }
            continue
        }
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
        if (anyof(ind, a)) {
            ia = tr_pos(ind, a)
            iz = tr_pos(ind, z)
            R[ia, iz] = b[i]
            R[iz, ia] = b[i]
        }
        else {
            ia = tr_pos(fac, a)
            iz = tr_pos(fac, z)
            Psi[ia, iz] = b[i]
            Psi[iz, ia] = b[i]
            if (ia == iz) {
                hasv[ia] = 1
            }
        }
    }
    for (k = 1; k <= n; k++) {
        if (anyof(blk, fac[k])) {
            if (!hasv[k]) {
                Psi[k, k] = 1
            }
        }
    }
    IBi = luinv(I(n) - Bm)
    return(Lam * (IBi * Psi * IBi') * Lam' + R)
}

// every column of v1 against the column of the same name in v2: exact, or the estimate tier
// (1e-5 abs + 1e-4 rel). Returns the number of failures; prints the worst ratio when not exact.
real scalar tr_cmpnb(string scalar lbl, real rowvector v1, string matrix s1,
                     real rowvector v2, string matrix s2, real scalar exact)
{
    real scalar j, k, nf, r, worst
    string scalar wl

    nf    = 0
    worst = 0
    wl    = ""
    if (cols(v1) != cols(v2)) {
        printf("{err}  %s: %g columns against %g\n", lbl, cols(v1), cols(v2))
        nf++
    }
    for (j = 1; j <= cols(v1); j++) {
        k = tr_col(s2, s1[j, 1], s1[j, 2])
        if (k == 0) {
            printf("{err}  %s: no column %s:%s in the other\n", lbl, s1[j, 1], s1[j, 2])
            nf++
            continue
        }
        if (missing(v1[j]) | missing(v2[k])) {
            printf("{err}  %s: a missing value at %s:%s\n", lbl, s1[j, 1], s1[j, 2])
            nf++
            continue
        }
        if (exact) {
            if (v1[j] != v2[k]) {
                printf("{err}  %s: %s:%s differs, %g against %g\n", lbl, s1[j, 1], s1[j, 2], v1[j], v2[k])
                nf++
            }
        }
        else {
            r = abs(v1[j] - v2[k]) / (1e-5 + 1e-4 * abs(v2[k]))
            if (r > worst) {
                worst = r
                wl    = s1[j, 1] + ":" + s1[j, 2]
            }
            if (r > 1) {
                nf++
            }
        }
    }
    if (!exact) {
        printf("{txt}  %s: worst ratio %9.2e of the estimate tier at %s\n", lbl, worst, wl)
    }
    return(nf)
}

// the release A routine, verbatim (its body at the commit before session 13, renamed), kept ONLY as the
// oracle of check 2: the extended dwlsmv_m11_efa_rotate() must equal it bit for bit on a pure block
void tr_old_rotate(string scalar bn, string scalar canon,
                   string scalar epsilon, string scalar rstarts,
                   string scalar newbn, string scalar lamn,
                   string scalar phin, string scalar efalist)
{
    string rowvector lines, fac, ind, lab
    string matrix stp, nst
    real rowvector b, info, nb
    real matrix A, L, Phi
    real scalar i, j, k, p, m, eps, ns, n

    lines = select(tokens(canon, ";"), tokens(canon, ";") :!= ";")
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    lab   = tokens(efalist)
    p     = cols(ind)
    m     = cols(fac)
    b     = st_matrix(bn)
    stp   = st_matrixcolstripe(bn)
    st_local("rot_stage", "read")

    A = J(p, m, .)
    for (i = 1; i <= cols(b); i++) {
        j = selectindex(ind :== stp[i, 1])
        k = selectindex(fac :== stp[i, 2])
        if (length(j) == 1 & length(k) == 1) {
            A[j, k] = b[i]
        }
    }
    if (missing(A)) {
        _error("dwlsmv: internal error, a loading of the EFA block is not in e(b)")
    }
    st_local("rot_inadm", strofreal(any(rowsum(A:^2) :> 1)))

    eps = (epsilon == "" ? (m == 2 ? 1e-4 : (m == 3 ? 1e-3 : 1e-2)) : strtoreal(epsilon))
    ns  = (rstarts == "" ? 30 : strtoreal(rstarts))
    st_local("rot_stage", "rotate")
    L   = dwlsmv_geomin(A, eps, ns, Phi, info)
    st_local("rot_stage", "post")

    n   = 0
    nb  = J(1, cols(b), .)
    nst = J(cols(b), 2, "")
    for (i = 1; i <= cols(b); i++) {
        j = selectindex(ind :== stp[i, 1])
        k = selectindex(lab :== stp[i, 2])
        if (length(j) == 1 & length(k) == 1) {
            n++
            nb[n]     = L[j, k]
            nst[n, .] = stp[i, .]
        }
    }
    for (i = 1; i <= cols(b); i++) {
        if (substr(stp[i, 2], 1, 4) == "cov(") {
            j = selectindex(lab :== substr(stp[i, 2], 5, strpos(stp[i, 2], ",") - 5))
            k = selectindex(lab :== substr(stp[i, 2], strpos(stp[i, 2], ",") + 1,
                                           strlen(stp[i, 2]) - strpos(stp[i, 2], ",") - 1))
            n++
            nb[n]     = Phi[j, k]
            nst[n, .] = stp[i, .]
        }
    }
    for (i = 1; i <= cols(b); i++) {
        if (substr(stp[i, 1], 1, 1) == "/" & substr(stp[i, 2], 1, 3) == "cut") {
            n++
            nb[n]     = b[i]
            nst[n, .] = stp[i, .]
        }
    }
    st_matrix(newbn, nb[1, 1..n])
    st_matrixcolstripe(newbn, nst[1..n, .])
    st_matrix(lamn, L)
    st_matrixrowstripe(lamn, (J(p, 1, ""), ind'))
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

string rowvector tr_locals()
{
    return((st_local("rot_stage"), st_local("rot_inadm"), st_local("rot_starts"), st_local("rot_converged"),
            st_local("rot_minima"), st_local("rot_atbest"), st_local("rot_Q"), st_local("rot_gpnorm"),
            st_local("rot_eps"), st_local("rot_gap")))
}

// ---- check 1: one C4 case --------------------------------------------------------------------------
// perm: "" or a permutation of the indicator line; the whole run is repeated with the indicator line
// (and the data columns) permuted and the rotated e(b) compared by name
real scalar tr_runcase(string scalar c, string scalar canon, string scalar efalist, string scalar perm,
                       real scalar K)
{
    external real rowvector TR_FI
    external string colvector TR_C, TR_Q, TR_L
    external real colvector TR_V
    string rowvector lines, ind, fac, blk, key, lines2, pl, il
    string matrix nst, stp0, nst2, nmat
    string scalar out, out2, canon2
    real rowvector nbv, b0, fi, used, nbv2, idx, nul
    real matrix lam, phi, S0, S1
    real scalar nf, k, j, m, r, worst, nest, nunm, d, x, y, wl, i
    string scalar wlab

    nf  = 0
    out = tr_fit(canon, efalist, K, "tr_b")
    if (out == "") {
        return(1)
    }
    fi    = TR_FI
    lines = select(tokens(out, ";"), tokens(out, ";") :!= ";")
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    blk   = J(1, 0, "")
    for (k = 1; k <= cols(fac); k++) {
        if (anyof(tokens(efalist), fac[k])) {
            blk = blk, fac[k]
        }
    }
    m   = cols(blk)
    b0  = st_matrix("tr_b")
    stp0 = st_matrixcolstripe("tr_b")

    dwlsmv_m11_efa_rotate("tr_b", out, "", "", "tr_nb", "tr_lam", "tr_phi", efalist)
    nbv = st_matrix("tr_nb")
    nst = st_matrixcolstripe("tr_nb")
    lam = st_matrix("tr_lam")
    phi = st_matrix("tr_phi")

    // every est row of the fixture, by name, at the estimate tier; no alignment step
    used  = J(1, cols(nbv), 0)
    worst = 0
    wlab  = ""
    nest  = 0
    for (k = 1; k <= rows(TR_C); k++) {
        if (TR_C[k] != c | TR_Q[k] != "est") {
            continue
        }
        nest++
        key = tr_lab2name(TR_L[k], ind, fac)
        j   = tr_col(nst, key[1], key[2])
        if (j == 0) {
            printf("{err}  case %s: fixture row %s has no column %s:%s in the rotated e(b)\n", c, TR_L[k], key[1], key[2])
            nf++
            continue
        }
        if (used[j]) {
            printf("{err}  case %s: the column %s:%s is the target of two fixture rows\n", c, key[1], key[2])
            nf++
        }
        used[j] = 1
        x = nbv[j]
        y = TR_V[k]
        if (missing(x) | missing(y)) {
            printf("{err}  case %s: %s is missing (estimate %g, fixture %g)\n", c, TR_L[k], x, y)
            nf++
            continue
        }
        r = abs(x - y) / (1e-5 + 1e-4 * abs(y))
        if (r > worst) {
            worst = r
            wlab  = TR_L[k]
        }
        if (r > 1) {
            printf("{err}  case %s: %s is %g, lavaan %g, ratio %g of the estimate tier\n", c, TR_L[k], x, y, r)
            nf++
        }
    }
    // the columns without a fixture row are exactly the fixed variances (1)
    nunm = 0
    for (j = 1; j <= cols(nbv); j++) {
        if (used[j]) {
            continue
        }
        nunm++
        if (nst[j, 1] != "/") {
            printf("{err}  case %s: column %s:%s of e(b) has no fixture row\n", c, nst[j, 1], nst[j, 2])
            nf++
        }
        else if (substr(nst[j, 2], 1, 4) != "var(") {
            printf("{err}  case %s: column %s%s of e(b) has no fixture row\n", c, nst[j, 1], nst[j, 2])
            nf++
        }
        else if (!(abs(nbv[j] - 1) <= 1e-8)) {
            printf("{err}  case %s: %s is %g, a fixed unit variance expected\n", c, nst[j, 2], nbv[j])
            nf++
        }
    }
    printf("{txt}  case %s: %g fixture est rows, %g e(b) columns (%g unit variances), worst ratio %9.2e (%s) of the estimate tier\n",
           c, nest, cols(nbv), nunm, worst, wlab)
    nf = nf + tr_ok("case " + c + ": no block variance column in e(b)",
                    !anyof(nst[., 2], "var(" + blk[1] + ")") & m >= 1)

    // T3, df, the fit indices
    d = tr_get(c, "test", "df")
    nf = nf + tr_ok("case " + c + ": df exact", !missing(d) & fi[2] == d)
    r = abs(fi[1] - tr_get(c, "test", "T3")) / (1e-6 + 1e-5 * abs(tr_get(c, "test", "T3")))
    nf = nf + tr_ok("case " + c + ": T3 within 1e-6 abs + 1e-5 rel (ratio " + strofreal(r, "%9.2e") + ")", !missing(r) & r <= 1)
    pl = ("rmsea.scaled", "cfi.scaled", "tli.scaled")
    for (k = 1; k <= 3; k++) {
        y = tr_get(c, "fit", pl[k])
        r = abs(fi[2 + k] - y) / (1e-6 + 1e-5 * abs(y))
        nf = nf + tr_ok("case " + c + ": " + pl[k] + " within 1e-6 abs + 1e-5 rel (ratio " + strofreal(r, "%9.2e") + ")",
                        !missing(r) & r <= 1)
    }

    // the order indices of the posted block columns (lavaan's "index", on the block's own rows)
    idx = dwlsmv_geomin_index(lam)
    il  = J(1, 0, "")
    for (k = 1; k <= m; k++) {
        y = tr_get(c, "order", "index_F" + strofreal(k))
        nf = nf + tr_ok("case " + c + ": order index of column " + strofreal(k) + " is " + strofreal(y) + " (got " + strofreal(idx[k]) + ")",
                        !missing(y) & idx[k] == y)
    }
    nf = nf + tr_ok("case " + c + ": rot_eps is the fixture's", abs(strtoreal(st_local("rot_eps")) - tr_get(c, "rot", "eps")) <= 1e-15)
    printf("{txt}  case %s: rot_Q %s, fixture Q %9.6f (printed, not asserted)\n", c, st_local("rot_Q"), tr_get(c, "rot", "Q"))

    // e(Lambda), e(Phi) are e(b)'s entries, exactly
    nul  = J(1, 0, .)
    nmat = st_matrixrowstripe("tr_lam")
    il   = nmat[., 2]'
    for (i = 1; i <= rows(lam); i++) {
        for (k = 1; k <= m; k++) {
            j = tr_col(nst, il[i], blk[k])
            if (j == 0) {
                nul = nul, .
            }
            else {
                nul = nul, (nbv[j] == lam[i, k])
            }
        }
    }
    nf = nf + tr_ok("case " + c + ": e(Lambda) is e(b)'s block loadings exactly", !missing(nul) & all(nul :== 1))
    nul = J(1, 0, .)
    for (k = 2; k <= m; k++) {
        for (j = 1; j < k; j++) {
            i = tr_col(nst, "/", "cov(" + blk[j] + "," + blk[k] + ")")
            if (i == 0) {
                nul = nul, .
            }
            else {
                nul = nul, (nbv[i] == phi[k, j] & phi[k, j] == phi[j, k])
            }
        }
    }
    nf = nf + tr_ok("case " + c + ": e(Phi) is e(b)'s factor correlations exactly (and symmetric)", !missing(nul) & all(nul :== 1))
    nf = nf + tr_ok("case " + c + ": diag(Phi) is 1", tr_maxdiff(diagonal(phi), J(m, 1, 1)) <= 1e-12)

    // the implied covariance before and after the rotation
    S0 = tr_sigma(b0, stp0, ind, fac, blk)
    S1 = tr_sigma(nbv, nst, ind, fac, blk)
    d  = tr_maxdiff(S0, S1)
    nf = nf + tr_ok("case " + c + ": Lambda Phi Lambda' + rescov is the same before and after the rotation (max diff " +
                    strofreal(d, "%9.2e") + " <= 1e-9)", !missing(d) & d <= 1e-9)

    // the permuted indicator line (outside items moved; the block items keep their relative order)
    if (perm != "") {
        pl = tokens(perm)
        if (cols(pl) != cols(ind)) {
            printf("{err}  case %s: perm has %g items, the indicator line %g (test bug)\n", c, cols(pl), cols(ind))
            return(nf + 1)
        }
        if (!all(sort(pl', 1) :== sort(ind', 1))) {
            printf("{err}  case %s: perm is not a permutation of the indicator line (test bug)\n", c)
            return(nf + 1)
        }
        lines2 = select(tokens(canon, ";"), tokens(canon, ";") :!= ";")
        lines2[2] = "ind " + invtokens(pl)
        canon2 = invtokens(lines2, ";")
        out2 = tr_fit(canon2, efalist, K, "tr_b2")
        if (out2 == "") {
            return(nf + 1)
        }
        dwlsmv_m11_efa_rotate("tr_b2", out2, "", "", "tr_nb2", "tr_lam2", "tr_phi2", efalist)
        nbv2 = st_matrix("tr_nb2")
        nst2 = st_matrixcolstripe("tr_nb2")
        nf = nf + tr_cmpnb("case " + c + " permuted indicator line", nbv, nst, nbv2, nst2, 0)
    }
    return(nf)
}

// ---- check 2: release A regression ------------------------------------------------------------------
real scalar tr_pure(string scalar canon, string scalar efalist, real scalar K)
{
    string scalar out
    string rowvector l1, l2
    real scalar nf, k

    nf  = 0
    st_local("efaout", "<unset>")
    out = tr_fit(canon, efalist, K, "tr_p0")
    if (out == "") {
        return(1)
    }
    nf = nf + tr_ok("pure block: efaout is 0", st_local("efaout") == "0")
    dwlsmv_m11_efa_rotate("tr_p0", out, "", "", "tr_pn", "tr_pl", "tr_pp", efalist)
    l1 = tr_locals()
    tr_old_rotate("tr_p0", out, "", "", "tr_on", "tr_ol", "tr_op", efalist)
    l2 = tr_locals()
    nf = nf + tr_ok("pure block: e(b) values bit for bit the release A routine's", tr_same(st_matrix("tr_pn"), st_matrix("tr_on")))
    nf = nf + tr_ok("pure block: e(b) stripe the release A routine's", tr_samestr(st_matrixcolstripe("tr_pn"), st_matrixcolstripe("tr_on")))
    nf = nf + tr_ok("pure block: e(Lambda) bit for bit, stripes equal",
                    tr_same(st_matrix("tr_pl"), st_matrix("tr_ol")) &
                    tr_samestr(st_matrixrowstripe("tr_pl"), st_matrixrowstripe("tr_ol")) &
                    tr_samestr(st_matrixcolstripe("tr_pl"), st_matrixcolstripe("tr_ol")))
    nf = nf + tr_ok("pure block: e(Phi) bit for bit, stripes equal",
                    tr_same(st_matrix("tr_pp"), st_matrix("tr_op")) &
                    tr_samestr(st_matrixrowstripe("tr_pp"), st_matrixrowstripe("tr_op")) &
                    tr_samestr(st_matrixcolstripe("tr_pp"), st_matrixcolstripe("tr_op")))
    for (k = 1; k <= cols(l1); k++) {
        nf = nf + tr_ok("pure block: local " + strofreal(k) + " of rot_stage .. rot_gap equal", l1[k] == l2[k])
    }
    nf = nf + tr_ok("pure block: the last stage reached is post", l1[1] == "post")
    return(nf)
}

// the public fit's e(b), e(Lambda), e(Phi) against the routine's on the Mata route's fit of the same model
real scalar tr_pub()
{
    real scalar nf, d

    nf = 0
    nf = nf + tr_ok("public efa(): e(b) stripe is the routine's", tr_samestr(st_matrixcolstripe("e(b)"), st_matrixcolstripe("tr_pn")))
    d  = mreldif(st_matrix("e(b)"), st_matrix("tr_pn"))
    nf = nf + tr_ok("public efa(): e(b) values within 1e-8 of the routine's (mreldif " + strofreal(d, "%9.2e") + ")", !missing(d) & d <= 1e-8)
    d  = mreldif(st_matrix("e(Lambda)"), st_matrix("tr_pl"))
    nf = nf + tr_ok("public efa(): e(Lambda) within 1e-8 (mreldif " + strofreal(d, "%9.2e") + ")", !missing(d) & d <= 1e-8)
    d  = mreldif(st_matrix("e(Phi)"), st_matrix("tr_pp"))
    nf = nf + tr_ok("public efa(): e(Phi) within 1e-8 (mreldif " + strofreal(d, "%9.2e") + ")", !missing(d) & d <= 1e-8)
    nf = nf + tr_ok("public efa(): e(Lambda) and e(Phi) stripes are the routine's",
                    tr_samestr(st_matrixrowstripe("e(Lambda)"), st_matrixrowstripe("tr_pl")) &
                    tr_samestr(st_matrixcolstripe("e(Lambda)"), st_matrixcolstripe("tr_pl")) &
                    tr_samestr(st_matrixrowstripe("e(Phi)"), st_matrixrowstripe("tr_pp")))
    return(nf)
}

// ---- check 3: dwlsmv_geomin()'s optional arguments and dwlsmv_geomin_post() -------------------------------
real scalar tr_geo()
{
    real matrix A, A2, L5, L7, L9, L0, P5, P7, P9, P0, T7, T9, T0, Lp, Tp, B, Q, P3
    real rowvector I5, I7, I9, I0
    real colvector l1
    real scalar nf, d

    nf = 0
    // the key 1 construction: block-own means 2.5 and 3
    A  = (.7, .1 \ .1, .1 \ .1, .7 \ .7, .1 \ .1, .1 \ .1, .1)
    L5 = dwlsmv_geomin(A, 1e-4, 30, P5, I5)
    L7 = dwlsmv_geomin(A, 1e-4, 30, P7, I7, ., T7)
    nf = nf + tr_ok("geomin: Tf asked for, L unchanged bit for bit", tr_same(L5, L7))
    nf = nf + tr_ok("geomin: Tf asked for, Phi and info unchanged bit for bit", tr_same(P5, P7) & tr_same(I5, I7))
    L0 = dwlsmv_geomin(A, 1e-4, 30, P0, I0, 10000, T0)
    nf = nf + tr_ok("geomin: maxit 10000 given equals maxit missing", tr_same(L0, L7) & tr_same(T0, T7))
    d  = tr_maxdiff(L7, A * luinv(T7'))
    nf = nf + tr_ok("geomin: Lambda = A (Tf')^-1 (max diff " + strofreal(d, "%9.2e") + " <= 1e-12)", !missing(d) & d <= 1e-12)
    nf = nf + tr_ok("geomin: Phi = Tf'Tf exactly", tr_same(P7, T7' * T7))
    nf = nf + tr_ok("geomin: every column of Lambda has a nonnegative sum, columns of Tf unit length",
                    all(colsum(L7) :>= 0) & tr_maxdiff(colsum(T7 :^ 2), J(1, 2, 1)) <= 1e-12)
    B  = (.5, .3)
    Q  = (.3, .1)
    L9 = dwlsmv_geomin(A, 1e-4, 30, P9, I9, ., T9, B, Q)
    nf = nf + tr_ok("geomin: key 5 data given, no tie, L, Phi, info and Tf unchanged bit for bit",
                    tr_same(L5, L9) & tr_same(P5, P9) & tr_same(I5, I9) & tr_same(T7, T9))
    L0 = dwlsmv_geomin(A, 1e-4, 30, P0, I0, ., T0, J(0, 2, .), J(0, 2, .))
    nf = nf + tr_ok("geomin: no outside factor (0 rows), unchanged bit for bit", tr_same(L5, L0) & tr_same(P5, P0) & tr_same(T7, T0))
    // m = 1: Tf = -1 when the column is reflected
    L0 = dwlsmv_geomin((-.6 \ -.5 \ -.7), 1e-2, 30, P0, I0, ., T0)
    nf = nf + tr_ok("geomin m = 1: a negative column is reflected, Tf = -1, Phi = 1", tr_same(L0, (.6 \ .5 \ .7)) & T0[1, 1] == -1 & P0[1, 1] == 1)
    L0 = dwlsmv_geomin((.6 \ .5 \ .7), 1e-2, 30, P0, I0, ., T0)
    nf = nf + tr_ok("geomin m = 1: a positive column, Tf = 1", tr_same(L0, (.6 \ .5 \ .7)) & T0[1, 1] == 1)

    // dwlsmv_geomin_post() on a constructed exact tie: identical columns, T0 = I, so Phi = I and the loading
    // columns tie in keys 1-4 exactly; key 5 decides, through the sign rule
    l1 = (.40 \ .45 \ .50 \ .40 \ .45 \ .50)
    A2 = (l1, l1)
    dwlsmv_geomin_post(A2, I(2), (.40, .10), (0, 0), 1, Lp, Tp)
    nf = nf + tr_ok("post: B_oe = (.40, .10): the order is kept (Tf = I)", tr_same(Tp, I(2)) & tr_same(Lp, A2))
    dwlsmv_geomin_post(A2, I(2), (.10, .40), (0, 0), 1, Lp, Tp)
    nf = nf + tr_ok("post: B_oe = (.10, .40): the columns are swapped (decreasing B_oe)", tr_same(Tp, (0, 1 \ 1, 0)))
    dwlsmv_geomin_post(A2, I(2), (.20, .20), (.10, .30), 1, Lp, Tp)
    nf = nf + tr_ok("post: B_oe tied, Psi_oe = (.10, .30): Psi_oe decides, larger first", tr_same(Tp, (0, 1 \ 1, 0)))
    dwlsmv_geomin_post(A2, I(2), (.40, .10), (.10, .90), 1, Lp, Tp)
    nf = nf + tr_ok("post: B_oe before Psi_oe: B_oe = (.40, .10) beats Psi_oe = (.10, .90)", tr_same(Tp, I(2)))
    dwlsmv_geomin_post(A2, I(2), (.40, .10), (.10, .90), 0, Lp, Tp)
    nf = nf + tr_ok("post: without key 5 (use5 = 0) the arrangement does not depend on B_oe", tr_same(Tp, I(2)) | tr_same(Tp, (0, 1 \ 1, 0)))
    dwlsmv_geomin_post(A2, I(2), (.10, .40), (.10, .90), 0, Lp, T0)
    nf = nf + tr_ok("post: without key 5, B_oe = (.40, .10) and (.10, .40) give the same T", tr_same(Tp, T0))
    // the sign rule: columns with negative sums are reflected, and B_oe with them (Tb1 = -I)
    dwlsmv_geomin_post(-A2, I(2), (.40, .10), (0, 0), 1, Lp, Tp)
    nf = nf + tr_ok("post: reflected columns, B_oe = (.40, .10) becomes (-.40, -.10), whose larger-first order is swapped: Tf = (0,-1 \ -1,0)",
                    tr_same(Tp, (0, -1 \ -1, 0)) & tr_same(Lp, A2))
    dwlsmv_geomin_post(-A2, I(2), (.10, .40), (0, 0), 1, Lp, Tp)
    nf = nf + tr_ok("post: reflected columns, B_oe = (.10, .40) becomes (-.10, -.40): the order is kept, Tf = -I",
                    tr_same(Tp, -I(2)))
    // m = 3, three identical columns
    l1 = (.40 \ .45 \ .50 \ .40 \ .45 \ .50 \ .40 \ .45 \ .50)
    P3 = I(3)
    P3 = P3[., (2, 3, 1)]
    dwlsmv_geomin_post((l1, l1, l1), I(3), (.10, .40, .25), J(1, 3, 0), 1, Lp, Tp)
    nf = nf + tr_ok("post m = 3: B_oe = (.10, .40, .25) puts the columns in the order 2, 3, 1", tr_same(Tp, P3))

    // the error paths, rc 3498 exactly, are in the .do file body (capture of a Mata abort)
    return(nf)
}

// ---- check 4: key 5 in dwlsmv_geomin_colorder() ------------------------------------------------------
// v[o]: the entries of v in the order o
real rowvector tr_pick(real rowvector v, real rowvector o)
{
    return(v[o])
}

real scalar tr_key5()
{
    real matrix L, Phi, Br, Qr, Br1, Qr1
    real colvector l1, l9
    real rowvector o, o2, ord0a, ord0b
    real scalar nf

    nf = 0
    l1  = (.40 \ .45 \ .50 \ .40 \ .45 \ .50)
    l9  = (.40 \ .45 \ .50 \ .40 \ .45 \ .50 \ .40 \ .45 \ .50)
    L   = (l1, l1)
    Phi = (1, .3 \ .3, 1)

    // (a) es5-4's construction (model a), m = 2: one outside row, B_oe (.40, .10) in either column order
    Qr = (0, 0)
    o  = dwlsmv_geomin_colorder(L, Phi, (.40, .10), Qr)
    o2 = dwlsmv_geomin_colorder(L, Phi, (.10, .40), Qr)
    nf = nf + tr_ok("key 5 (a) m=2: B_oe (.40, .10) posted as (.40, .10)", tr_same(tr_pick((.40, .10), o), (.40, .10)))
    nf = nf + tr_ok("key 5 (a) m=2: B_oe (.10, .40) posted as (.40, .10), decreasing", tr_same(tr_pick((.10, .40), o2), (.40, .10)))
    ord0a = dwlsmv_geomin_colorder(L, Phi)
    ord0b = dwlsmv_geomin_colorder(L, Phi)
    nf = nf + tr_ok("key 5 (a) m=2: without key 5 the order is the same whatever B_oe (keys 1-4 tie), so B_oe posts different values",
                    tr_same(ord0a, ord0b) & (tr_pick((.40, .10), ord0a) != tr_pick((.10, .40), ord0b)))
    // m = 3: the third column differs, columns 1 and 2 tie
    L   = (l9, l9, J(9, 1, .3))
    Phi = (1, .3, .2 \ .3, 1, .2 \ .2, .2, 1)
    o   = dwlsmv_geomin_colorder(L, Phi, (.40, .10, .25), J(1, 3, 0))
    o2  = dwlsmv_geomin_colorder(L, Phi, (.10, .40, .25), J(1, 3, 0))
    nf = nf + tr_ok("key 5 (a) m=3: B_oe (.40, .10, .25) -> (.40, .10, .25)", tr_same(tr_pick((.40, .10, .25), o), (.40, .10, .25)))
    nf = nf + tr_ok("key 5 (a) m=3: B_oe (.10, .40, .25) -> (.40, .10, .25), the third column stays third", tr_same(tr_pick((.10, .40, .25), o2), (.40, .10, .25)) & o2[3] == 3)

    // (b) the ac construction: B_oe tied exactly (factor h's row), Psi_oe different (factor g's row)
    L   = (l1, l1)
    Phi = (1, .3 \ .3, 1)
    Br  = (0, 0 \ .35, .35)
    Qr1 = (.30, .10 \ 0, 0)
    Qr  = (.10, .30 \ 0, 0)
    o   = dwlsmv_geomin_colorder(L, Phi, Br, Qr1)
    o2  = dwlsmv_geomin_colorder(L, Phi, Br, Qr)
    nf = nf + tr_ok("key 5 (b) m=2: B_oe tied, Psi_oe (.30, .10) -> (.30, .10)", tr_same(Qr1[., o], Qr1))
    nf = nf + tr_ok("key 5 (b) m=2: B_oe tied, Psi_oe (.10, .30) -> (.30, .10)", tr_same(Qr[., o2], Qr1))
    nf = nf + tr_ok("key 5 (b) m=2: without key 5 the two posted Psi_oe differ", tr_same(dwlsmv_geomin_colorder(L, Phi), dwlsmv_geomin_colorder(L, Phi)) &
                    Qr1[1, dwlsmv_geomin_colorder(L, Phi)] != Qr[1, dwlsmv_geomin_colorder(L, Phi)])
    L   = (l9, l9, J(9, 1, .3))
    Phi = (1, .3, .2 \ .3, 1, .2 \ .2, .2, 1)
    Br  = (0, 0, 0 \ .35, .35, .25)
    Qr1 = (.30, .10, .20 \ 0, 0, 0)
    Qr  = (.10, .30, .20 \ 0, 0, 0)
    o   = dwlsmv_geomin_colorder(L, Phi, Br, Qr1)
    o2  = dwlsmv_geomin_colorder(L, Phi, Br, Qr)
    nf = nf + tr_ok("key 5 (b) m=3: Psi_oe (.30, .10, .20) and (.10, .30, .20) -> (.30, .10, .20)",
                    tr_same(Qr1[., o], Qr1) & tr_same(Qr[., o2], Qr1))

    // (c) B_oe before Psi_oe
    L   = (l1, l1)
    Phi = (1, .3 \ .3, 1)
    o   = dwlsmv_geomin_colorder(L, Phi, (.40, .10), (.10, .90))
    o2  = dwlsmv_geomin_colorder(L, Phi, (.10, .40), (.90, .10))
    nf = nf + tr_ok("key 5 (c): B_oe decides before Psi_oe (B (.40,.10) beats Psi (.10,.90))", tr_same(o, (1, 2)))
    nf = nf + tr_ok("key 5 (c): and mirrored", tr_same(o2, (2, 1)))

    // (d) key 4 before key 5: m = 3, three identical loading columns, Phi asymmetric: key 4 picks (2, 1, 3)
    // whatever B_oe prefers
    L   = (l9, l9, l9)
    Phi = (1, .5, .1 \ .5, 1, .2 \ .1, .2, 1)
    o   = dwlsmv_geomin_colorder(L, Phi)
    nf = nf + tr_ok("key 5 (d): keys 1-4 alone pick the order (2, 1, 3) from Phi", tr_same(o, (2, 1, 3)))
    o   = dwlsmv_geomin_colorder(L, Phi, (.90, .10, .50), J(1, 3, 0))
    nf = nf + tr_ok("key 5 (d): key 5 does not override key 4 (B_oe prefers 1, 3, 2, Phi decides 2, 1, 3)", tr_same(o, (2, 1, 3)))

    // (e) three identical columns, all arrangements tied in key 4 (Phi symmetric under every permutation)
    Phi = (1, .3, .3 \ .3, 1, .3 \ .3, .3, 1)
    Br1 = (.10, .40, .25)
    o   = dwlsmv_geomin_colorder(L, Phi, Br1, J(1, 3, 0))
    nf = nf + tr_ok("key 5 (e): three columns, B_oe (.10, .40, .25) -> order (2, 3, 1)", tr_same(o, (2, 3, 1)))
    o   = dwlsmv_geomin_colorder(L, Phi, J(1, 3, .3), (.10, .50, .20))
    nf = nf + tr_ok("key 5 (e): B_oe tied, Psi_oe (.10, .50, .20) -> order (2, 3, 1)", tr_same(o, (2, 3, 1)))
    // two outside rows: each column read down its rows (factor g then h), columns compared in order
    Br  = (.2, .2, .2 \ .5, .1, .3)
    o   = dwlsmv_geomin_colorder(L, Phi, Br, J(2, 3, 0))
    nf = nf + tr_ok("key 5 (e): two outside rows, columns (.2,.5) (.2,.1) (.2,.3) -> order (1, 3, 2)", tr_same(o, (1, 3, 2)))
    Br  = (.2, .2, .2 \ .1, .5, .3)
    o   = dwlsmv_geomin_colorder(L, Phi, Br, J(2, 3, 0))
    nf = nf + tr_ok("key 5 (e): two outside rows, columns (.2,.1) (.2,.5) (.2,.3) -> order (2, 3, 1)", tr_same(o, (2, 3, 1)))

    // (f) inert without a tie, and without outside rows
    L   = (l9, l9 :* 1.1, l9 :* .5)
    Phi = (1, .3, .2 \ .3, 1, .2 \ .2, .2, 1)
    nf = nf + tr_ok("key 5 (f): no tie in keys 1-3, key 5 data change nothing",
                    tr_same(dwlsmv_geomin_colorder(L, Phi), dwlsmv_geomin_colorder(L, Phi, (.1, .9, .5), (.3, .2, .1))))
    L   = (l1, l1)
    Phi = (1, .3 \ .3, 1)
    nf = nf + tr_ok("key 5 (f): 0 outside rows is the two-argument call",
                    tr_same(dwlsmv_geomin_colorder(L, Phi), dwlsmv_geomin_colorder(L, Phi, J(0, 2, .), J(0, 2, .))))
    return(nf)
}

// ---- check 5: key 1, the paths and covariances by invariants, the groups, m = 1 -----------------------------
// a hand-built unrotated table. ind: the indicator line; A: p_e x m, row j the block item "yj"; the shared
// item y1 also loads on G (.4); outside items "o1".. load on G (.6); usecov 0: paths G <- F (pa), G endogenous;
// 1: covariances of G with the block (qa), G exogenous. Thresholds for y1 and o1. m = cols(A).
void tr_mkbn(string rowvector ind, real matrix A, real rowvector pa, real rowvector qa, real scalar usecov,
             string scalar bnname)
{
    string matrix stp
    real rowvector v
    real scalar j, k, m, r
    string scalar it

    m   = cols(A)
    stp = J(0, 2, "")
    v   = J(1, 0, .)
    for (j = 1; j <= cols(ind); j++) {
        it = ind[j]
        if (substr(it, 1, 1) == "y") {
            r = strtoreal(substr(it, 2, .))
            for (k = 1; k <= m; k++) {
                stp = stp \ (it, "F" + strofreal(k))
                v   = v, A[r, k]
            }
            if (it == "y1") {
                stp = stp \ (it, "G")
                v   = v, .4
            }
        }
        else {
            stp = stp \ (it, "G")
            v   = v, .6
        }
    }
    if (!usecov) {
        for (k = 1; k <= m; k++) {
            stp = stp \ ("G", "F" + strofreal(k))
            v   = v, pa[k]
        }
    }
    for (k = 1; k <= m; k++) {
        stp = stp \ ("/", "var(F" + strofreal(k) + ")")
        v   = v, 1
    }
    for (k = 2; k <= m; k++) {
        for (j = 1; j < k; j++) {
            stp = stp \ ("/", "cov(F" + strofreal(j) + ",F" + strofreal(k) + ")")
            v   = v, 0
        }
    }
    if (usecov) {
        for (k = 1; k <= m; k++) {
            stp = stp \ ("/", "cov(F" + strofreal(k) + ",G)")
            v   = v, qa[k]
        }
        stp = stp \ ("/", "var(G)")
        v   = v, 1
    }
    else {
        stp = stp \ ("/", "var(e.G)")
        v   = v, 1
    }
    stp = stp \ ("/y1", "cut1")
    v   = v, -.5
    stp = stp \ ("/o1", "cut1")
    v   = v, .2
    st_matrix(bnname, v)
    st_matrixcolstripe(bnname, stp)
}

real scalar tr_rot_hand(string scalar bn, string rowvector ind, string scalar facline, string scalar efalist,
                        string scalar sfx)
{
    dwlsmv_m11_efa_rotate(bn, "factor " + facline + ";ind " + invtokens(ind), "", "", "tr_hn" + sfx, "tr_hl" + sfx,
                          "tr_hp" + sfx, efalist)
    return(0)
}

real scalar tr_key1()
{
    string rowvector ind1, ind2
    real matrix A, lam, phi, Ld, Pd, nb1, nb2
    real rowvector B0, Q0, nv1, nv2, idxo, idxf, fullpos, info, br, pr, kinds
    string matrix s1, s2
    real scalar nf, k, j, d, m, s, nn

    nf   = 0
    A    = (.7, .1 \ .1, .1 \ .1, .7 \ .7, .1 \ .1, .1 \ .1, .1)
    B0   = (.5, .3)
    Q0   = (.30, .10)
    ind1 = ("y1", "y2", "y3", "o1", "o2", "o3", "o4", "o5", "o6", "y4", "y5", "y6")
    ind2 = ("y1", "y2", "y3", "y4", "y5", "y6", "o1", "o2", "o3", "o4", "o5", "o6")

    // paths G <- F1 F2: the outside items interleaved (block items at full positions 1, 2, 3, 10, 11, 12)
    // and last
    tr_mkbn(ind1, A, B0, Q0, 0, "tr_h1")
    tr_mkbn(ind2, A, B0, Q0, 0, "tr_h2")
    (void) tr_rot_hand("tr_h1", ind1, "F1 F2 G", "F1 F2", "1")
    (void) tr_rot_hand("tr_h2", ind2, "F1 F2 G", "F1 F2", "2")
    nv1 = st_matrix("tr_hn1")
    nv2 = st_matrix("tr_hn2")
    s1  = st_matrixcolstripe("tr_hn1")
    s2  = st_matrixcolstripe("tr_hn2")
    nf = nf + tr_ok("key 1: the interleaved and the trailing outside items post the same e(b), name by name, bit for bit",
                    tr_cmpnb("key 1 relisting", nv1, s1, nv2, s2, 1) == 0)
    lam = st_matrix("tr_hl1")
    phi = st_matrix("tr_hp1")
    Ld  = dwlsmv_geomin(A, 1e-4, 30, Pd, info)
    nf = nf + tr_ok("key 1: e(Lambda) is dwlsmv_geomin() on the block rows alone, bit for bit", tr_same(lam, Ld) & tr_same(phi, Pd))
    idxo = dwlsmv_geomin_index(lam)
    fullpos = (1, 2, 3, 10, 11, 12)
    idxf = J(1, 2, .)
    for (k = 1; k <= 2; k++) {
        s  = 0
        nn = 0
        for (j = 1; j <= rows(lam); j++) {
            if (abs(lam[j, k]) >= 0.8 * max(abs(lam[., k]))) {
                s  = s + fullpos[j]
                nn = nn + 1
            }
        }
        idxf[k] = s / nn
    }
    printf("{txt}  key 1: block-own means %g, %g; full-list means %g, %g\n", idxo[1], idxo[2], idxf[1], idxf[2])
    nf = nf + tr_ok("key 1: the posted columns have block-own means 2.5 and 3 (column 1 first)", idxo[1] == 2.5 & idxo[2] == 3)
    nf = nf + tr_ok("key 1: the construction discriminates: the full-list means are 5.5 and 3 (the old indexing would order them the other way)",
                    idxf[1] == 5.5 & idxf[2] == 3)
    nf = nf + tr_ok("key 1: the shared item y1 is one of the rows (e(Lambda) has 6 rows, the block items)", rows(lam) == 6 & cols(lam) == 2)

    // the rotated paths: Brot Phi Lambda' = B0 A' (G's covariance with the block items through the block,
    // which a rotation must not change; it fails if B_oe is rotated with T instead of (T')^-1, or loses the sign)
    br = (tr_v(nv1, s1, "G", "F1"), tr_v(nv1, s1, "G", "F2"))
    d  = tr_maxdiff(br * phi * lam', B0 * A')
    nf = nf + tr_ok("key 1: Brot Phi Lambda' = B0 A' (max diff " + strofreal(d, "%9.2e") + " <= 1e-12)", !missing(d) & d <= 1e-12)
    nf = nf + tr_ok("key 1: the rotated paths are not the unrotated ones", tr_maxdiff(br, B0) > 1e-3)
    // unchanged parameters, exactly
    kinds = (tr_v(nv1, s1, "y1", "G") == .4, tr_v(nv1, s1, "o3", "G") == .6, tr_v(nv1, s1, "/", "var(e.G)") == 1,
             tr_v(nv1, s1, "/y1", "cut1") == -.5, tr_v(nv1, s1, "/o1", "cut1") == .2)
    nf = nf + tr_ok("key 1: the shared item's outside loading, the outside loadings, var(e.G) and the thresholds are unchanged exactly",
                    all(kinds :== 1))
    nf = nf + tr_ok("key 1: the block variances are not posted", tr_col(s1, "/", "var(F1)") == 0 & tr_col(s1, "/", "var(F2)") == 0)
    nf = nf + tr_ok("key 1: e(b) has 12 + 1 + ... columns: 6x2 block + 7 outside loadings + 2 paths + cov + var(e.G) + 2 thresholds = 25",
                    cols(nv1) == 25)
    // the groups: loadings, then every other row but the block variances, then the thresholds
    kinds = J(1, cols(nv1), 2)
    for (k = 1; k <= cols(nv1); k++) {
        if (s1[k, 1] != "/" & substr(s1[k, 1], 1, 1) == "/") {
            kinds[k] = 3
        }
        else if (s1[k, 1] != "/" & anyof(("F1", "F2", "G"), s1[k, 2]) & anyof(ind1, s1[k, 1])) {
            kinds[k] = 1
        }
    }
    nf = nf + tr_ok("key 1: e(b)'s columns come in the groups loadings, others, thresholds", all(kinds[2..cols(kinds)] :>= kinds[1..(cols(kinds) - 1)]) & kinds[1] == 1)

    // covariances of the block with an exogenous G: Prot' Lambda' = Q0 A' (Cov(G, y_i) through the block)
    tr_mkbn(ind1, A, B0, Q0, 1, "tr_h3")
    (void) tr_rot_hand("tr_h3", ind1, "F1 F2 G", "F1 F2", "3")
    nv1 = st_matrix("tr_hn3")
    s1  = st_matrixcolstripe("tr_hn3")
    lam = st_matrix("tr_hl3")
    pr  = (tr_v(nv1, s1, "/", "cov(F1,G)"), tr_v(nv1, s1, "/", "cov(F2,G)"))
    d   = tr_maxdiff(pr * lam', Q0 * A')
    nf = nf + tr_ok("cov: (M Psi_eo)' Lambda' = Psi_oe A' (max diff " + strofreal(d, "%9.2e") + " <= 1e-12)", !missing(d) & d <= 1e-12)
    nf = nf + tr_ok("cov: the rotated covariances are not the unrotated ones", tr_maxdiff(pr, Q0) > 1e-3)
    nf = nf + tr_ok("cov: var(G) and the outside loadings unchanged exactly",
                    tr_v(nv1, s1, "/", "var(G)") == 1 & tr_v(nv1, s1, "o2", "G") == .6 & tr_v(nv1, s1, "y1", "G") == .4 &
                    tr_col(s1, "/", "var(F1)") == 0)

    // m = 1: a negative column is reflected and the path with it
    ind1 = ("y1", "y2", "y3", "o1", "o2")
    tr_mkbn(ind1, (-.6 \ -.5 \ -.7), .4, J(1, 0, .), 0, "tr_h4")
    (void) tr_rot_hand("tr_h4", ind1, "F1 G", "F1", "4")
    nv1 = st_matrix("tr_hn4")
    s1  = st_matrixcolstripe("tr_hn4")
    lam = st_matrix("tr_hl4")
    nf = nf + tr_ok("m = 1: the loadings are reflected to (.6, .5, .7) and the path G <- F1 to -.4",
                    tr_same(lam, (.6 \ .5 \ .7)) & abs(tr_v(nv1, s1, "G", "F1") + .4) <= 1e-15 &
                    tr_same(st_matrix("tr_hp4"), 1))
    return(nf)
}

end

* ---- 1. the six C4 cases ----------------------------------------------------------------------------
display as text "1. the six C4 cases: the rotated e(b) against lavaan_esem.csv (est tier 1e-5 + 1e-4, T3 and fit indices 1e-6 + 1e-5)"
* i:   pat_i: G <- F1, F2; G on y7-y9; 4 categories
tr_case i  4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" "" "y7 y1 y8 y2 y9 y3 y4 y5 y6"
local nfail = `nfail' + `tr_bad'
* ii:  pat_ii: m = 3, G1 on y10-y12, G2 on y13-y15; G1 <- F1 F2 F3, G2 <- F1 F2 F3 G1; 4 categories
tr_case ii 4 "F1 F2 F3" "(F1 F2 F3 -> y1-y9) (G1 -> y10-y12) (G2 -> y13-y15) (G1 <- F1 F2 F3) (G2 <- F1 F2 F3 G1)" "" ///
    "y10 y1 y2 y11 y3 y4 y12 y5 y6 y13 y7 y8 y14 y9 y15"
local nfail = `nfail' + `tr_bad'
* iii: pat_iii: G exogenous, covs F1~~G, F2~~G (sem's default), no paths; 4 categories
tr_case iii 4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9)" "" ""
local nfail = `nfail' + `tr_bad'
* iv:  case i's pattern, binary (2 categories)
tr_case iv 2 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" "" ""
local nfail = `nfail' + `tr_bad'
* sh:  pat_sh = pat_i plus y4 <- G (a shared item; G listed y7 y8 y9 y4 so the marker stays y7)
tr_case sh 4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7 y8 y9 y4) (G <- F1 F2)" "" "y7 y1 y2 y8 y3 y9 y4 y5 y6"
local nfail = `nfail' + `tr_bad'
* rc:  pat_rc = pat_iii plus rescov y2~~y5 (block-block) and y3~~y8 (block-outside)
tr_case rc 4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9)" "cov(e.y2*e.y5 e.y3*e.y8)" ""
local nfail = `nfail' + `tr_bad'

* ---- 2. release A: a pure block ---------------------------------------------------------------------
display as text "2. release A regression: the extended routine equals the release A routine bit for bit on a pure block"
import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
capture noisily _dwlsmv_translate , paths((F1 F2 -> y1-y6)) semopts() metric(unitvariance) efa(F1 F2)
if _rc {
    display as error "  2: _dwlsmv_translate rc " _rc
    local ++nfail
}
else {
    local canon `"`r(canon)'"'
    local n 1
    capture noisily mata: st_local("n", strofreal(tr_pure(st_local("canon"), "F1 F2", 4)))
    local nfail = `nfail' + `n'
    capture noisily quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
    if _rc {
        display as error "  2: the public pure-block fit failed, rc " _rc
        local ++nfail
    }
    else {
        local n 1
        capture noisily mata: st_local("n", strofreal(tr_pub()))
        local nfail = `nfail' + `n'
    }
}

* ---- 3. dwlsmv_geomin(): optional arguments, dwlsmv_geomin_post(), the error paths --------------------------
display as text "3. dwlsmv_geomin(): the optional outputs, dwlsmv_geomin_post() on constructed exact ties"
local n 1
capture noisily mata: st_local("n", strofreal(tr_geo()))
if _rc {
    display as error "  3. tr_geo() aborted, rc " _rc
    local ++nfail
}
local nfail = `nfail' + `n'

display as text "3b. error paths, rc 3498 exactly"
mata: TRA = (.7, .1 \ .1, .1 \ .1, .7 \ .7, .1 \ .1, .1 \ .1, .1)
mata: TRL2 = (.4, .4 \ .45, .45 \ .5, .5)
mata: TRP2 = (1, .3 \ .3, 1)
* the output arguments must exist at the interactive level, or Mata stops at rc 3499 (not found)
* before dwlsmv_geomin() runs (first run, 2026-12-07)
mata: TRP = J(0, 0, .)
mata: TRI = J(1, 0, .)
mata: TRT = J(0, 0, .)
local k 0
foreach call in ///
    "TRL = dwlsmv_geomin(TRA, 1e-4, 30, TRP, TRI, ., TRT, (.5, .3))" ///
    "TRL = dwlsmv_geomin(TRA, 1e-4, 30, TRP, TRI, ., TRT, (.5, .3, .2), (.3, .1, .1))" ///
    "TRL = dwlsmv_geomin(TRA, 1e-4, 30, TRP, TRI, ., TRT, (.5, .3 \ .1, .1), (.3, .1))" ///
    "TRL = dwlsmv_geomin(TRA, 1e-4, 30, TRP, TRI, ., TRT, (., .3), (.3, .1))" ///
    "TRL = dwlsmv_geomin(TRA, 1e-4, 30, TRP, TRI, ., TRT, (.5, .3), (., .1))" ///
    "TRO = dwlsmv_geomin_colorder(TRL2, TRP2, (.5, .3))" ///
    "TRO = dwlsmv_geomin_colorder(TRL2, TRP2, (.5, .3, .2), (.3, .1, .1))" ///
    "TRO = dwlsmv_geomin_colorder(TRL2, TRP2, (.5, .3), (., .1))" {
    local ++k
    capture mata: `call'
    if _rc != 3498 {
        display as error "  3b.`k': rc " _rc ", want 3498: `call'"
        local ++nfail
    }
    else {
        display as text "  3b.`k': rc 3498"
    }
}

* ---- 4. key 5 in dwlsmv_geomin_colorder() --------------------------------------------------------------
display as text "4. key 5 (es4-6's constructions)"
local n 1
capture noisily mata: st_local("n", strofreal(tr_key5()))
if _rc {
    display as error "  4. tr_key5() aborted, rc " _rc
    local ++nfail
}
local nfail = `nfail' + `n'

* ---- 5. key 1 on the block's own positions, the rotated paths and covariances, groups, m = 1 -----------------
display as text "5. key 1 through the routine; the rotated paths and covariances by invariants"
local n 1
capture noisily mata: st_local("n", strofreal(tr_key1()))
if _rc {
    display as error "  5. tr_key1() aborted, rc " _rc
    local ++nfail
}
local nfail = `nfail' + `n'

adopath - "`here'/src/ado"
adopath - "`here'/build"

if `nfail' {
    display as error _n "test_esem_rotate: `nfail' failure(s)"
    exit 9
}
display as result "test_esem_rotate: the echelon ESEM fit is rotated through the whole table (paths and covariances of the block with the outside factors by M^-1 and M), the six C4 cases agree with lavaan at the estimate tier, the release A rotation is bit for bit unchanged, and key 5 and key 1 are exact"
exit 0
