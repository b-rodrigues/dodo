*! Executed under StataMP 18 on 2026-12-02 (drafted by a read-only agent from the contract, not from the source;
*! reviewed, corrected and run by the main session). Not run on 16.1.
*! test_mi_post.do -- the modification-index SURFACE: dwlsmv ..., mindices [minchi2(#)]; e(MI); replay.
*! The statistic itself is tested in test_mi.do; this file tests what the command posts and shows.
*!
*!   1  values through the command, cells D1 E0 E1 E2 I1 R4 against mi_tier1.csv, aligned by
*!      (class, row, col): same candidate set, admissibility, missing codes, mi, p, epc, sepc.
*!      |a-b|/(1+|b|) <= 1e-5 (TM_BUD), written before the first run, which measured at most 5.4e-7.
*!   2  X1 (condx_A, covariate x): candidate set, admissibility, sepc .s. The fixture's values are printed
*!      and not asserted, because production's conditional Gamma differs from lavaan's by decision;
*!      2b asserts mi and epc against an explicit all-rows formula. CHANGED AFTER THE FIRST RUN.
*!   3  row names exact and in order: E0 (every class), I1 (/cov(e.F2,e.F3) and the path names); class
*!      order 1, 3, 2, 10, then (row, col)
*!   4  I1: sepc of the endogenous-endogenous psi row uses disturbance SDs, not total SDs
*!   5  absent without the option; e(b), e(V), e(T3) identical with and without it
*!   6  a later fit without the option removes e(MI); estimates store/restore carries it bit for bit
*!   7  replay (I1): shows the table; minchi2() changes only the display; e(MI) unchanged; r(table) still
*!      returned; default filter invchi2tail(1,.05); descending order within a class; displayed rows =
*!      rows of e(MI) with mi nonmissing and >= filter
*!   8  refusals, exact rc 198, each with its own message, nothing fitted (e(cmdline), e(MI) survive)
*!   9  df 0 (case_E y1-y3): e(MI) posted, every statistic .r, one line, no table rows
*!  10  df 1: every nonmissing mi equals e(T3); the df = 1 line
*!  11  emptycell repaired pair: .b at the pair's own candidate, equivalent candidate numeric, footnote
*!      names the pair; also with the indicators entered in another order
*!  12  not converged (marker_trap): rc 0, no e(MI), a note mentioning modification indices
*!  13  a CFA with all factor covariances free has no class-3 row; paths and covariances refused by the
*!      surface rule have no row
*!  14  keepbound: the pair at the bound has .b at its own candidate
*!  15  difftest and standardized do not read or depend on e(MI)
*!  Written by the main session (7b and 18 after the first mutant run, for survivors):
*!  7b  rows with a missing RS are not shown at minchi2(0); the df = 1 line appears only at df 1
*!  16  no candidate (every rescov fixed at a nonzero value): rc 0, no e(MI), a note; dwlsmv_m11_mi()
*!      with a row limit below and at the number of candidates: mi_why "dim", then the matrix
*!  18  a written fixed-0 row (canonical text only; the surface drops @0 rows) is flipped in place among the
*!      fitted rows, yet e(MI)'s rows keep their order: same rows and values as the fit without it
*!  33  the line that the other indices also use a repaired or at-bound pair, whether or not a row is .b (owner, F3)
*!  8b, 13c, 19-30, 32 (package step 6, 2026-12-02): minchi2() spellings; a path written @0 (owner, F2); coverage for the
*!      review's surviving mutants, drafted by a read-only agent, installed and run by the main session
*!  34  32-character indicator and factor names through e(MI) and estimates store/restore (owner, 2026-12-03)
*!  17  sEPC's domain, on hand-built tables: .s where one variance, or both, under the root is not positive
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 200

quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

global TM_NF 0
global TM_LG "`c(tmpdir)'/tmi_post_log.txt"
* written before the first run and kept; the first run measured at most 5.4e-7 (I1, mi)
global TM_BUD 1e-5
* phrases of the display
global TM_PH_TITLE "Modification indices"
global TM_PH_DF0   "df = 0"
global TM_PH_DF1   "df = 1"
global TM_PH_NOTE  "modification indices"
global TM_PH_REFIT "refit"

* ---- fixture, read as strings -----------------------------------------------------------------
import delimited using "fixtures/expected/mi_tier1.csv", clear varnames(1) delimiters(",") stringcols(_all) case(preserve)
mata: TM_t1 = st_sdata(., (1..st_nvar()))

mata:
TM_nadm   = 0
TM_ninadm = 0
TM_nchk   = 0
TM_A      = J(0, 0, .)
TM_R      = J(0, 0, "")
TM_C      = J(0, 0, "")
TM_MSGS   = J(0, 1, "")
end

* ======================================================================================================
* Mata helpers (no structs; every brace block multi-line)
* ======================================================================================================
mata:

real scalar tm_chk(string scalar what, real scalar ok)
{
    external real scalar TM_nchk

    TM_nchk = TM_nchk + 1
    if (ok == 1) {
        printf("test_mi_post: ok   %s\n", what)
        return(0)
    }
    printf("{err}test_mi_post: FAIL %s\n", what)
    return(1)
}

// combined gap |x-y|/(1+|y|); missing if either is missing
real scalar tm_gap(real scalar x, real scalar y)
{
    if (missing(x) | missing(y)) {
        return(.)
    }
    return(abs(x - y) / (1 + abs(y)))
}

// the full name as colfullnames would show it: "/" + name for equation "/", else eq:name
string colvector tm_names()
{
    string matrix st
    string colvector out
    real scalar i

    st  = st_matrixrowstripe("e(MI)")
    out = J(rows(st), 1, "")
    for (i = 1; i <= rows(st); i++) {
        if (st[i, 1] == "/") {
            out[i] = "/" + st[i, 2]
        }
        else if (st[i, 1] == "") {
            out[i] = st[i, 2]
        }
        else {
            out[i] = st[i, 1] + ":" + st[i, 2]
        }
    }
    return(out)
}

// display label: y4:F1 -> "y4 <- F1", F2:F1 -> "F2 <- F1", /cov(F1,F2) -> "cov(F1,F2)"
string scalar tm_label(string scalar nm)
{
    if (substr(nm, 1, 1) == "/") {
        return(substr(nm, 2, .))
    }
    return(subinstr(nm, ":", " <- ", 1))
}

// row of e(MI) with that full name, 0 if none
real scalar tm_row(string scalar nm)
{
    string colvector n
    real colvector hit

    n   = tm_names()
    hit = selectindex(n :== nm)
    if (rows(hit) < 1) {
        return(0)
    }
    return(hit[1])
}

real scalar tm_rank(real scalar c)
{
    return((c == 1) * 1 + (c == 3) * 2 + (c == 2) * 3 + (c == 10) * 4)
}

// 1 if the rows of e(MI) are in class order 1,3,2,10 and strictly increasing in (row, col) within a class
real scalar tm_order()
{
    real matrix M
    real scalar k, ra, rb

    M = st_matrix("e(MI)")
    for (k = 1; k <= rows(M); k++) {
        if (tm_rank(M[k, 1]) == 0) {
            return(0)
        }
    }
    for (k = 2; k <= rows(M); k++) {
        ra = tm_rank(M[k - 1, 1])
        rb = tm_rank(M[k, 1])
        if (rb < ra) {
            return(0)
        }
        if (rb == ra) {
            if (M[k, 2] < M[k - 1, 2]) {
                return(0)
            }
            if (M[k, 2] == M[k - 1, 2]) {
                if (M[k, 3] <= M[k - 1, 3]) {
                    return(0)
                }
            }
        }
    }
    return(1)
}

// ---- 1, 2: a fixture cell against e(MI) -------------------------------------------------------------
real scalar tm_cell(string scalar cell, real scalar bud)
{
    external string matrix TM_t1
    external real scalar TM_nadm, TM_ninadm
    real matrix M
    string matrix t1, cs
    real colvector kc, kr, kk, seen, hit
    real scalar nf, nc, t, k, cls, ra, ca, a, adm, dm, pe, ok, nbad, ncmp, ncorrect
    real scalar gm, gp, ge, gs, g, rsv, pv, ev, sv

    nf = 0
    M  = st_matrix("e(MI)")
    if (rows(M) < 1 | cols(M) != 7) {
        return(tm_chk("1 " + cell + " e(MI) is posted with 7 columns", 0))
    }
    cs = st_matrixcolstripe("e(MI)")
    nf = nf + tm_chk("1 " + cell + " e(MI) columns are class row col mi p epc sepc",
                     rows(cs) == 7 & sum(cs[., 2]' :!= ("class", "row", "col", "mi", "p", "epc", "sepc")) == 0)
    t1 = select(TM_t1, TM_t1[., 1] :== cell)
    nc = rows(M)
    kc = M[., 1]
    kr = M[., 2]
    kk = M[., 3]
    for (k = 1; k <= nc; k++) {
        if (kc[k] == 2 | kc[k] == 10) {
            a     = max((kr[k], kk[k]))
            kk[k] = min((kr[k], kk[k]))
            kr[k] = a
        }
    }
    nf = nf + tm_chk("1 " + cell + " same number of candidates as mi_tier1 (" + strofreal(rows(t1)) + ")", nc == rows(t1))
    seen = J(nc, 1, 0)
    nbad = 0
    ncmp = 0
    ncorrect = 0
    gm = 0
    gp = 0
    ge = 0
    gs = 0
    for (t = 1; t <= rows(t1); t++) {
        cls = strtoreal(t1[t, 3])
        ra  = strtoreal(t1[t, 4])
        ca  = strtoreal(t1[t, 5])
        if (cls == 2 | cls == 10) {
            a  = max((ra, ca))
            ca = min((ra, ca))
            ra = a
        }
        hit = selectindex((kc :== cls) :& (kr :== ra) :& (kk :== ca))
        if (rows(hit) != 1) {
            printf("{err}test_mi_post: FAIL 1 %s tier-1 candidate %s is not among the rows of e(MI) exactly once\n", cell, t1[t, 2])
            nbad = nbad + 1
            continue
        }
        k = hit[1]
        seen[k] = seen[k] + 1
        adm = strtoreal(t1[t, 7])
        dm  = strtoreal(t1[t, 14])
        pe  = strtoreal(t1[t, 17])
        rsv = strtoreal(t1[t, 10])
        pv  = strtoreal(t1[t, 11])
        ev  = strtoreal(t1[t, 15])
        sv  = strtoreal(t1[t, 16])
        if (adm == 0) {
            TM_ninadm = TM_ninadm + 1
            ok = (M[k, 4] == .r & M[k, 5] == .r & M[k, 6] == .r & M[k, 7] == .r)
        }
        else {
            TM_nadm = TM_nadm + 1
            ok = 1
            if (dm == 1) {
                ok = (ok & M[k, 4] == .d & M[k, 5] == .d)
            }
            else if (pe == 1) {
                ok = (ok & M[k, 4] == .b & M[k, 5] == .b)
            }
            else {
                g  = tm_gap(M[k, 4], rsv)
                ok = (ok & missing(g) == 0)
                if (missing(g) == 0) {
                    ok = (ok & g <= bud)
                    gm = max((gm, g))
                }
                g  = tm_gap(M[k, 5], pv)
                ok = (ok & missing(g) == 0)
                if (missing(g) == 0) {
                    ok = (ok & g <= bud)
                    gp = max((gp, g))
                }
                // internal: p is the chi2(1) tail of the posted mi
                g  = tm_gap(M[k, 5], chi2tail(1, M[k, 4]))
                ok = (ok & missing(g) == 0)
                if (missing(g) == 0) {
                    ok = (ok & g <= 1e-12)
                }
            }
            g  = tm_gap(M[k, 6], ev)
            ok = (ok & missing(g) == 0)
            if (missing(g) == 0) {
                ok = (ok & g <= bud)
                ge = max((ge, g))
            }
            if (strtrim(t1[t, 16]) == "") {
                ok = (ok & M[k, 7] == .s)
            }
            else {
                g  = tm_gap(M[k, 7], sv)
                ok = (ok & missing(g) == 0)
                if (missing(g) == 0) {
                    ok = (ok & g <= bud)
                    gs = max((gs, g))
                }
            }
        }
        ncmp = ncmp + 1
        ncorrect = ncorrect + ok
        if (ok == 0) {
            printf("{err}test_mi_post: FAIL 1 %s %s adm %g: mi %g p %g epc %g sepc %g against rs %g p %g epc %g sepc %g\n",
                   cell, t1[t, 2], adm, M[k, 4], M[k, 5], M[k, 6], M[k, 7], rsv, pv, ev, sv)
        }
    }
    nf = nf + tm_chk("1 " + cell + " every tier-1 candidate matched exactly once (same candidate set)",
                     nbad == 0 & sum(seen :!= 1) == 0)
    nf = nf + tm_chk("1 " + cell + " admissibility, codes, mi, p, epc, sepc agree for all " + strofreal(ncmp) + " candidates",
                     ncorrect == rows(t1))
    printf("test_mi_post: measured max gaps (a-b)/(1+b), %s: mi %g, p %g, epc %g, sepc %g (budget %g)\n",
           cell, gm, gp, ge, gs, bud)
    nf = nf + tm_chk("1 " + cell + " rows are in class order 1,3,2,10 then (row, col)", tm_order() == 1)
    return(nf)
}

// 2: X1, a covariate: sepc is .s on every admissible row and .r on every inadmissible one
real scalar tm_x1()
{
    real matrix M
    real scalar k, ok, nadm

    M = st_matrix("e(MI)")
    ok = 1
    nadm = 0
    for (k = 1; k <= rows(M); k++) {
        if (M[k, 4] == .r) {
            ok = (ok & M[k, 7] == .r)
        }
        else {
            nadm = nadm + 1
            ok = (ok & M[k, 7] == .s)
        }
    }
    return(tm_chk("2 X1 sepc is .s on all " + strofreal(nadm) + " admissible rows and .r on the others", ok == 1 & nadm >= 1))
}

// 2b: X1 recomputed from production's own s and Gamma, all rows of s, by the textbook formula. The
// candidate column is the unit vector of its correlation row; Delta_theta is dwls_delta() on the fitted
// table. Returns the largest relative gap over mi and epc, and the gap of the same formula on the
// correlation block alone (the MI18 mutant), which must not be small.
real rowvector tm_x1_formula()
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    real matrix Y, M, D, W, P, Dc, Wc, Pc
    real colvector x, K, th, b, e, om, d, omc, dc
    real scalar j, k, r, i, T0, g, gc, mi, epc, mic

    Y = st_data(., ("y1", "y2", "y3"))
    x = st_data(., "x")
    K = J(3, 1, 0)
    for (j = 1; j <= 3; j++) {
        Y[., j] = Y[., j] :- min(Y[., j])
        K[j]    = max(Y[., j]) + 1
    }
    st  = dwls_sample_stats_cx(Y, K, x)
    par = dwls_identify(subinstr(st_global("e(canon)"), ";", char(10)), st.map)
    b   = st_matrix("e(b)")'
    th  = J(par.npar, 1, .)
    for (i = 1; i <= par.nall; i++) {
        if (par.free[i]) {
            th[par.fidx[i]] = b[i]
        }
    }
    e  = st.s - dwls_model(th, par, st.map)
    D  = dwls_delta(th, par, st.map)
    W  = diag(1 :/ diagonal(st.Gamma))
    P  = D * invsym(D' * W * D) * D' * W
    T0 = st.map.D - st.map.P
    Dc = D[|T0 + 1, 1 \ st.map.D, par.npar|]
    Wc = W[|T0 + 1, T0 + 1 \ st.map.D, st.map.D|]
    Pc = Dc * invsym(Dc' * Wc * Dc) * Dc' * Wc
    M  = st_matrix("e(MI)")
    g  = 0
    gc = 0
    for (k = 1; k <= rows(M); k++) {
        om = J(st.map.D, 1, 0)
        for (r = T0 + 1; r <= st.map.D; r++) {
            if (st.map.var_i[r] == M[k, 3] & st.map.var_j[r] == M[k, 2]) {
                om[r] = 1
            }
        }
        d   = om - P * om
        mi  = (st.N - 1) * (d' * W * e)^2 / (d' * W * st.Gamma * W * d)
        epc = (d' * W * e) / (d' * W * d)
        if (missing(M[k, 4]) | missing(M[k, 6])) {
            return((., .))
        }
        g   = max((g, abs(M[k, 4] - mi) / (1 + mi), abs(M[k, 6] - epc)))
        omc = om[|T0 + 1 \ st.map.D|]
        dc  = omc - Pc * omc
        mic = (st.N - 1) * (dc' * Wc * e[|T0 + 1 \ st.map.D|])^2 /
              (dc' * Wc * st.Gamma[|T0 + 1, T0 + 1 \ st.map.D, st.map.D|] * Wc * dc)
        if (mic >= .) {
            gc = 1
        }
        else {
            gc = max((gc, abs(mic - mi) / (1 + mi)))
        }
    }
    return((g, gc))
}

// 16: dwlsmv_m11_mi() with a given row limit, on the Stage 1 that dwlsmv_m11_stage1() left
void tm_dim(string scalar canon, string scalar inds, string scalar facs, real scalar maxdim)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit scalar fit

    st  = *findexternal("dwlsmv_m11_st")
    par = dwls_identify(subinstr(canon, ";", char(10)), st.map)
    fit = dwls_fit(st, par)
    dwlsmv_m11_mi(st, fit, par, tokens(inds), tokens(facs), J(cols(tokens(facs)), 1, 0), "", maxdim)
}

// 18: the rows and columns 1 to 7 of the matrix named in the local mi_m against e(MI)
real scalar tm_flip()
{
    real matrix A, B
    string matrix a, b

    A = st_matrix(st_local("mi_m"))
    B = st_matrix("e(MI)")
    if (rows(A) != rows(B) | rows(A) == 0) {
        return(0)
    }
    a = st_matrixrowstripe(st_local("mi_m"))
    b = st_matrixrowstripe("e(MI)")
    if (a != b | A[|1, 1 \ ., 3|] != B[|1, 1 \ ., 3|]) {
        return(0)
    }
    if ((A :>= .) != (B :>= .)) {
        return(0)
    }
    return(max(abs(A - B) :/ (1 :+ abs(B))) < 1e-8)
}

// 17: two exogenous factors, four indicators, EPC 1 in every row. ps1, ps2 the psi diagonals, l the
// loading of y1 on F1 (theta_11 = 1 - l^2 ps1), m of y3 on F2 (theta_33 = 1 - m^2 ps2).
// Returns sepc of: y3 <- F1, F2 <- F1, cov(F1,F2), cov(e.y1,e.y3).
real rowvector tm_dom(real scalar ps1, real scalar ps2, real scalar l, real scalar m)
{
    struct dwlsmv_parmap scalar par
    real matrix M

    par.ptype = (1 \ 1 \ 1 \ 1 \ 2 \ 2)
    par.row   = (1 \ 2 \ 3 \ 4 \ 1 \ 2)
    par.col   = (1 \ 1 \ 2 \ 2 \ 1 \ 2)
    par.free  = J(6, 1, 1)
    par.value = J(6, 1, 0)
    par.fidx  = (1::6)
    par.grp   = J(6, 1, 1)
    par.name  = J(6, 1, "")
    par.npar  = 6
    par.nall  = 6
    M = ((1, 3, 1) \ (3, 2, 1) \ (2, 2, 1) \ (10, 3, 1)), J(4, 2, 1), J(4, 1, 1), J(4, 1, .s)
    dwlsmv_m11_mi_sepc(M, (l \ .5 \ m \ .5 \ ps1 \ ps2), par, 4)
    return(M[., 7]')
}

real scalar tm_domain()
{
    real rowvector a, w
    real scalar nf

    nf = 0
    a  = tm_dom(1.44, .64, .5, .5)
    w  = (1.2, 1.2 / .8, 1 / (1.2 * .8), 1 / sqrt((1 - .25 * 1.44) * (1 - .25 * .64)))
    nf = nf + tm_chk("17 control: the four closed forms", missing(a) == 0 & max(abs(a - w)) < 1e-14)
    a  = tm_dom(-1, .64, .5, .5)
    nf = nf + tm_chk("17 psi_11 < 0: loading, path and covariance .s, residual covariance numeric",
                     a[1] == .s & a[2] == .s & a[3] == .s & missing(a[4]) == 0)
    a  = tm_dom(-1, -1, .5, .5)
    nf = nf + tm_chk("17 both psi < 0: loading, path and covariance still .s",
                     a[1] == .s & a[2] == .s & a[3] == .s)
    a  = tm_dom(1, 1, 1.2, .5)
    nf = nf + tm_chk("17 theta_11 < 0: the residual covariance .s, the others numeric",
                     a[4] == .s & missing(a[|1 \ 3|]) == 0)
    a  = tm_dom(1, 1, 1.2, 1.2)
    nf = nf + tm_chk("17 theta_11 and theta_33 < 0: the residual covariance still .s", a[4] == .s)
    return(nf)
}

// ---- 3: names ----------------------------------------------------------------------------------------
real scalar tm_names_E0()
{
    string colvector want, got
    real scalar r, c, nf

    want = ("y1:F2" \ "y2:F2" \ "y3:F2" \ "y4:F1" \ "y5:F1" \ "y6:F1" \ "F1:F2" \ "F2:F1" \ "/cov(F1,F2)")
    for (r = 2; r <= 6; r++) {
        for (c = 1; c < r; c++) {
            want = want \ ("/cov(e.y" + strofreal(c) + ",e.y" + strofreal(r) + ")")
        }
    }
    got = tm_names()
    nf  = 0
    nf  = nf + tm_chk("3 E0 the row names are exactly the " + strofreal(rows(want)) + " expected, in order (loadings, paths, covariance, residual covariances)",
                      rows(got) == rows(want) & sum(got :!= want) == 0)
    if (rows(got) != rows(want) | sum(got :!= want) > 0) {
        printf("test_mi_post: note 3 E0 got: %s\n", invtokens(got'))
    }
    return(nf)
}

real scalar tm_names_I1()
{
    string colvector got
    real matrix M
    real scalar k, nf, i
    real colvector c3, c2

    got = tm_names()
    M   = st_matrix("e(MI)")
    nf  = 0
    k = tm_row("/cov(e.F2,e.F3)")
    nf = nf + tm_chk("3 I1 /cov(e.F2,e.F3) is a row, of class 2", k > 0)
    if (k > 0) {
        nf = nf + tm_chk("3 I1 /cov(e.F2,e.F3) has class 2", M[k, 1] == 2)
    }
    c3 = selectindex(M[., 1] :== 3)
    c2 = selectindex(M[., 1] :== 2)
    nf = nf + tm_chk("3 I1 the class-3 rows are F2:F3 then F3:F2",
                     rows(c3) == 2 & got[c3[1]] == "F2:F3" & got[c3[2]] == "F3:F2")
    nf = nf + tm_chk("3 I1 the only class-2 row is /cov(e.F2,e.F3) (F1 with F2 or F3 is refused by the surface rule)",
                     rows(c2) == 1 & got[c2[1]] == "/cov(e.F2,e.F3)")
    nf = nf + tm_chk("3 I1 the loading rows are y#:F# for absent pairs only, no own-factor loading",
                     sum(got[selectindex(M[., 1] :== 1)] :== "y1:F1") == 0 & sum(got :== "y4:F2") == 0 & sum(got :== "y9:F3") == 0)
    return(nf)
}

// ---- 4: sepc of the endogenous-endogenous covariance row -----------------------------------------------
real scalar tm_sepc(real scalar b21, real scalar b31)
{
    real matrix M
    real scalar k, nf, dist, tot, e, s

    nf = 0
    M  = st_matrix("e(MI)")
    k  = tm_row("/cov(e.F2,e.F3)")
    if (k == 0) {
        return(tm_chk("4 I1 the row /cov(e.F2,e.F3) exists", 0))
    }
    // unitvariance fixes the disturbance variances psi_22 = psi_33 = 1; total variances add the paths
    dist = 1 / sqrt(1 * 1)
    tot  = 1 / sqrt((b21^2 + 1) * (b31^2 + 1))
    e    = M[k, 6]
    s    = M[k, 7]
    printf("test_mi_post: note 4 beta21 %g beta31 %g: disturbance form %g, total form %g, epc %g, sepc %g\n", b21, b31, dist, tot, e, s)
    nf = nf + tm_chk("4 I1 premise: the disturbance and total forms differ by more than 1e-2", abs(dist - tot) > 1e-2)
    nf = nf + tm_chk("4 I1 premise: epc is not near zero", missing(e) == 0 & abs(e) > 1e-3)
    nf = nf + tm_chk("4 I1 sepc equals epc times the disturbance form (1e-8)",
                     missing(s) == 0 & abs(s - e * dist) <= 1e-8 * (1 + abs(e)))
    nf = nf + tm_chk("4 I1 sepc is not epc times the total form (differs by more than 1e-2 |epc|)",
                     missing(s) == 0 & abs(s - e * tot) > 1e-2 * abs(e))
    return(nf)
}

// ---- 6, 8: keep and compare e(MI) bit for bit, codes and stripes included --------------------------------
void tm_save()
{
    external real matrix TM_A
    external string matrix TM_R, TM_C

    TM_A = st_matrix("e(MI)")
    TM_R = st_matrixrowstripe("e(MI)")
    TM_C = st_matrixcolstripe("e(MI)")
}

real scalar tm_same()
{
    external real matrix TM_A
    external string matrix TM_R, TM_C
    real matrix A
    string matrix R, C

    A = st_matrix("e(MI)")
    if (rows(A) < 1 | rows(A) != rows(TM_A) | cols(A) != cols(TM_A)) {
        return(0)
    }
    if (sum(A :!= TM_A) > 0) {
        return(0)
    }
    R = st_matrixrowstripe("e(MI)")
    C = st_matrixcolstripe("e(MI)")
    if (rows(R) != rows(TM_R) | rows(C) != rows(TM_C)) {
        return(0)
    }
    if (sum(R :!= TM_R) > 0 | sum(C :!= TM_C) > 0) {
        return(0)
    }
    return(1)
}

// ---- log reading ------------------------------------------------------------------------------------
real scalar tm_find(string scalar fn, string scalar ph)
{
    string colvector L
    real scalar i, n

    L = cat(fn)
    n = 0
    for (i = 1; i <= rows(L); i++) {
        if (strpos(strlower(L[i]), strlower(ph)) > 0) {
            n = n + 1
        }
    }
    return(n)
}

// lines of the whole log holding both a and b
real scalar tm_cnt2(string scalar a, string scalar b)
{
    string colvector L
    real scalar i, n

    L = cat(st_global("TM_LG"))
    n = 0
    for (i = 1; i <= rows(L); i++) {
        if (strpos(L[i], a) > 0 & strpos(L[i], b) > 0) {
            n = n + 1
        }
    }
    return(n)
}

real scalar tm_title(string colvector L)
{
    real scalar i

    for (i = 1; i <= rows(L); i++) {
        if (strpos(L[i], st_global("TM_PH_TITLE")) > 0) {
            return(i)
        }
    }
    return(0)
}

// lines after the title holding the phrase (case-insensitive)
real scalar tm_after(string scalar ph)
{
    string colvector L
    real scalar i, tl, n

    L  = cat(st_global("TM_LG"))
    tl = tm_title(L)
    n  = 0
    if (tl > 0) {
        for (i = tl + 1; i <= rows(L); i++) {
            if (strpos(strlower(L[i]), strlower(ph)) > 0) {
                n = n + 1
            }
        }
    }
    return(n)
}

void tm_addmsg()
{
    external string colvector TM_MSGS
    string colvector L

    L = cat(st_global("TM_LG"))
    if (rows(L) == 0) {
        TM_MSGS = TM_MSGS \ ""
    }
    else {
        TM_MSGS = TM_MSGS \ invtokens(L')
    }
}

// number of equal pairs among the chosen messages
real scalar tm_distinct(real colvector idx)
{
    external string colvector TM_MSGS
    real scalar i, j, n

    n = 0
    for (i = 1; i <= rows(idx); i++) {
        for (j = i + 1; j <= rows(idx); j++) {
            if (TM_MSGS[idx[i]] == TM_MSGS[idx[j]]) {
                n = n + 1
            }
        }
    }
    return(n)
}

// label of a table row as a whitespace-delimited token in the line
real scalar tm_tok(string scalar line, string scalar lab)
{
    real scalar p, n
    string scalar pre, post

    p = strpos(line, lab)
    if (p == 0) {
        return(0)
    }
    n = strlen(lab)
    pre = " "
    if (p > 1) {
        pre = substr(line, p - 1, 1)
    }
    post = " "
    if (p + n <= strlen(line)) {
        post = substr(line, p + n, 1)
    }
    return((pre == " " | pre == char(9)) & (post == " " | post == char(9) | post == "|"))
}

// 7: the data rows of the MI table in the log. Returns (rows shown, rows expected for the filter,
// order ok, rows shown that should not be, title line)
real rowvector tm_disp(real scalar filt)
{
    real matrix M
    string colvector L, lab
    real colvector seq
    real scalar i, k, j, ns, expct, ordok, nbad, tl, hitk, a, b, ra, rb

    M   = st_matrix("e(MI)")
    lab = tm_names()
    for (k = 1; k <= rows(lab); k++) {
        lab[k] = tm_label(lab[k])
    }
    expct = 0
    for (k = 1; k <= rows(M); k++) {
        if (missing(M[k, 4]) == 0) {
            if (M[k, 4] >= filt) {
                expct = expct + 1
            }
        }
    }
    L   = cat(st_global("TM_LG"))
    tl  = tm_title(L)
    seq = J(0, 1, .)
    if (tl > 0) {
        for (i = tl + 1; i <= rows(L); i++) {
            hitk = 0
            for (k = 1; k <= rows(lab); k++) {
                if (hitk == 0) {
                    if (tm_tok(L[i], lab[k]) == 1) {
                        hitk = k
                    }
                }
            }
            if (hitk > 0) {
                seq = seq \ hitk
            }
        }
    }
    ns   = rows(seq)
    nbad = 0
    for (j = 1; j <= ns; j++) {
        k = seq[j]
        if (missing(M[k, 4])) {
            nbad = nbad + 1
        }
        else if (M[k, 4] < filt) {
            nbad = nbad + 1
        }
    }
    ordok = 1
    for (j = 2; j <= ns; j++) {
        a  = seq[j - 1]
        b  = seq[j]
        ra = tm_rank(M[a, 1])
        rb = tm_rank(M[b, 1])
        if (rb < ra) {
            ordok = 0
        }
        else if (rb == ra) {
            if (M[b, 4] > M[a, 4]) {
                ordok = 0
            }
            else if (M[b, 4] == M[a, 4]) {
                if (b <= a) {
                    ordok = 0
                }
            }
        }
    }
    return((ns, expct, ordok, nbad, tl))
}

// rows of e(MI) with mi nonmissing: (at or above filt, below filt)
real rowvector tm_split(real scalar filt)
{
    real matrix M
    real scalar k, n1, n0

    M  = st_matrix("e(MI)")
    n1 = 0
    n0 = 0
    for (k = 1; k <= rows(M); k++) {
        if (missing(M[k, 4]) == 0) {
            if (M[k, 4] >= filt) {
                n1 = n1 + 1
            }
            else {
                n0 = n0 + 1
            }
        }
    }
    return((n1, n0))
}

// number of rows, rows of every statistic .r
real rowvector tm_allr()
{
    real matrix M
    real scalar k, n

    M = st_matrix("e(MI)")
    n = 0
    for (k = 1; k <= rows(M); k++) {
        if (M[k, 4] == .r & M[k, 5] == .r & M[k, 6] == .r & M[k, 7] == .r) {
            n = n + 1
        }
    }
    return((rows(M), n))
}

// 10: every nonmissing mi equals T3 (relative tol); returns (nonmissing, equal)
real rowvector tm_df1(real scalar t3, real scalar tol)
{
    real matrix M
    real scalar k, n, ne

    M  = st_matrix("e(MI)")
    n  = 0
    ne = 0
    for (k = 1; k <= rows(M); k++) {
        if (missing(M[k, 4]) == 0) {
            n = n + 1
            if (abs(M[k, 4] - t3) <= tol * abs(t3)) {
                ne = ne + 1
            }
        }
    }
    return((n, ne))
}

// 11, 14: the pair row is .b in mi and p with epc and sepc numeric; returns
// (row found, .b rows in all, pair is .b, epc and sepc numeric)
real rowvector tm_pair(string scalar nm)
{
    real matrix M
    real scalar k, nb, j

    M  = st_matrix("e(MI)")
    k  = tm_row(nm)
    nb = 0
    for (j = 1; j <= rows(M); j++) {
        if (M[j, 4] == .b) {
            nb = nb + 1
        }
    }
    if (k == 0) {
        return((0, nb, 0, 0))
    }
    return((1, nb, (M[k, 4] == .b & M[k, 5] == .b), (missing(M[k, 6]) == 0 & missing(M[k, 7]) == 0)))
}

// numeric mi in the named row
real scalar tm_numeric(string scalar nm)
{
    real matrix M
    real scalar k

    M = st_matrix("e(MI)")
    k = tm_row(nm)
    if (k == 0) {
        return(0)
    }
    return(missing(M[k, 4]) == 0 & missing(M[k, 5]) == 0)
}

// 13: (rows of class 1, 3, 2, 10)
real rowvector tm_classes()
{
    real matrix M

    M = st_matrix("e(MI)")
    return((sum(M[., 1] :== 1), sum(M[., 1] :== 3), sum(M[., 1] :== 2), sum(M[., 1] :== 10)))
}

// names of the rows of one class, space separated
string scalar tm_cnames(real scalar cls)
{
    real matrix M
    string colvector n
    real colvector ix

    M  = st_matrix("e(MI)")
    n  = tm_names()
    ix = selectindex(M[., 1] :== cls)
    if (rows(ix) < 1) {
        return("")
    }
    return(invtokens(n[ix]'))
}

// 7 vacuity: vacuity totals at the end of the run
real scalar tm_fin()
{
    external real scalar TM_nadm, TM_ninadm
    real scalar nf

    nf = 0
    nf = nf + tm_chk("1 vacuity: admissible fixture rows were compared (" + strofreal(TM_nadm) + ")", TM_nadm > 0)
    nf = nf + tm_chk("1 vacuity: inadmissible fixture rows were compared (" + strofreal(TM_ninadm) + ")", TM_ninadm > 0)
    return(nf)
}

end

* ======================================================================================================
* Stata helpers
* ======================================================================================================
capture program drop tm_ok
program tm_ok
    args cond label
    if `cond' != 1 {
        display as error "test_mi_post: FAIL `label'"
        global TM_NF = $TM_NF + 1
    }
    else {
        display as text "test_mi_post: ok   `label'"
    }
end

* runs a command with its output in the log $TM_LG; r(rc), r(hasrt); r(table) is kept in tm_RT
capture program drop tm_run
program tm_run, rclass
    capture matrix drop tm_RT
    capture quietly log close tmlog
    quietly log using "$TM_LG", text replace name(tmlog)
    capture noisily `0'
    local rc = _rc
    local rm : r(matrices)
    local hasrt : list posof "table" in rm
    if `hasrt' > 0 {
        matrix tm_RT = r(table)
    }
    quietly log close tmlog
    return scalar rc    = `rc'
    return scalar hasrt = (`hasrt' > 0)
end

* does e() hold the matrix e(MI)
capture program drop tm_has
program tm_has, rclass
    local em : e(matrices)
    local p : list posof "MI" in em
    return scalar has = (`p' > 0)
end

* a fixture cell: load the data, fit with mindices, compare
capture program drop tm_cell
program tm_cell
    args cell file model opts
    quietly import delimited using "fixtures/data/`file'.csv", clear varnames(1) delimiters(",")
    capture noisily quietly dwlsmv `model', `opts' mindices
    local rc = _rc
    if `rc' {
        display as error "test_mi_post: FAIL 1 `cell' the fit with mindices ended at rc `rc'"
        global TM_NF = $TM_NF + 1
        exit
    }
    mata: st_local("n", strofreal(tm_cell("`cell'", $TM_BUD)))
    global TM_NF = $TM_NF + `n'
end

* a refusal: exact rc 198, a word of its own in the message, nothing fitted
capture program drop tm_refuse
program tm_refuse
    args lbl cmd phrase keepmi
    local cl0 `"`e(cmdline)'"'
    tm_run `cmd'
    local rc = r(rc)
    mata: st_local("hit", strofreal(tm_find(st_global("TM_LG"), st_local("phrase")) > 0))
    mata: tm_addmsg()
    local cl1 `"`e(cmdline)'"'
    local same = (`"`cl1'"' == `"`cl0'"')
    local miok 1
    if `keepmi' {
        mata: st_local("miok", strofreal(tm_same()))
    }
    if `rc' != 198 | !`hit' | !`same' | !`miok' {
        display as error "test_mi_post: FAIL 8 `lbl': rc `rc' (want 198), phrase [`phrase'] found `hit', e(cmdline) unchanged `same', e(MI) unchanged `miok'"
        global TM_NF = $TM_NF + 1
    }
    else {
        display as text "test_mi_post: ok   8 `lbl': rc 198, message names [`phrase'], e() untouched"
    }
end

* a replay and its display, on a fit with e(MI) kept by tm_save
capture program drop tm_replay
program tm_replay
    args lbl cmd filt reqtitle
    tm_run `cmd'
    local rc = r(rc)
    mata: st_local("res", invtokens(strofreal(tm_disp(`filt'))))
    local ns    : word 1 of `res'
    local expct : word 2 of `res'
    local ordok : word 3 of `res'
    local nbad  : word 4 of `res'
    local tl    : word 5 of `res'
    mata: st_local("same", strofreal(tm_same()))
    display as text "test_mi_post: note 7 `lbl': rows shown `ns', expected `expct', title at line `tl'"
    tm_ok `=`rc' == 0' "7 `lbl': rc 0"
    tm_ok `=`same' == 1' "7 `lbl': e(MI) unchanged by the replay"
    tm_ok `=`ns' == `expct'' "7 `lbl': rows shown (`ns') equal the e(MI) rows with mi nonmissing and >= filter (`expct')"
    tm_ok `=`nbad' == 0' "7 `lbl': no row below the filter or with a missing mi is shown"
    tm_ok `=`ordok' == 1' "7 `lbl': classes in order 1,3,2,10 and mi descending within a class (ties in e(MI) order)"
    if `reqtitle' {
        tm_ok `=`tl' > 0' "7 `lbl': the title line is shown"
    }
end

* ======================================================================================================
* 1, 2, 3, 4, 6, 7, 13: fixture cells through the command
* ======================================================================================================
display as text _n "test_mi_post: 1. values through the command (budget $TM_BUD)"

tm_cell D1 case_D "(F -> y1 y2 y3 y4)" ""

tm_cell E0 case_E "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6)" "cov(F1*F2@0) metric(unitvariance)"
mata: st_local("n", strofreal(tm_names_E0()))
global TM_NF = $TM_NF + `n'

tm_cell E1 case_E "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6)" "metric(unitvariance)"
* 13a: every factor covariance free in a CFA: no path and no covariance candidate
mata: st_local("cl", invtokens(strofreal(tm_classes())))
local n1 : word 1 of `cl'
local n3 : word 2 of `cl'
local n2 : word 3 of `cl'
local n10 : word 4 of `cl'
tm_ok `=`n3' == 0 & `n2' == 0 & `n1' > 0 & `n10' > 0' "13 E1: classes (1,3,2,10) = (`cl'): loadings and residual covariances only, no path, no covariance"

tm_cell E2 case_E "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1)" ""
* 13c: with F2 <- F1 fitted, neither the reverse path (a cycle) nor cov(F1,F2) (surface rule) has a row
mata: st_local("cl", invtokens(strofreal(tm_classes())))
local n3 : word 2 of `cl'
local n2 : word 3 of `cl'
tm_ok `=`n3' == 0 & `n2' == 0' "13 E2: no path row (cycle) and no covariance row (surface rule); classes (1,3,2,10) = (`cl')"
* 5 and 6 use this fit: keep its pieces and e(MI)
matrix tm_bM = e(b)
matrix tm_VM = e(V)
scalar tm_T3M = e(T3)
scalar tm_pM  = e(p_T3)
scalar tm_dfM = e(df_T3)
mata: tm_save()
estimates store tm_s1
tm_has
local h = r(has)
tm_ok `=`h'' "6 E2: e(MI) is among e(matrices) after the fit with mindices"

* 5, 6a: the same fit without the option
quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1)
tm_has
local h = r(has)
tm_ok `=`h' == 0' "5 E2: e(MI) is absent without the option (checked through e(matrices))"
tm_ok `=mreldif(tm_bM, e(b)) == 0' "5 E2: e(b) identical with and without mindices"
tm_ok `=mreldif(tm_VM, e(V)) == 0' "5 E2: e(V) identical with and without mindices"
tm_ok `=tm_T3M == e(T3) & tm_pM == e(p_T3) & tm_dfM == e(df_T3)' "5 E2: e(T3), e(p_T3), e(df_T3) identical with and without mindices"
* 6a: a later fit without the option removed e(MI) (the fit just run replaced the one with it)
tm_ok `=`h' == 0' "6 a later fit without the option has no e(MI)"
* 6b: estimates store / restore
quietly estimates restore tm_s1
tm_has
local h = r(has)
tm_ok `=`h'' "6 estimates restore brings e(MI) back"
mata: st_local("same", strofreal(tm_same()))
tm_ok `=`same'' "6 estimates restore: e(MI) identical bit for bit, codes, row names and column names included"
tm_run dwlsmv
mata: st_local("tl", strofreal(tm_title(cat(st_global("TM_LG")))))
tm_ok `=`tl' > 0' "6 a replay after restore shows the table"

tm_cell I1 case_I "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F3 -> y7 y8 y9) (F2 <- F1) (F3 <- F1)" "metric(unitvariance)"
mata: st_local("n", strofreal(tm_names_I1()))
global TM_NF = $TM_NF + `n'

* ---- 4: disturbance, not total, SDs --------------------------------------------------------------
tm_ok `=_b[/var(e.F2)] == 1 & _b[/var(e.F3)] == 1' "4 I1 premise: the disturbance variances are fixed at 1"
local b21 = string(_b[F2:F1], "%21.0g")
local b31 = string(_b[F3:F1], "%21.0g")
mata: st_local("n", strofreal(tm_sepc(`b21', `b31')))
global TM_NF = $TM_NF + `n'

* ---- 7: replay on the I1 fit ---------------------------------------------------------------------------
display as text _n "test_mi_post: 7. replay"
local fdef = invchi2tail(1, .05)
mata: tm_save()
mata: st_local("sp", invtokens(strofreal(tm_split(`fdef'))))
local nabove : word 1 of `sp'
local nbelow : word 2 of `sp'
tm_ok `=`nabove' >= 1 & `nbelow' >= 1' "7 premise: some I1 rows are above the default filter (`nabove') and some below (`nbelow')"
tm_replay "plain replay, default filter" "dwlsmv" `fdef' 1
tm_replay "minchi2(0)" "dwlsmv, minchi2(0)" 0 1
tm_replay "minchi2(1e6)" "dwlsmv, minchi2(1e6)" 1e6 0
tm_replay "minchi2(3)" "dwlsmv, minchi2(3)" 3 1
tm_replay "replay with mindices" "dwlsmv, mindices" `fdef' 1
tm_replay "replay with mindices minchi2(5)" "dwlsmv, mindices minchi2(5)" 5 1
* the table is still there and unchanged: r(table) after a replay that shows it
tm_run dwlsmv
local hasrt1 = r(hasrt)
matrix tm_RT1 = tm_RT
mata: st_local("tl", strofreal(tm_title(cat(st_global("TM_LG")))))
tm_ok `=`tl' > 0 & `hasrt1' == 1' "7 a replay that shows the MI table still returns r(table)"
* the fit's own call, default filter, in the log of the fit
tm_run dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F3 -> y7 y8 y9) (F2 <- F1) (F3 <- F1), metric(unitvariance) mindices
local rc = r(rc)
mata: st_local("res", invtokens(strofreal(tm_disp(`fdef'))))
local ns : word 1 of `res'
local expct : word 2 of `res'
local ordok : word 3 of `res'
tm_ok `=`rc' == 0 & `ns' == `expct' & `ordok' == 1 & `expct' > 0' "7 the fit itself shows the default-filter table (`ns' of `expct' rows, ordered)"
* r(table) of the fit without the option, then replayed
quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F3 -> y7 y8 y9) (F2 <- F1) (F3 <- F1), metric(unitvariance)
tm_run dwlsmv
local hasrt0 = r(hasrt)
tm_ok `=`hasrt0' == 1 & mreldif(tm_RT1, tm_RT) <= 1e-12' "7 r(table) of a replay with e(MI) equals that of a replay without it (1e-12)"

tm_cell R4 rescov_long "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6)" "cov(e.y1*e.y4 e.y2*e.y5) metric(unitvariance)"

* ---- 2: X1, a covariate ------------------------------------------------------------------------------
display as text _n "test_mi_post: 2. X1 (covariate x)"
* CHANGED AFTER THE FIRST RUN (2026-12-02): the fixture is lavaan's s and Gamma, and production's
* conditional Gamma is not lavaan's by decision (Hessian form, not BHHH; E-062;
* here s agrees to 1e-9 and the diagonal of Gamma differs by up to about 2 percent). So the gap to the
* fixture is printed and not asserted (a missing budget is larger than any gap); the candidate set,
* admissibility and codes are. The values are asserted in 2b.
local bud $TM_BUD
global TM_BUD .
tm_cell X1 condx_A "(F -> y1 y2 y3) (F <- x)" "metric(unitvariance)"
global TM_BUD `bud'
mata: st_local("g2", invtokens(strofreal(tm_x1_formula(), "%21.0g")))
local ga : word 1 of `g2'
local gb : word 2 of `g2'
display as text "test_mi_post: note 2b X1 gap to the explicit formula " %9.2e `ga' "; correlation block alone " %9.2e `gb'
tm_ok `=`ga' <= 1e-8' "2b X1 mi and epc equal the explicit all-rows formula on production s and Gamma (1e-8)"
tm_ok `=`gb' > 1e-3' "2b X1 the correlation-block-only value differs (more than 1e-3), so 2b tells them apart"
mata: st_local("n", strofreal(tm_x1()))
global TM_NF = $TM_NF + `n'

* ======================================================================================================
* 13b: a path refused by the surface rule has no row (case_I, three factors, F2 <- F1 only)
* ======================================================================================================
display as text _n "test_mi_post: 13. candidates refused by the surface rule"
quietly import delimited using "fixtures/data/case_I.csv", clear varnames(1) delimiters(",")
capture noisily quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F3 -> y7 y8 y9) (F2 <- F1), metric(unitvariance) mindices
tm_ok `=_rc == 0' "13 the three-factor fit with mindices runs"
mata: st_local("c3", tm_cnames(3))
mata: st_local("c2", tm_cnames(2))
* GUESS: exogenous F1, F3 have a free covariance by default; F3 <- F1, F3 <- F2, F1 <- F3 would then
* each leave a free covariance between an exogenous and an endogenous factor; F1 <- F2 is a cycle
tm_ok `="`c3'" == "F2:F3"' "13 the only path candidate is F2:F3 (got [`c3']); F3 <- F1, F3 <- F2, F1 <- F3 are refused by the surface rule, F1 <- F2 closes a cycle"
tm_ok `="`c2'" == ""' "13 no covariance candidate (got [`c2']): F2 is endogenous, F1 and F3 already have theirs"
* ---- 13c (step 6 review, F2; owner, 2026-12-02: the surface rule follows sem). A path written @0 is no row of the table,
* yet sem reads its target as endogenous and refuses a covariance between it and an exogenous factor (rc 498)
quietly import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
capture noisily quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1@0), metric(unitvariance) mindices
tm_ok `=_rc == 0' "13c the fit with (F2 <- F1@0) and mindices runs"
mata: st_local("c3", tm_cnames(3))
mata: st_local("c2", tm_cnames(2))
tm_ok `="`c2'" == ""' "13c (F2 <- F1@0): no factor-covariance candidate (got [`c2'])"
tm_ok `="`c3'" == "F1:F2 F2:F1"' "13c (F2 <- F1@0): both paths are candidates (got [`c3'])"
* premise: sem refuses both spellings of that covariance
foreach c in "cov(F1*F2)" "cov(F1*e.F2)" {
    capture sem (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1@0), `c' iterate(1)
    tm_ok `=_rc == 498' "13c premise: sem refuses `c' beside (F2 <- F1@0) (rc `=_rc')"
}
* the same for a covariate path at 0: F1 and F3 endogenous, F2 exogenous
quietly import delimited using "fixtures/data/case_I.csv", clear varnames(1) delimiters(",")
quietly generate byte x = mod(_n, 2)
capture noisily dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F3 -> y7 y8 y9) (F1 <- x) (F3 <- x@0), cov(x*F2@0) metric(unitvariance) mindices
tm_ok `=_rc == 0' "13c the fit with (F1 <- x) (F3 <- x@0) and mindices runs"
mata: st_local("c2", tm_cnames(2))
tm_ok `="`c2'" == "/cov(e.F1,e.F3)"' "13c (F3 <- x@0): the only factor-covariance candidate joins the two endogenous factors (got [`c2'])"


* ======================================================================================================
* 8: refusals
* ======================================================================================================
display as text _n "test_mi_post: 8. refusals (rc 198 exactly, each with its own message, nothing fitted)"
quietly import delimited using "fixtures/data/mg_E.csv", clear varnames(1) delimiters(",")
local m8 "(F -> y1 y2 y3 y4 y5)"
quietly dwlsmv `m8', metric(unitvariance) mindices
mata: tm_save()
tm_has
local h = r(has)
tm_ok `=`h'' "8 baseline: the fit with mindices posts e(MI)"
tm_refuse "mindices with efa()" "dwlsmv `m8', efa(F) mindices" "efa" 1
tm_refuse "mindices with group() and invariance()" "dwlsmv `m8', group(g) invariance(metric) metric(unitvariance) mindices" "group" 1
tm_refuse "mindices with group()" "dwlsmv `m8', group(g) metric(unitvariance) mindices" "group" 1
tm_refuse "mindices with invariance()" "dwlsmv `m8', invariance(metric) metric(unitvariance) mindices" "invariance" 1
tm_refuse "minchi2(3) without mindices" "dwlsmv `m8', metric(unitvariance) minchi2(3)" "minchi2" 1
tm_refuse "minchi2(-1)" "dwlsmv `m8', metric(unitvariance) mindices minchi2(-1)" "minchi2" 1
tm_refuse "minchi2(abc)" "dwlsmv `m8', metric(unitvariance) mindices minchi2(abc)" "minchi2" 1
tm_refuse "minchi2(.)" "dwlsmv `m8', metric(unitvariance) mindices minchi2(.)" "minchi2" 1
tm_refuse "minchi2()" "dwlsmv `m8', metric(unitvariance) mindices minchi2()" "minchi2" 1
tm_refuse "replay minchi2(-1) with e(MI)" "dwlsmv, minchi2(-1)" "minchi2" 1
tm_refuse "replay minchi2(abc) with e(MI)" "dwlsmv, minchi2(abc)" "minchi2" 1
* the control: the same options valid
tm_run dwlsmv `m8', metric(unitvariance) mindices minchi2(3)
local rc = r(rc)
tm_has
local h = r(has)
tm_ok `=`rc' == 0' "8 control: mindices minchi2(3) runs"
tm_ok `=`h'' "8 control: and posts e(MI)"
* replay of a fit without e(MI)
quietly dwlsmv `m8', metric(unitvariance)
tm_refuse "replay mindices without e(MI)" "dwlsmv, mindices" "$TM_PH_REFIT" 0
tm_refuse "replay minchi2(3) without e(MI)" "dwlsmv, minchi2(3)" "$TM_PH_REFIT" 0
tm_has
local h = r(has)
tm_ok `=`h' == 0' "8 the refused replays did not post e(MI)"
* each message is its own: efa, group, minchi2 without mindices, invalid minchi2, replay without e(MI)
* messages 1 (efa), 2 (group+invariance), 5 (minchi2 without), 6 (minchi2(-1)), 12 (replay mindices)
mata: st_local("dup", strofreal(tm_distinct((1 \ 2 \ 5 \ 6 \ 12))))
tm_ok `=`dup' == 0' "8 the messages of five different refusals are pairwise different (`dup' equal pairs)"
* ---- 8b (step 6 review, 2026-12-02): `syntax' also accepts a space before the parenthesis and no separator after
* another option's parenthesis. Each refusal holds in those spellings (demonstrated violation; the test came first)
quietly dwlsmv `m8', metric(unitvariance) mindices
mata: tm_save()
tm_refuse "minchi2 (3) without mindices" "dwlsmv `m8', metric(unitvariance) minchi2 (3)" "minchi2() needs" 1
tm_refuse "metric()minchi2(3) without mindices" "dwlsmv `m8', metric(unitvariance)minchi2(3)" "minchi2() needs" 1
tm_refuse "minchi2 (-1)" "dwlsmv `m8', metric(unitvariance) mindices minchi2 (-1)" "minchi2() must" 1
tm_refuse "minchi2 (abc)" "dwlsmv `m8', metric(unitvariance) mindices minchi2 (abc)" "minchi2() must" 1
tm_refuse "minchi2 ()" "dwlsmv `m8', metric(unitvariance) mindices minchi2 ()" "minchi2() must" 1
tm_refuse "level(90)minchi2(abc)" "dwlsmv `m8', metric(unitvariance) mindices level(90)minchi2(abc)" "minchi2() must" 1
tm_refuse "replay minchi2 (-1) with e(MI)" "dwlsmv, minchi2 (-1)" "minchi2() must" 1
tm_refuse "replay minchi2 (abc) with e(MI)" "dwlsmv, minchi2 (abc)" "minchi2() must" 1
tm_refuse "replay level(90)minchi2(abc) with e(MI)" "dwlsmv, level(90)minchi2(abc)" "minchi2() must" 1
tm_run dwlsmv, minchi2 (3)
local rc = r(rc)
tm_ok `=`rc' == 0' "8b control: replay minchi2 (3) with e(MI) runs"
quietly dwlsmv `m8', metric(unitvariance)
tm_refuse "replay minchi2 (3) without e(MI)" "dwlsmv, minchi2 (3)" "$TM_PH_REFIT" 0
tm_refuse "replay level(90)minchi2(3) without e(MI)" "dwlsmv, level(90)minchi2(3)" "$TM_PH_REFIT" 0


* ======================================================================================================
* 9: df 0
* ======================================================================================================
display as text _n "test_mi_post: 9. df 0"
quietly import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
tm_run dwlsmv (F -> y1 y2 y3), mindices
local rc = r(rc)
tm_has
local h = r(has)
tm_ok `=`rc' == 0 & e(df_T3) == 0' "9 case_E y1-y3: rc 0, df_T3 = 0"
tm_ok `=`h'' "9 e(MI) is posted at df 0"
mata: st_local("ar", invtokens(strofreal(tm_allr())))
local nr : word 1 of `ar'
local nar : word 2 of `ar'
* one factor: no loading, path or factor-covariance candidate; 3 residual covariances
tm_ok `=`nr' == 3 & `nar' == 3' "9 three candidates, every statistic .r in all (`nr' rows, `nar' all .r)"
mata: st_local("res", invtokens(strofreal(tm_disp(0))))
local ns : word 1 of `res'
local tl : word 5 of `res'
mata: st_local("l0", strofreal(tm_find(st_global("TM_LG"), st_global("TM_PH_TITLE")) == 1 & tm_find(st_global("TM_LG"), st_global("TM_PH_DF0")) == 1 & tm_after("candidates") == 0))
tm_ok `=`ns' == 0' "9 no table row is displayed (`ns')"
tm_ok `=`tl' > 0 & `l0' >= 1' "9 one line replaces the table and says df = 0 (title line `tl', check `l0')"

* ======================================================================================================
* 10: df 1
* ======================================================================================================
display as text _n "test_mi_post: 10. df 1"
quietly import delimited using "fixtures/data/case_D.csv", clear varnames(1) delimiters(",")
tm_run dwlsmv (F -> y1 y2 y3 y4), cov(e.y1*e.y2) mindices
local rc = r(rc)
tm_ok `=`rc' == 0 & e(df_T3) == 1' "10 case_D one factor with cov(e.y1*e.y2): rc 0, df_T3 = 1 (premise)"
local t3 = e(T3)
mata: st_local("d1", invtokens(strofreal(tm_df1(`t3', 1e-6))))
local nn : word 1 of `d1'
local ne : word 2 of `d1'
tm_ok `=`nn' >= 1 & `ne' == `nn'' "10 every nonmissing mi (`ne' of `nn') equals e(T3) = `t3' within 1e-6 relative"
mata: st_local("l1", strofreal(tm_after(st_global("TM_PH_DF1"))))
tm_ok `=`l1' >= 1' "10 a line saying df = 1 follows the title (lines with the phrase `l1')"

* ======================================================================================================
* 11: a repaired pair
* ======================================================================================================
display as text _n "test_mi_post: 11. repaired pair (emptycell)"
quietly import delimited using "fixtures/data/emptycell.csv", clear varnames(1) delimiters(",")
foreach ord in "y1 y2 y3 y4" "y3 y1 y4 y2" {
    tm_run dwlsmv (F -> `ord'), mindices
    local rc = r(rc)
    tm_ok `=`rc' == 0' "11 [`ord'] the fit with mindices runs"
    mata: st_local("pr", invtokens(strofreal(tm_pair("/cov(e.y1,e.y2)"))))
    local f : word 1 of `pr'
    local nb : word 2 of `pr'
    local isb : word 3 of `pr'
    local num : word 4 of `pr'
    tm_ok `=`f' == 1 & `isb' == 1 & `num' == 1' "11 [`ord'] /cov(e.y1,e.y2): mi and p are .b, epc and sepc numeric"
    tm_ok `=`nb' == 1' "11 [`ord'] exactly one row is .b (`nb')"
    mata: st_local("eq", strofreal(tm_numeric("/cov(e.y3,e.y4)")))
    tm_ok `=`eq'' "11 [`ord'] the equivalent candidate /cov(e.y3,e.y4) has a numeric mi and p"
    mata: st_local("c1", strofreal(tm_cnt2("y1", "y2")))
    tm_run dwlsmv (F -> `ord')
    mata: st_local("c0", strofreal(tm_cnt2("y1", "y2")))
    tm_ok `=`c1' > `c0'' "11 [`ord'] the footnote names the pair: lines with y1 and y2, with mindices `c1', without `c0'"
}

* ======================================================================================================
* 12: not converged
* ======================================================================================================
display as text _n "test_mi_post: 12. not converged"
quietly import delimited using "fixtures/data/marker_trap.csv", clear varnames(1) delimiters(",") stringcols(_all)
quietly destring q* att*, replace
tm_run dwlsmv (MathAb -> q1@1 q2@1 q3-q8) (MathAtt -> att1-att5) (MathAtt -> MathAb), mindices
local rc = r(rc)
tm_has
local h = r(has)
tm_ok `=`rc' == 0' "12 the fit with mindices ends at rc 0"
tm_ok `=e(converged) == 0' "12 PREMISE: the fit does not converge (the data no longer provoke the case)"
tm_ok `=`h' == 0' "12 no e(MI) for a fit that did not converge"
mata: st_local("nn", strofreal(tm_find(st_global("TM_LG"), st_global("TM_PH_NOTE"))))
tm_ok `=`nn' >= 1' "12 a note mentions modification indices (`nn' lines)"

* ======================================================================================================
* 14: keepbound, a pair at the bound
* ======================================================================================================
display as text _n "test_mi_post: 14. keepbound"
quietly import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
quietly generate byte y7 = y1
tm_run dwlsmv (F1 -> y1 y2 y3 y7) (F2 -> y4 y5 y6), metric(unitvariance) keepbound mindices
local rc = r(rc)
tm_ok `=`rc' == 0' "14 y7 = y1 with keepbound and mindices: rc 0"
* y7 is the fourth indicator, y1 the first: the candidate is /cov(e.y1,e.y7)
mata: st_local("pr", invtokens(strofreal(tm_pair("/cov(e.y1,e.y7)"))))
local f : word 1 of `pr'
local isb : word 3 of `pr'
local num : word 4 of `pr'
tm_ok `=`f' == 1 & `isb' == 1' "14 the pair's own candidate /cov(e.y1,e.y7) has mi and p .b"
tm_ok `=`num' == 1' "14 epc and sepc stay numeric there (spec: EPC and sEPC stay)"

* ======================================================================================================
* 15: difftest and standardized neither read nor depend on e(MI)
* ======================================================================================================
display as text _n "test_mi_post: 15. difftest and standardized"
quietly import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
local mA "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6)"
quietly dwlsmv `mA', cov(F1*F2@0) metric(unitvariance)
estimates store tm_b0
quietly dwlsmv `mA', metric(unitvariance)
estimates store tm_b1
quietly dwlsmv `mA', cov(F1*F2@0) metric(unitvariance) mindices
estimates store tm_m0
quietly dwlsmv `mA', metric(unitvariance) mindices
estimates store tm_m1
quietly difftest tm_b0 tm_b1
matrix tm_S0 = r(steps)
matrix tm_M0 = r(models)
local i 0
foreach pr in "tm_m0 tm_b1" "tm_b0 tm_m1" "tm_m0 tm_m1" {
    local ++i
    capture noisily quietly difftest `pr'
    local rc = _rc
    capture matrix tm_S1 = r(steps)
    capture matrix tm_M1 = r(models)
    tm_ok `=`rc' == 0' "15 difftest `pr' runs"
    if `rc' == 0 {
        tm_ok `=mreldif(tm_S0, tm_S1) <= 1e-12 & mreldif(tm_M0, tm_M1) <= 1e-12' "15 difftest `pr': r(steps) and r(models) equal those of the fits without e(MI) (1e-12; row names differ by design)"
    }
}
* standardized replay
quietly dwlsmv `mA' (F2 <- F1), metric(unitvariance) mindices
tm_run dwlsmv, standardized
local rcs1 = r(rc)
local hs1 = r(hasrt)
capture matrix tm_RTs1 = tm_RT
quietly dwlsmv `mA' (F2 <- F1), metric(unitvariance)
tm_run dwlsmv, standardized
local rcs0 = r(rc)
local hs0 = r(hasrt)
tm_ok `=`rcs1' == 0 & `rcs0' == 0' "15 dwlsmv, standardized runs with and without e(MI) (rc `rcs1', `rcs0')"
tm_ok `=`hs1' == `hs0'' "15 standardized returns r(table) in both cases or in neither (`hs1', `hs0')"
if `hs1' == 1 & `hs0' == 1 {
    tm_ok `=mreldif(tm_RTs1, tm_RT) <= 1e-12' "15 standardized r(table) with and without e(MI) (1e-12)"
}
else {
    display as text "test_mi_post: note 15 standardized returned no r(table); the comparison of its values is not made (GUESS: it posts elsewhere)"
}

* ======================================================================================================
display as text _n "test_mi_post: 16. no candidate; the row limit. 17. the domain of sEPC"
quietly import delimited using "fixtures/data/case_D.csv", clear varnames(1) delimiters(",")
tm_run dwlsmv (F -> y1@1 y2 y3 y4), cov(e.y1*e.y2@.01 e.y1*e.y3@.01 e.y1*e.y4@.01 e.y2*e.y3@.01 e.y2*e.y4@.01 e.y3*e.y4@.01) mindices
local rc = r(rc)
tm_has
local h = r(has)
mata: st_local("nn", strofreal(tm_find(st_global("TM_LG"), "no candidate")))
tm_ok `=`rc' == 0 & `h' == 0 & `nn' == 1' "16 no candidate: rc `rc', e(MI) posted `h', note lines `nn'"
quietly dwlsmv (F -> y1 y2 y3 y4)
local canon `"`e(canon)'"'
quietly generate byte tm_t = 1
quietly mata: dwlsmv_m11_stage1("tm_t", "y1 y2 y3 y4", 0, "")
mata: tm_dim(st_local("canon"), "y1 y2 y3 y4", "F", 5)
tm_ok `=("`mi_why'" == "dim") & ("`mi_m'" == "")' "16 six candidates, limit 5: mi_why [`mi_why'], no matrix"
mata: tm_dim(st_local("canon"), "y1 y2 y3 y4", "F", 6)
tm_ok `=("`mi_why'" == "") & ("`mi_m'" != "")' "16 six candidates, limit 6: the matrix is set"
capture mata: dwlsmv_m11_clear()
mata: st_local("n", strofreal(tm_domain()))
global TM_NF = $TM_NF + `n'

* 18, 7b: E0 again
display as text _n "test_mi_post: 18. a flipped fixed-0 row. 7b. rows with a missing RS; the df = 1 line"
quietly import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(F1*F2@0) metric(unitvariance) mindices
mata: tm_save()
tm_replay "7b E0 at minchi2(0), six candidates without an RS" "dwlsmv, minchi2(0)" 0 1
mata: st_local("l1", strofreal(tm_after(st_global("TM_PH_DF1"))))
tm_ok `=`l1' == 0' "7b no df = 1 line at df 9"
local canon `"`e(canon)';psi F2 F1 fixed 0"'
quietly generate byte tm_t = 1
quietly mata: dwlsmv_m11_stage1("tm_t", "y1 y2 y3 y4 y5 y6", 0, "")
mata: tm_dim(st_local("canon"), "y1 y2 y3 y4 y5 y6", "F1 F2", 1000)
mata: st_local("same", strofreal(tm_flip()))
tm_ok `=`same'' "18 E0 with psi F2 F1 fixed 0 written: the same rows, names, codes and values as e(MI)"
capture mata: dwlsmv_m11_clear()

mata:

// ---- helpers for checks 19 to 31 (no structs; every brace block multi-line) -----------------------

// first line of L holding ph (case-sensitive), 0 if none
real scalar tn_first(string colvector L, string scalar ph)
{
    real scalar i

    for (i = 1; i <= rows(L); i++) {
        if (strpos(L[i], ph) > 0) {
            return(i)
        }
    }
    return(0)
}

// 1 if the e(MI) rows named a and b both exist and share (row, col) but not class: a candidate collision
real scalar tn_collide(string scalar a, string scalar b)
{
    real matrix M
    real scalar ka, kb

    M  = st_matrix("e(MI)")
    ka = tm_row(a)
    kb = tm_row(b)
    if (ka == 0 | kb == 0) {
        return(0)
    }
    return(M[ka, 2] == M[kb, 2] & M[ka, 3] == M[kb, 3] & M[ka, 1] != M[kb, 1])
}

// 1 if the row named nm exists and mi and p are .r
real scalar tn_isr(string scalar nm)
{
    real matrix M
    real scalar k

    M = st_matrix("e(MI)")
    k = tm_row(nm)
    if (k == 0) {
        return(0)
    }
    return(M[k, 4] == .r & M[k, 5] == .r)
}

// a number as printed (d decimals; Stata prints the g form for a large one) against the stored value
real scalar tn_shown(real scalar shown, real scalar actual, real scalar d)
{
    if (missing(actual)) {
        return(missing(shown) == 1)
    }
    if (missing(shown)) {
        return(0)
    }
    return(abs(shown - actual) <= max((0.51 * 10^(-d), 1e-3 * abs(actual))))
}

// The displayed MI table in the log TM_LG, from the title line to the "Shown:" or "No index is at least" line.
// R: one row per data line: (class of the section it stands in, e(MI) row it is (0 if no label matches),
//    RS, p, EPC, sEPC as printed, number of fields on the line). H: the section heads, in order of appearance.
void tn_table(real matrix R, string colvector H)
{
    real matrix M
    string colvector L, lab, hn
    string rowvector tk
    string scalar lft, rgt
    real colvector hc
    real rowvector v
    real scalar i, j, k, tl, p, sec, hit, nt

    M   = st_matrix("e(MI)")
    lab = tm_names()
    for (k = 1; k <= rows(lab); k++) {
        lab[k] = tm_label(lab[k])
    }
    hn  = ("Loadings" \ "Paths" \ "Factor covariances" \ "Residual covariances")
    hc  = (1 \ 3 \ 2 \ 10)
    L   = cat(st_global("TM_LG"))
    tl  = tm_title(L)
    R   = J(0, 7, .)
    H   = J(0, 1, "")
    sec = 0
    if (tl == 0) {
        return
    }
    for (i = tl + 1; i <= rows(L); i++) {
        if (strpos(L[i], "Shown:") > 0 | strpos(L[i], "No index is at least") > 0) {
            break
        }
        p = strpos(L[i], "|")
        if (p == 0) {
            continue
        }
        lft = strtrim(substr(L[i], 1, p - 1))
        rgt = strtrim(substr(L[i], p + 1, .))
        if (lft == "") {
            continue
        }
        if (rgt == "") {
            sec = 0
            for (j = 1; j <= 4; j++) {
                if (hn[j] == lft) {
                    sec = hc[j]
                }
            }
            H = H \ lft
            continue
        }
        hit = 0
        for (k = 1; k <= rows(lab); k++) {
            if (lab[k] == lft) {
                hit = k
            }
        }
        tk = tokens(rgt)
        nt = cols(tk)
        v  = J(1, 4, .)
        for (j = 1; j <= min((4, nt)); j++) {
            v[j] = strtoreal(tk[j])
        }
        R = R \ (sec, hit, v, nt)
    }
}

// 23: the displayed numbers, heads and sections against e(MI); returns the number of failures
real scalar tn_tab()
{
    real matrix M, R
    string colvector H, wh
    string rowvector hn
    real colvector cls
    real scalar nf, n, nexp, nunm, r, j, k, bc, br, bp, be, bs, ndp, nds, n3, n2, ok

    nf   = 0
    M    = st_matrix("e(MI)")
    tn_table(R, H)
    n    = rows(R)
    nexp = sum(M[., 4] :< .)
    nunm = sum(R[., 2] :== 0)
    nf = nf + tm_chk("23 the table shows one line per e(MI) row with a numeric RS at minchi2(0): " + strofreal(n) +
                     " of " + strofreal(nexp), n == nexp & n > 0)
    nf = nf + tm_chk("23 every table line is one e(MI) row (its label is found) with four fields",
                     nunm == 0 & sum(R[., 7] :!= 4) == 0)
    if (n == 0 | nunm > 0) {
        return(nf)
    }

    bc  = 0
    br  = 0
    bp  = 0
    be  = 0
    bs  = 0
    ndp = 0
    nds = 0
    n3  = 0
    n2  = 0
    for (r = 1; r <= n; r++) {
        k = R[r, 2]
        if (R[r, 1] != M[k, 1]) {
            bc = bc + 1
        }
        if (tn_shown(R[r, 3], M[k, 4], 3) == 0) {
            br = br + 1
        }
        if (tn_shown(R[r, 4], M[k, 5], 4) == 0) {
            bp = bp + 1
        }
        if (tn_shown(R[r, 5], M[k, 6], 4) == 0) {
            be = be + 1
        }
        if (tn_shown(R[r, 6], M[k, 7], 4) == 0) {
            bs = bs + 1
        }
        if (abs(M[k, 5] - chi2tail(2, M[k, 4])) > 0.01) {
            ndp = ndp + 1
        }
        if (M[k, 7] < .) {
            if (abs(M[k, 7] - M[k, 6]) > 0.01) {
                nds = nds + 1
            }
        }
        if (M[k, 1] == 3) {
            n3 = n3 + 1
        }
        if (M[k, 1] == 2) {
            n2 = n2 + 1
        }
    }
    // R20: each line stands under the head of its own class, and the heads are those of the classes shown, in order
    hn = ("Loadings", "Paths", "Factor covariances", "Residual covariances")
    cls = (1 \ 3 \ 2 \ 10)
    wh  = J(0, 1, "")
    for (j = 1; j <= 4; j++) {
        if (sum(R[., 1] :== cls[j]) > 0) {
            wh = wh \ hn[j]
        }
    }
    ok = (rows(H) == rows(wh))
    if (ok == 1) {
        if (rows(wh) > 0) {
            ok = (sum(H :!= wh) == 0)
        }
    }
    nf = nf + tm_chk("23 premise: path and factor-covariance rows are both shown (" + strofreal(n3) + ", " + strofreal(n2) + ")",
                     n3 >= 1 & n2 >= 1)
    nf = nf + tm_chk("23 R20 every line stands under the head of its own class (" + strofreal(bc) + " misplaced)", bc == 0)
    nf = nf + tm_chk("23 R20 the section heads are Loadings, Paths, Factor covariances, Residual covariances, those present, in that order",
                     ok == 1)
    // R22, R21: the printed p and sEPC are e(MI)'s, and the premises that tell them from the mutants' columns
    nf = nf + tm_chk("23 R22 premise: " + strofreal(ndp) + " rows have p more than .01 from chi2tail(2, RS)", ndp >= 1)
    nf = nf + tm_chk("23 R22 the printed RS equals e(MI)'s (" + strofreal(br) + " off)", br == 0)
    nf = nf + tm_chk("23 R22 the printed p equals e(MI)'s (" + strofreal(bp) + " off)", bp == 0)
    nf = nf + tm_chk("23 the printed EPC equals e(MI)'s (" + strofreal(be) + " off)", be == 0)
    nf = nf + tm_chk("23 R21 premise: " + strofreal(nds) + " rows have sEPC more than .01 from EPC", nds >= 1)
    nf = nf + tm_chk("23 R21 the printed sEPC equals e(MI)'s (" + strofreal(bs) + " off)", bs == 0)
    return(nf)
}

// the lines under the table against e(MI): the not-identified and the no-denominator count lines
real scalar tn_under(string scalar lbl)
{
    real matrix M
    string colvector L
    real scalar nf, i, tl, n, nr, nd, cr, cd, ar, br, ad, bd

    nf = 0
    M  = st_matrix("e(MI)")
    L  = cat(st_global("TM_LG"))
    tl = tm_title(L)
    n  = rows(M)
    nr = sum(M[., 4] :== .r)
    nd = sum(M[., 4] :== .d)
    cr = 0
    cd = 0
    ar = .
    br = .
    ad = .
    bd = .
    if (tl > 0) {
        for (i = tl + 1; i <= rows(L); i++) {
            if (strpos(L[i], "Not identified if added to this model") > 0) {
                cr = cr + 1
                if (regexm(L[i], "([0-9]+) of ([0-9]+) candidates")) {
                    ar = strtoreal(regexs(1))
                    br = strtoreal(regexs(2))
                }
            }
            if (strpos(L[i], "No usable denominator") > 0) {
                cd = cd + 1
                if (regexm(L[i], "([0-9]+) of ([0-9]+) candidates")) {
                    ad = strtoreal(regexs(1))
                    bd = strtoreal(regexs(2))
                }
            }
        }
    }
    nf = nf + tm_chk(lbl + " R23 the not-identified line: " + strofreal(nr) + " of " + strofreal(n) +
                     " rows are .r, the log has " + strofreal(cr) + " such line(s) saying " + strofreal(ar) + " of " + strofreal(br),
                     cr == (nr > 0) & (nr == 0 | (ar == nr & br == n)))
    nf = nf + tm_chk(lbl + " the no-denominator line agrees with the " + strofreal(nd) + " .d row(s)",
                     cd == (nd > 0) & (nd == 0 | (ad == nd & bd == n)))
    return(nf)
}

// 25: the pairs the footnote lists, joined by ";" ("[no footnote]" if its two bounding lines are not in the log)
string scalar tn_foot()
{
    string colvector L
    string scalar out
    real scalar i, a, b

    L = cat(st_global("TM_LG"))
    a = tn_first(L, "kept at the bound:")
    b = tn_first(L, "The other indices also use")
    if (a == 0 | b == 0) {
        return("[no footnote]")
    }
    if (b <= a) {
        return("[no footnote]")
    }
    out = ""
    for (i = a + 1; i < b; i++) {
        if (out != "") {
            out = out + ";"
        }
        out = out + strtrim(L[i])
    }
    return(out)
}

// 33: (times the line "The other indices also use" is in the log) and, joined by ";", the pairs listed under "no index of its own:"
string scalar tn_shared()
{
    string colvector L
    string scalar out
    real scalar i, a, n

    L   = cat(st_global("TM_LG"))
    n   = sum(strpos(L, "The other indices also use") :> 0)
    a   = tn_first(L, "no index of its own:")
    if (n == 0) {
        return("0|" + (a > 0 ? "a list without the line" : ""))
    }
    out = strofreal(n) + "|"
    if (a > 0) {
        for (i = a + 1; i <= rows(L); i++) {
            if (strpos(L[i], "The other indices also use") > 0) {
                break
            }
            out = out + (i > a + 1 ? ";" : "") + strtrim(L[i])
        }
    }
    return(out)
}

// 26: (line of the title, line of the first notes-block line holding ph); 0 where absent
real rowvector tn_order(string scalar ph)
{
    string colvector L

    L = cat(st_global("TM_LG"))
    return((tm_title(L), tn_first(L, ph)))
}

// 27: (table lines, of them with four fields, lines wider than maxw from the title to "Shown:", lines holding a ~)
real rowvector tn_wide(real scalar maxw)
{
    real matrix R
    string colvector H, L
    real scalar i, tl, el, nw, nc

    tn_table(R, H)
    L  = cat(st_global("TM_LG"))
    tl = tm_title(L)
    if (tl == 0) {
        return((0, 0, ., 0))
    }
    el = rows(L)
    for (i = tl + 1; i <= rows(L); i++) {
        if (strpos(L[i], "Shown:") > 0) {
            el = i
            break
        }
    }
    nw = 0
    nc = 0
    for (i = tl; i <= el; i++) {
        if (strlen(L[i]) > maxw) {
            nw = nw + 1
        }
        if (strpos(L[i], "~") > 0) {
            nc = nc + 1
        }
    }
    return((rows(R), sum(R[., 7] :== 4), nw, nc))
}

end

* ======================================================================================================
* 19 (R10): a loading candidate with the repaired pair's own (row, col) stays numeric
* ======================================================================================================
* emptycell has four indicators only, and a two-factor model on four binary indicators has no identified cross loading
* (the single tetrad), so two more binary indicators are made here, from a seed. The model's indicator order is the order
* of first appearance (spec D9): y1 y3 y5 y2 y4 y6, so the pair (y1, y2) is the pair (1, 4): its rescov row is
* (row 4, col 1), and the cross loading y2 <- F1 is the loading row (4, 1). The test reads both rows' (row, col) from
* e(MI) (tn_collide), so it does not depend on this reading; it fails as a premise if the two do not coincide.
display as text _n "test_mi_post: 19. a cross loading with the repaired pair's own (row, col) stays numeric (R10)"
quietly import delimited using "fixtures/data/emptycell.csv", clear varnames(1) delimiters(",")
set seed 20261203
quietly generate byte y5 = (runiform() < invlogit(-.5 + 1.4 * y1 + 1.4 * y3))
quietly generate byte y6 = (runiform() < invlogit(-.5 + 1.4 * y2 + 1.4 * y4))
tm_run dwlsmv (F1 -> y1 y3 y5) (F2 -> y2 y4 y6), metric(unitvariance) mindices
local rc = r(rc)
tm_has
local h = r(has)
tm_ok `=`rc' == 0 & `h' == 1' "19 the two-factor fit runs and posts e(MI)"
if `rc' == 0 & `h' == 1 {
    mata: st_local("pr", invtokens(strofreal(tm_pair("/cov(e.y1,e.y2)"))))
    local f : word 1 of `pr'
    local nb : word 2 of `pr'
    local isb : word 3 of `pr'
    local num : word 4 of `pr'
    tm_ok `=`f' == 1 & `isb' == 1 & `num' == 1' "19 /cov(e.y1,e.y2): mi and p are .b, epc and sepc numeric"
    tm_ok `=`nb' == 1' "19 exactly one row is .b (`nb')"
    mata: st_local("co", strofreal(tn_collide("/cov(e.y1,e.y2)", "y2:F1")))
    tm_ok `=`co'' "19 PREMISE: the loading row y2:F1 has the same (row, col) as the pair's rescov row"
    mata: st_local("nm", strofreal(tm_numeric("y2:F1")))
    tm_ok `=`nm'' "19 PREMISE and check: the colliding loading y2:F1 has a numeric mi and p (not .b, not a missing code)"
}

* ======================================================================================================
* 20 (R11): .r before .b: the repaired pair at df 0 stays .r
* ======================================================================================================
display as text _n "test_mi_post: 20. df 0 on emptycell: the repaired pair's row is .r, not .b (R11)"
quietly import delimited using "fixtures/data/emptycell.csv", clear varnames(1) delimiters(",")
tm_run dwlsmv (F -> y1 y2 y3), mindices
local rc = r(rc)
tm_has
local h = r(has)
tm_ok `=`rc' == 0 & `h' == 1 & e(df_T3) == 0' "20 emptycell y1 y2 y3: rc 0, e(MI) posted, df_T3 = 0 (premise)"
if `rc' == 0 & `h' == 1 {
    mata: st_local("ar", invtokens(strofreal(tm_allr())))
    local nr : word 1 of `ar'
    local nar : word 2 of `ar'
    mata: st_local("pr", invtokens(strofreal(tm_pair("/cov(e.y1,e.y2)"))))
    local f : word 1 of `pr'
    local nb : word 2 of `pr'
    mata: st_local("isr", strofreal(tn_isr("/cov(e.y1,e.y2)")))
    tm_ok `=`nr' == 3 & `nar' == 3' "20 three candidates, every statistic .r in all (`nr' rows, `nar' all .r)"
    tm_ok `=`f' == 1 & `isr' == 1' "20 the repaired pair's own row /cov(e.y1,e.y2) has mi and p .r"
    tm_ok `=`nb' == 0' "20 no row is .b at df 0 (`nb')"
}

* ======================================================================================================
* 21 (R14): a conditional fit's non-identified candidate has sEPC .r, not .s
* ======================================================================================================
* F with a direct effect of x on each indicator and cov(x*F@0): 3 loadings + 3 kappas = 6 free rows against 3 slopes and
* 3 correlations, so df 0 (premise) and all three residual-covariance candidates are .r.
display as text _n "test_mi_post: 21. a covariate fit: a non-identified candidate has sEPC .r (R14)"
quietly import delimited using "fixtures/data/condx_A.csv", clear varnames(1) delimiters(",")
tm_run dwlsmv (F -> y1 y2 y3) (y1 <- x) (y2 <- x) (y3 <- x), cov(x*F@0) metric(unitvariance) mindices
local rc = r(rc)
tm_has
local h = r(has)
tm_ok `=`rc' == 0 & `h' == 1 & e(df_T3) == 0' "21 the conditional fit runs, posts e(MI), df_T3 = 0 (premise)"
if `rc' == 0 & `h' == 1 {
    mata: st_local("ar", invtokens(strofreal(tm_allr())))
    local nr : word 1 of `ar'
    local nar : word 2 of `ar'
    tm_ok `=`nr' >= 1 & `nr' == `nar'' "21 every row has mi, p, epc and sepc all .r, sepc included (`nr' rows, `nar' all .r)"
}

* ======================================================================================================
* 22 (R15): the name of a covariance between two exogenous factors when another factor is endogenous
* ======================================================================================================
* F2 <- F1 makes F2 endogenous; cov(F1*F3@0) writes the exogenous pair (1,3) at 0, so it is flipped to a candidate. Freed
* with F2 endogenous it is still an exogenous-exogenous covariance: /cov(F1,F3), not /cov(e.F1,e.F3). The others
* (F2 with F1 or F3) are refused by the surface rule, so this is the only class-2 row.
display as text _n "test_mi_post: 22. the name of an exogenous-exogenous covariance beside an endogenous factor (R15)"
quietly import delimited using "fixtures/data/case_I.csv", clear varnames(1) delimiters(",")
tm_run dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F3 -> y7 y8 y9) (F2 <- F1), cov(F1*F3@0) metric(unitvariance) mindices
local rc = r(rc)
tm_has
local h = r(has)
tm_ok `=`rc' == 0 & `h' == 1' "22 the fit runs and posts e(MI)"
if `rc' == 0 & `h' == 1 {
    mata: st_local("c2", tm_cnames(2))
    tm_ok `="`c2'" == "/cov(F1,F3)"' "22 the only class-2 row is named /cov(F1,F3) (got [`c2'])"
}

* ======================================================================================================
* 23 (R20, R21, R22; the count line of R23): the displayed table against e(MI)
* 28 (R28): minchi2() at estimation changes the display
* ======================================================================================================
display as text _n "test_mi_post: 23. the displayed table (sections, p, EPC, sEPC) against e(MI); 28. minchi2() at estimation"
quietly import delimited using "fixtures/data/case_I.csv", clear varnames(1) delimiters(",")
local mI "(F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F3 -> y7 y8 y9) (F2 <- F1) (F3 <- F1)"
tm_run dwlsmv `mI', metric(unitvariance) mindices minchi2(0)
local rc = r(rc)
tm_ok `=`rc' == 0' "23 the fit with mindices minchi2(0) runs"
if `rc' == 0 {
    mata: st_local("n", strofreal(tn_tab()))
    global TM_NF = $TM_NF + `n'
    mata: st_local("n", strofreal(tn_under("23 I1")))
    global TM_NF = $TM_NF + `n'
    * 28: at minchi2(0) every row with a numeric RS is shown, more than at the default filter
    local fdef = invchi2tail(1, .05)
    mata: st_local("res", invtokens(strofreal(tm_disp(0))))
    local ns : word 1 of `res'
    local expct : word 2 of `res'
    mata: st_local("sp", invtokens(strofreal(tm_split(`fdef'))))
    local nbelow : word 2 of `sp'
    tm_ok `=`ns' == `expct' & `expct' > 0' "28 minchi2(0) at estimation: rows shown (`ns') equal the numeric rows of e(MI) (`expct')"
    tm_ok `=`nbelow' >= 1' "28 premise: `nbelow' numeric rows lie below the default filter, so the default would show fewer"
}
tm_run dwlsmv `mI', metric(unitvariance) mindices minchi2(1e6)
local rc = r(rc)
mata: st_local("res", invtokens(strofreal(tm_disp(1e6))))
local ns : word 1 of `res'
local expct : word 2 of `res'
mata: st_local("nn", strofreal(tm_find(st_global("TM_LG"), "No index is at least")))
tm_ok `=`rc' == 0 & `ns' == 0 & `expct' == 0 & `nn' == 1' "28 minchi2(1e6) at estimation: no row shown (`ns'), one No-index line (`nn')"

* ======================================================================================================
* 24 (R23, R26): df = 1 with no admissible candidate: the not-identified line, and no df = 1 line
* ======================================================================================================
* Two factors of two indicators, factor covariance free, the four cross-factor residual covariances fixed at 0.05 (not
* candidates): 4 loadings + 1 covariance against 6 correlations, df 1. Every candidate (4 cross loadings, rescov (2,1) and
* (4,3)) lies in the one direction the model already spans (checked numerically in R, ident2.R: rank 5 of 6 with the
* offsets 0, .05, -.05, .1), so all six are .r. The premise is asserted, not assumed.
display as text _n "test_mi_post: 24. df 1 with no admissible candidate: no df = 1 line (R26), the not-identified count (R23)"
quietly import delimited using "fixtures/data/case_D.csv", clear varnames(1) delimiters(",")
tm_run dwlsmv (F1 -> y1 y2) (F2 -> y3 y4), metric(unitvariance) cov(e.y1*e.y3@.05 e.y1*e.y4@.05 e.y2*e.y3@.05 e.y2*e.y4@.05) mindices
local rc = r(rc)
tm_has
local h = r(has)
local df = e(df_T3)
tm_ok `=`rc' == 0 & `h' == 1 & `df' == 1' "24 the fit runs, posts e(MI), df_T3 = 1 (premise; rc `rc', df `df')"
if `rc' == 0 & `h' == 1 {
    mata: st_local("ar", invtokens(strofreal(tm_allr())))
    local nr : word 1 of `ar'
    local nar : word 2 of `ar'
    tm_ok `=`nr' >= 1 & `nr' == `nar'' "24 premise: every candidate is .r in all four statistics (`nar' of `nr')"
    mata: st_local("n", strofreal(tn_under("24")))
    global TM_NF = $TM_NF + `n'
    mata: st_local("l1", strofreal(tm_after(st_global("TM_PH_DF1"))))
    tm_ok `=`l1' == 0' "24 no df = 1 line when no candidate has an RS (lines with the phrase after the title: `l1')"
}

* ======================================================================================================
* 25 (R25) and 26 (R33): the footnote lists exactly the .b pairs; the table comes before the notes block
* ======================================================================================================
display as text _n "test_mi_post: 25. the footnote lists the .b pairs only (R25). 26. the table precedes the notes block (R33)"
quietly import delimited using "fixtures/data/emptycell.csv", clear varnames(1) delimiters(",")
tm_run dwlsmv (F -> y1 y2 y3 y4), mindices
local rc = r(rc)
tm_has
local h = r(has)
tm_ok `=`rc' == 0 & `h' == 1' "25 emptycell with mindices runs and posts e(MI)"
if `rc' == 0 & `h' == 1 {
    mata: st_local("ft", tn_foot())
    tm_ok `="`ft'" == "cov(e.y1,e.y2)"' "25 the footnote lists exactly the pair cov(e.y1,e.y2) (got [`ft'])"
    mata: st_local("od", invtokens(strofreal(tn_order("One-empty-cell repair applied to"))))
    local tl : word 1 of `od'
    local nl : word 2 of `od'
    tm_ok `=`tl' > 0 & `nl' > 0' "26 PREMISE: the title line (`tl') and the notes line One-empty-cell repair (`nl') are both in the log"
    tm_ok `=`tl' > 0 & `nl' > `tl'' "26 the table (title at line `tl') comes before the notes block (line `nl')"
    mata: st_local("n", strofreal(tn_under("25")))
    global TM_NF = $TM_NF + `n'
}

* ======================================================================================================
* 27 (R27): linesize 80 and long names: every table line is one line of at most 80
* ======================================================================================================
* Two 29-character indicator names: cov(e.<a>,e.<b>) is 68 characters, so its label is cut ("~") to the column. If the
* column were wider the line would exceed 80 and Stata would wrap it (fewer than four fields on the line). Both are read.
display as text _n "test_mi_post: 27. linesize 80, long names (R27)"
quietly import delimited using "fixtures/data/case_D.csv", clear varnames(1) delimiters(",")
quietly rename y1 indicator_long_name_number_01
quietly rename y2 indicator_long_name_number_02
set linesize 80
tm_run dwlsmv (F -> indicator_long_name_number_01 indicator_long_name_number_02 y3 y4), mindices minchi2(0)
local rc = r(rc)
set linesize 200
tm_has
local h = r(has)
tm_ok `=`rc' == 0 & `h' == 1' "27 the fit with long names runs and posts e(MI)"
if `rc' == 0 & `h' == 1 {
    mata: st_local("wd", invtokens(strofreal(tn_wide(80))))
    local nrow : word 1 of `wd'
    local nfull : word 2 of `wd'
    local nwide : word 3 of `wd'
    local ncut : word 4 of `wd'
    tm_ok `=`nrow' >= 1 & `ncut' >= 1' "27 PREMISE: the table has rows (`nrow') and at least one label is cut with ~ (`ncut' lines)"
    tm_ok `=`nfull' == `nrow'' "27 every table row is a single line with four fields (`nfull' of `nrow')"
    tm_ok `=`nwide' == 0' "27 no line from the title to the Shown line is wider than 80 (`nwide' wider)"
}

* ======================================================================================================
* 29 (R29): mindices with group() alone and with invariance() alone: the MINDICES message itself
* 30 (R31, R32): minchi2() spelled without a space; a small negative value
* ======================================================================================================
display as text _n "test_mi_post: 29. group() alone, invariance() alone (R29). 30. minchi2 spellings and -.5 (R31, R32)"
quietly import delimited using "fixtures/data/mg_E.csv", clear varnames(1) delimiters(",")
local m8 "(F -> y1 y2 y3 y4 y5)"
quietly dwlsmv `m8', metric(unitvariance) mindices
mata: tm_save()
local mp "mindices is not available with group() or invariance()"
tm_refuse "29 mindices with group() alone, the mindices message" "dwlsmv `m8', group(g) metric(unitvariance) mindices" "`mp'" 1
tm_refuse "29 mindices with invariance() alone, the mindices message" "dwlsmv `m8', invariance(metric) metric(unitvariance) mindices" "`mp'" 1
tm_refuse "29 mindices with group() and invariance(), the mindices message" "dwlsmv `m8', group(g) invariance(metric) metric(unitvariance) mindices" "`mp'" 1
tm_refuse "30 minchi2(-.5)" "dwlsmv `m8', metric(unitvariance) mindices minchi2(-.5)" "minchi2() must" 1
tm_refuse "30 replay minchi2(-.5) with e(MI)" "dwlsmv, minchi2(-.5)" "minchi2() must" 1
tm_refuse "30 replay,minchi2(abc) with e(MI), no space" "dwlsmv,minchi2(abc)" "minchi2() must" 1
tm_run dwlsmv,minchi2(3)
local rc = r(rc)
tm_ok `=`rc' == 0' "30 control: replay dwlsmv,minchi2(3) with e(MI) runs"
quietly dwlsmv `m8', metric(unitvariance)
tm_refuse "30 replay,minchi2(3) without e(MI), no space" "dwlsmv,minchi2(3)" "$TM_PH_REFIT" 0
tm_refuse "30 replay,mindices without e(MI), no space" "dwlsmv,mindices" "$TM_PH_REFIT" 0
tm_has
local h = r(has)
tm_ok `=`h' == 0' "30 the refused replays did not post e(MI)"

* ======================================================================================================
* 32 (R24): the no-denominator line, on a hand-posted e(MI) (no fit reaches a .d row; the table reads e() alone)
* ======================================================================================================
display as text _n "test_mi_post: 32. the no-denominator line (R24)"
capture program drop tn_post
program tn_post, eclass
    tempname M
    matrix `M' = (1, 1, 2, 9, .0027, .3, .3 \ 10, 2, 1, .d, .d, .2, .4 \ 10, 3, 1, .d, .d, .1, .2 \ 10, 3, 2, .r, .r, .r, .r)
    matrix colnames `M' = class row col mi p epc sepc
    matrix rownames `M' = y1:F2 /cov(e.y1,e.y2) /cov(e.y1,e.y3) /cov(e.y2,e.y3)
    ereturn clear
    ereturn scalar df_T3 = 5
    ereturn matrix MI = `M'
end
tn_post
tm_run mata: dwlsmv_m11_mitab(., 80)
local rc = r(rc)
tm_ok `=`rc' == 0' "32 the table prints from the hand-posted e(MI)"
mata: st_local("n", strofreal(tn_under("32")))
global TM_NF = $TM_NF + `n'

* ======================================================================================================
* 33 (step 6 review, F3; owner, 2026-12-02): the line that the other indices also use a repaired or at-bound pair is
* printed whenever the fit has one, also where the table has no .b row; a pair without a .b row is named separately
* ======================================================================================================
display as text _n "test_mi_post: 33. the line on the other indices, with and without a .b row (F3)"
quietly import delimited using "fixtures/data/emptycell.csv", clear varnames(1) delimiters(",")
* the pair's covariance free, then fixed at a nonzero value: it is no candidate, so no row is .b
foreach o in "cov(e.y1*e.y2)" "cov(e.y1*e.y2@.05)" "cov(e.y2*e.y1)" {
    tm_run dwlsmv (F -> y1 y2 y3 y4), `o' metric(unitvariance) mindices
    local rc = r(rc)
    tm_has
    local h = r(has)
    tm_ok `=`rc' == 0 & `h' == 1' "33 [`o'] runs and posts e(MI)"
    if `rc' == 0 & `h' == 1 {
        mata: st_local("nb", strofreal(sum(st_matrix("e(MI)")[., 4] :== .b)))
        tm_ok `=`nb' == 0 & e(df_T3) > 0' "33 [`o'] PREMISE: no row is .b (`nb') and df > 0"
        mata: st_local("s", tn_shared())
        tm_ok `="`s'" == "1|cov(e.y1,e.y2)"' "33 [`o'] the line once, naming the pair (got [`s'])"
        tm_run dwlsmv
        mata: st_local("s", tn_shared())
        tm_ok `="`s'" == "1|cov(e.y1,e.y2)"' "33 [`o'] the same on replay (got [`s'])"
    }
}
* the pair has a .b row: the line once, and no second list
tm_run dwlsmv (F -> y3 y1 y4 y2), mindices
mata: st_local("s", tn_shared())
tm_ok `="`s'" == "1|"' "33 a .b row: the line once, no second list (got [`s'])"
* df 0: one line replaces the table
tm_run dwlsmv (F -> y1 y2 y3), mindices
local d0 = e(df_T3)
mata: st_local("s", tn_shared())
tm_ok `=`d0' == 0' "33 PREMISE: three indicators, df 0"
tm_ok `="`s'" == "0|"' "33 df 0: no such line (got [`s'])"
* no repaired or at-bound pair
quietly import delimited using "fixtures/data/case_D.csv", clear varnames(1) delimiters(",")
tm_run dwlsmv (F -> y1 y2 y3 y4), mindices
tm_has
local h = r(has)
mata: st_local("s", tn_shared())
tm_ok `=`h' == 1 & matmissing(e(Nresid)) == 1' "33 PREMISE: case_D posts e(MI) and e(Nresid)"
tm_ok `="`s'" == "0|"' "33 no repaired or at-bound pair: no such line (got [`s'])"
* kept at the bound, covariance free
quietly import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
quietly generate byte y7 = y1
tm_run dwlsmv (F1 -> y1 y2 y3 y7) (F2 -> y4 y5 y6), metric(unitvariance) keepbound cov(e.y1*e.y7@.05) mindices
local rc = r(rc)
tm_has
local h = r(has)
tm_ok `=`rc' == 0 & `h' == 1' "33 keepbound, the pair's covariance fixed at .05: runs and posts e(MI)"
mata: st_local("s", tn_shared())
tm_ok `="`s'" == "1|cov(e.y1,e.y7)"' "33 keepbound: the line once, naming the pair (got [`s'])"
* hand-posted: one pair with a .b row, one with an .r row, one with no row
capture program drop tn_post2
program tn_post2, eclass
    tempname M Z
    matrix `M' = (1, 1, 2, 9, .0027, .3, .3 \ 10, 2, 1, .b, .b, .2, .4 \ 10, 3, 1, .r, .r, .r, .r \ 10, 4, 1, 5, .03, .1, .2)
    matrix colnames `M' = class row col mi p epc sepc
    matrix rownames `M' = y1:F2 /cov(e.y1,e.y2) /cov(e.y1,e.y3) /cov(e.y1,e.y4)
    matrix `Z' = (., ., ., 1 \ ., ., 1, 1 \ ., 1, ., . \ 1, 1, ., .)
    matrix rownames `Z' = y1 y2 y3 y4
    matrix colnames `Z' = y1 y2 y3 y4
    ereturn clear
    ereturn scalar df_T3 = 5
    ereturn matrix MI = `M'
    ereturn matrix Nresid = `Z'
end
tn_post2
tm_run mata: dwlsmv_m11_mitab(., 80)
mata: st_local("s", tn_shared())
tm_ok `="`s'" == "1|cov(e.y1,e.y3);cov(e.y3,e.y4)"' "33 mixed: the pairs without a .b row, in order (got [`s'])"
mata: st_local("nl", strofreal(max(strlen(cat(st_global("TM_LG"))))))
tm_ok `=`nl' <= 80' "33 mixed: no line is wider than 80 (`nl')"

* ======================================================================================================
* 34: 32-character names, indicators and factors, in every class (owner, 2026-12-03; after the 16.1 milestone, whose probe
* only set such names on a matrix). The fit is E0's with y1, y2, F1 and F2 renamed, so e(MI)'s rows must be E0's rows
* renamed, with the same values and codes; then the same after estimates store / restore.
* ======================================================================================================
display as text _n "test_mi_post: 34. 32-character names through e(MI)"
quietly import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(F1*F2@0) metric(unitvariance) mindices
mata: TM_n0 = tm_names()
mata: TM_m0 = st_matrix("e(MI)")
local a32 = "a" + 31 * "x"
local b32 = "b" + 31 * "x"
local f32 = "F" + 31 * "x"
local g32 = "G" + 31 * "x"
quietly rename (y1 y2) (`a32' `b32')
tm_run dwlsmv (`f32' -> `a32' `b32' y3) (`g32' -> y4 y5 y6), cov(`f32'*`g32'@0) metric(unitvariance) mindices
local rc = r(rc)
tm_has
local h = r(has)
tm_ok `=`rc' == 0 & `h' == 1' "34 the fit with 32-character names runs and posts e(MI) (rc `rc')"
if `rc' == 0 & `h' == 1 {
    mata: TM_nw = subinstr(subinstr(subinstr(subinstr(TM_n0, "y1", "`a32'"), "y2", "`b32'"), "F1", "`f32'"), "F2", "`g32'")
    mata: st_local("cl", invtokens(strofreal(tm_classes() :> 0)))
    tm_ok `="`cl'" == "1 1 1 1"' "34 PREMISE: every class has a row (got [`cl'])"
    mata: st_local("nl", strofreal(sum(strlen(TM_nw) :== strlen("/cov(e.,e.)") + 64)))
    tm_ok `=`nl' == 1' "34 PREMISE: one expected name has two 32-character variables (got `nl')"
    mata: st_local("k", strofreal(rows(tm_names()) == rows(TM_nw) ? sum(tm_names() :!= TM_nw) : .))
    tm_ok `=`k' == 0' "34 the row names are E0's with the names replaced, none cut (`k' differ)"
    mata: st_local("k", strofreal(rows(st_matrix("e(MI)")) == rows(TM_m0) ? sum(st_matrix("e(MI)") :!= TM_m0) : .))
    tm_ok `=`k' == 0' "34 values and missing codes equal the short-name fit's, bit for bit (`k' differ)"
    estimates store tm_s34
    ereturn clear
    quietly estimates restore tm_s34
    tm_has
    local h = r(has)
    tm_ok `=`h' == 1' "34 estimates restore brings e(MI) back"
    mata: st_local("k", strofreal(rows(tm_names()) == rows(TM_nw) ? sum(tm_names() :!= TM_nw) : .))
    tm_ok `=`k' == 0' "34 the row names after estimates restore (`k' differ)"
    mata: st_local("k", strofreal(rows(st_matrix("e(MI)")) == rows(TM_m0) ? sum(st_matrix("e(MI)") :!= TM_m0) : .))
    tm_ok `=`k' == 0' "34 values and codes after estimates restore (`k' differ)"
    estimates drop tm_s34
}

mata: st_local("n", strofreal(tm_fin()))
global TM_NF = $TM_NF + `n'
mata: st_local("nchk", strofreal(TM_nchk))

adopath - "`here'/src/ado"
adopath - "`here'/build"
if $TM_NF > 0 {
    display as error "test_mi_post: $TM_NF failure(s)"
    exit 9
}
display as result "test_mi_post: pass -- e(MI) values, names, replay, refusals, df 0 and 1, repaired pair, keepbound, e() behavior; `nchk' Mata checks"
exit 0
