*! Drafted 2026-12-10 by a read-only agent (release C, session 20, unit C8, Gate H) from the main session's brief.
*! Executed by the main session under StataMP 18, 2026-12-10, after gen_esem_std_lavaan.R: every check of A-F
*! passed on the first run, unchanged. That run showed F was too weak: F.1/F.3 passed while the efa() display
*! printed the raw rotated tables. F.5/F.6 were added and production fixed (_dwlsmv_efastd); the second run then
*! showed the block loadings under "Covariates", so F.5 asserts the sections and F.7 a pure block, and
*! dwlsmv_m11_ctab takes e(efa)'s factors. Third run: all pass. After the read-only review (same day) G (marker
*! metric on the outside factor, s_G != 1, against the unit-variance fit; points 1e-6, SEs 1e-5 relative, chosen
*! before measuring as D's) and F.8 (the estimation path with thresholds and level(90)) were added; both pass.
*! Before the PR (owner's items, same day): F.9 pins the SE/CI convention (standardized always shows SEs and
*! intervals; se and ci change nothing) and F.10 the refusal without e(V) through estimation and replay on data that
*! reach it naturally (kills C8-M13). Not covered: a converged fit with e(rot_nose) through the estimation path
*! (no data known to reach it; the shared _dwlsmv_efastd branch is F.6's, on replay).
*!
*! Release C, unit C8: standardized with efa() (Gate H; derivation @sec-esem-std ESS1-ESS4). The production routine is
*! dwlsmv_m11_std(), which reads e(b), e(V), e(indicators), e(efa) and posts the standardized values g(theta), the
*! delta-method covariance J_g e(V) J_g' and one /var(e.y) Theta row per indicator. This test assumes the ado-level
*! refusal of standardized with efa() has been removed: dwlsmv ..., efa(...) standardized and the replay
*! dwlsmv, standardized run (check F). The covariate and non-converged refusals are other tests' (not tested here).
*!
*! Route: Mata helpers inside this file call dwlsmv_m11_std() on the posted e() of a fit made by dwlsmv itself
*! (quietly, metric(unitvariance), as test_esem_post.do), so every check is on the shipped fit and the shipped routine.
*! Rows are matched to the fixtures by NAME (equation, name of the stripe), never by position (a project rule: the derivation's
*! coordinates are column-major, e(b)'s are row-major).
*!
*! Fixtures (written by gen_esem_std_lavaan.R, lavaan 0.7-3, the six C4 cases): fixtures/expected/lavaan_esem_std.csv
*! (case, quantity, label, value; quantities est_std and se_std) and lavaan_esem_std_vcov.csv (case, row, col, value; the
*! covariance of the same rows, lower triangle). Labels follow lavaan_esem.csv's convention (F1=~y1, G~F1, F2~~F1,
*! y1|t1) plus variances (F1~~F1, G~~G) and Theta rows (y1~~y1).
*!
*! TOLERANCES, fixed by the main session before any run (2026-12-10); items marked (chosen in drafting) are the drafting
*! agent's, open to the main session's veto before the first run:
*!   B points vs lavaan est.std   1e-5 abs + 1e-4 rel, |a - b| / (1e-5 + 1e-4 |b|) <= 1. This is the tier of the raw-point
*!                                comparison against lavaan_esem.csv in tests/unit/test_esem_rotate.do (header line 39,
*!                                "est rows against lavaan 1e-5 abs + 1e-4 rel (spec 7.2's theta-hat tier)"; applied in
*!                                tr_cmpnb at line 414 and in the case loop at line 598), and of test_standardized.do
*!                                check 1.
*!   B V_std vs lavaan vcov.std.all   |a - b| <= 1e-8 + 1e-5 sqrt(V_L,ii V_L,jj) per element (spec 7.2 SE row;
*!                                test_esem_se.do check B's form). Rows without a counterpart are COUNTED and PRINTED, not
*!                                asserted (see the structural assertions under "chosen in drafting").
*!   C block rows (ESS3(c))       exact (==): standardized block loadings and /cov(Fi,Fj) between block factors equal e(b);
*!                                the principal sub-matrix of V_std on those entries equals the same sub-matrix of
*!                                (e(V) + e(V)')/2 (the routine symmetrizes, as test_esem_se.do check C does).
*!   D sign and order (Gate H qualification 3), case i refit with the block items listed in a permuted order, with one
*!                                block item (y2) and one outside item (y8) reverse-coded, and with both:
*!                                points 1e-6 absolute, SEs 1e-5 relative (chosen before measuring; a SE of exactly 0 in the
*!                                base must be exactly 0 in the refit).
*!   E pure block                 block rows exact as in C; each Theta row equals 1 - Lambda_j Phi Lambda_j' from
*!                                e(Lambda_b1), e(Phi_b1) to 1e-12 absolute.
*!   F command level              rc 0 for dwlsmv ..., efa(F1 F2) metric(unitvariance) standardized and for the replay
*!                                dwlsmv, standardized; e(V)'s row and column stripes equal e(b)'s (ESS1(a)'s interface fact,
*!                                Gate H qualification 2).
*!   Chosen in drafting (not fixed by the main session):
*!     - structural assertions on the B comparison: every row of dwlsmv's std table (e(b)'s q columns plus nI Theta rows) is
*!       matched by exactly one est_std fixture row; a fixture row without a dwlsmv row is allowed only if it is a factor variance
*!       X~~X with no /var() column in e(b) (a block factor's psi_ff = 1 is not posted; an exogenous outside factor's unit
*!       variance is fixed and not posted); any other unmatched row is a failure. Without these a mapping that matched nothing would pass.
*!     - the SE column of the fixture (se_std) and zero-SE patterns are PRINTED against sqrt(diag V_std), not asserted (the
*!       diagonal of V_std is already asserted at the V tolerance); covariances in D are PRINTED on the correlation scale.
*!     - D's alignment of the refit's block factors to the base fit's is the exhaustive search over m! x 2^m signed
*!       permutations, minimizing max|Lambda_base - sign * Lambda_refit| (rows of reversed items sign-adjusted). It is
*!       chosen FROM AGREEMENT, unlike gen_esem_lavaan.R's rule-based alignment, deliberately: the release's own canonical
*!       sign-and-order rule must not align the output it is tested on. The alignment sees only the block loadings,
*!       never SEs or covariances, so it cannot absorb an error in V_std; the best and second-best distances are printed.
*!       A wrong alignment fails the 1e-6 point comparison. The identity alignment is not assumed.
*!     - reverse coding is y -> min + max - y per variable, from the data (the data are coded 0..K-1; the brief's K + 1 - y
*!       assumes codes 1..K); the number of thresholds is read from the posted stripe.
*!     - D non-vacuity: a refit with reversed items must contain at least one compared loading and one compared threshold whose
*!       sign flipped and whose base value has |value| > 0.05.
*!     - E0 (printed): e(Lambda_b1) against the block loadings of e(b).
*!
*! Builds build/ldwlsmv.mlib from src/mata first and runs against the library and src/ado, as a user would; both adopath
*! entries are removed at the end. Exit 8 if dwlsmv_m11_std() is not in the library. A missing fixture is a failure (exit 9),
*! not a skip: run gen_esem_std_lavaan.R first.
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
capture mata: mata which dwlsmv_m11_std()
if _rc {
    display as text "test_esem_standardized: dwlsmv_m11_std() is not in the library; skipped"
    adopath - "`here'/src/ado"
    adopath - "`here'/build"
    exit 8
}
local nfail 0
* ---- the fixtures, as text, converted with strtoreal() (a project rule), comma delimited -------------------------------
capture confirm file "fixtures/expected/lavaan_esem_std.csv"
local rc1 = _rc
capture confirm file "fixtures/expected/lavaan_esem_std_vcov.csv"
local rc2 = _rc
if `rc1' | `rc2' {
    display as error "test_esem_standardized: fixtures/expected/lavaan_esem_std.csv or lavaan_esem_std_vcov.csv is missing"
    display as error "  run fixtures/generate/gen_esem_std_lavaan.R first"
    adopath - "`here'/src/ado"
    adopath - "`here'/build"
    exit 9
}
import delimited using "fixtures/expected/lavaan_esem_std.csv", clear varnames(1) delimiters(",") stringcols(_all)
mata: ES_C = st_sdata(., "case")
mata: ES_Q = st_sdata(., "quantity")
mata: ES_L = st_sdata(., "label")
mata: ES_V = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/lavaan_esem_std_vcov.csv", clear varnames(1) delimiters(",") stringcols(_all)
mata: ES_ZC = st_sdata(., "case")
mata: ES_ZR = st_sdata(., "row")
mata: ES_ZK = st_sdata(., "col")
mata: ES_ZV = strtoreal(st_sdata(., "value"))
mata: printf("{txt}fixture rows read: %f points, %f vcov entries\n", rows(ES_C), rows(ES_ZC))
mata:
// ---- small helpers -------------------------------------------------------------------------------
// returns 0 when cond holds, 1 when it fails (the number of failures)
real scalar es_ok(string scalar lbl, real scalar cond)
{
    if (cond) {
        printf("{txt}  %s: ok\n", lbl)
        return(0)
    }
    printf("{err}  %s: FAILED\n", lbl)
    return(1)
}
real scalar es_samestr(string matrix x, string matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    if (rows(x) == 0 | cols(x) == 0) {
        return(1)
    }
    return(all(x :== y))
}
// equal, missing equal to missing, same shape
real scalar es_same(real matrix x, real matrix y)
{
    if (rows(x) != rows(y) | cols(x) != cols(y)) {
        return(0)
    }
    if (rows(x) == 0 | cols(x) == 0) {
        return(1)
    }
    return(all((x :== y) :| ((x :>= .) :& (y :>= .))))
}
// the first index of x in a string column, 0 if none
real scalar es_pos(string colvector v, string scalar x)
{
    real colvector k
    k = selectindex(v :== x)
    if (rows(k) == 0) {
        return(0)
    }
    return(k[1])
}
// the first index of x in a string row, 0 if none
real scalar es_posr(string rowvector v, string scalar x)
{
    real rowvector k
    if (cols(v) == 0) {
        return(0)
    }
    k = selectindex(v :== x)
    if (cols(k) == 0) {
        return(0)
    }
    return(k[1])
}
// the row of a stripe with the given (equation, name), 0 if none or more than one
real scalar es_col(string matrix stp, string scalar eq, string scalar nm)
{
    real colvector k
    k = selectindex((stp[., 1] :== eq) :& (stp[., 2] :== nm))
    if (rows(k) != 1) {
        return(0)
    }
    return(k)
}
// the number of threshold rows of one item in a stripe
real scalar es_nct(string matrix stp, string scalar item)
{
    return(sum(stp[., 1] :== ("/" + item)))
}
// the factors, block first, then every other factor named in a loading or path row of e(b)
string rowvector es_factors(string rowvector blk, string rowvector ind, string matrix stp)
{
    string rowvector fac
    real scalar i
    fac = blk
    for (i = 1; i <= rows(stp); i++) {
        if (substr(stp[i, 1], 1, 1) != "/") {
            if (!anyof(ind, stp[i, 1])) {
                if (!anyof(fac, stp[i, 1])) {
                    fac = fac, stp[i, 1]
                }
            }
            if (!anyof(fac, stp[i, 2])) {
                fac = fac, stp[i, 2]
            }
        }
    }
    return(fac)
}
// lavaan's label -> (equation, name) of dwlsmv's e(b) stripe: F1=~y1 -> (y1, F1); G~F1 -> (G, F1); y1|t2 -> (/y1, cut2);
// F2~~F1 -> (/, cov(F1,F2)) with the factors in fac's order; y5~~y2 -> (/, cov(e.y2,e.y5)) with the items in the indicator
// order; y1~~y1 -> (/, var(e.y1)); G~~G -> (/, var(e.G)) if that column exists, else (/, var(G)) (which may not exist).
string rowvector es_lab2name(string scalar lab, string rowvector ind, string rowvector fac, string matrix stp)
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
        if (a == z) {
            if (anyof(ind, a)) {
                return(("/", "var(e." + a + ")"))
            }
            if (es_col(stp, "/", "var(e." + a + ")") > 0) {
                return(("/", "var(e." + a + ")"))
            }
            return(("/", "var(" + a + ")"))
        }
        if (anyof(ind, a)) {
            if (es_posr(ind, a) < es_posr(ind, z)) {
                u = a
                v = z
            }
            else {
                u = z
                v = a
            }
            return(("/", "cov(e." + u + ",e." + v + ")"))
        }
        if (es_posr(fac, a) < es_posr(fac, z)) {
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
// is the label a variance X~~X of a factor (not an indicator)?
real scalar es_isfacvar(string scalar lab, string rowvector ind)
{
    string scalar a, z
    real scalar c
    c = strpos(lab, "~~")
    if (c == 0) {
        return(0)
    }
    a = substr(lab, 1, c - 1)
    z = substr(lab, c + 2, .)
    if (a != z) {
        return(0)
    }
    return(!anyof(ind, a))
}
// all permutations of 1..n, one per row
real matrix es_perms(real scalar n)
{
    real matrix P, S, R
    real scalar i
    if (n == 1) {
        return(1)
    }
    P = J(0, n, .)
    S = es_perms(n - 1)
    for (i = 1; i <= n; i++) {
        R = J(rows(S), n, .)
        if (i > 1) {
            R[., (1..(i - 1))] = S[., (1..(i - 1))]
        }
        R[., i] = J(rows(S), 1, n)
        if (i < n) {
            R[., ((i + 1)..n)] = S[., (i..(n - 1))]
        }
        P = P \ R
    }
    return(P)
}
// ---- B: the points against est_std (tier 1e-5 abs + 1e-4 rel), and the structural assertions ----------------------
real scalar es_pts(string scalar c, real rowvector g, real matrix V, string matrix stp, string rowvector ind,
                   string rowvector fac)
{
    external string colvector ES_C, ES_Q, ES_L
    external real colvector ES_V
    real colvector sel, used, sels
    string rowvector nmv
    real scalar t, k, nf, bad, nun, worst, r, y, a, se, relse, nz, nzbad
    string scalar lab
    nf = 0
    sel = selectindex((ES_C :== c) :& (ES_Q :== "est_std"))
    if (rows(sel) == 0) {
        return(es_ok(c + " B: the fixture has est_std rows for this case", 0))
    }
    used  = J(cols(g), 1, 0)
    bad   = 0
    nun   = 0
    worst = 0
    for (t = 1; t <= rows(sel); t++) {
        lab = ES_L[sel[t]]
        nmv = es_lab2name(lab, ind, fac, stp)
        k   = es_col(stp, nmv[1], nmv[2])
        if (k == 0) {
            if (es_isfacvar(lab, ind)) {
                nun++
            }
            else {
                printf("{err}    %s: lavaan row %s has no dwlsmv row (looked for %s : %s)\n", c, lab, nmv[1], nmv[2])
                bad++
            }
            continue
        }
        used[k] = used[k] + 1
        y = ES_V[sel[t]]
        if (missing(g[k]) | missing(y)) {
            printf("{err}    %s: %s is missing (dwlsmv %g, lavaan %g)\n", c, lab, g[k], y)
            bad++
            continue
        }
        r = abs(g[k] - y) / (1e-5 + 1e-4 * abs(y))
        if (r > worst) {
            worst = r
        }
        if (r > 1) {
            printf("{err}    %s: %s dwlsmv %g, lavaan %g (ratio %9.2e)\n", c, lab, g[k], y, r)
            bad++
        }
    }
    printf("{txt}  %s B: %f est_std rows, %f without a dwlsmv row (factor variances with no /var() column), worst ratio %9.2e of the tier\n",
           c, rows(sel), nun, worst)
    nf = nf + es_ok(c + " B: every est_std row within 1e-5 abs + 1e-4 rel, none missing, none unmapped", bad == 0)
    nf = nf + es_ok(c + " B: every row of the dwlsmv std table matched by exactly one est_std row", all(used :== 1))
    // printed, not asserted: the SE column against sqrt(diag V_std), and the zero-SE pattern
    sels  = selectindex((ES_C :== c) :& (ES_Q :== "se_std"))
    relse = 0
    nz    = 0
    nzbad = 0
    for (t = 1; t <= rows(sels); t++) {
        lab = ES_L[sels[t]]
        nmv = es_lab2name(lab, ind, fac, stp)
        k   = es_col(stp, nmv[1], nmv[2])
        if (k == 0) {
            continue
        }
        a  = ES_V[sels[t]]
        se = sqrt(V[k, k])
        if (a == 0) {
            nz++
            if (V[k, k] != 0) {
                nzbad++
            }
        }
        else {
            if (abs(se - a) / a > relse) {
                relse = abs(se - a) / a
            }
        }
    }
    printf("{txt}  %s B (printed, not asserted): se_std vs sqrt(diag V_std) worst relative gap %9.2e; %f rows with lavaan se 0, of which %f not exactly 0 here\n",
           c, relse, nz, nzbad)
    return(nf)
}
// ---- B: V_std against the lavaan covariance, element by element ---------------------------------------------------
real scalar es_vcmp(string scalar c, real matrix V, string matrix stp, string rowvector ind, string rowvector fac)
{
    external string colvector ES_ZC, ES_ZR, ES_ZK
    external real colvector ES_ZV
    real colvector sel, dsel, idx
    string colvector lab
    real matrix VL
    string rowvector nmv
    real scalar n, t, i, j, nf, bad, nmat, nunm, worst, d, tol, r, si, sj
    sel  = selectindex(ES_ZC :== c)
    dsel = selectindex((ES_ZC :== c) :& (ES_ZR :== ES_ZK))
    if (rows(dsel) == 0) {
        return(es_ok(c + " B: the vcov fixture has diagonal rows for this case", 0))
    }
    n   = rows(dsel)
    lab = ES_ZR[dsel]
    VL  = J(n, n, .)
    for (t = 1; t <= rows(sel); t++) {
        i = es_pos(lab, ES_ZR[sel[t]])
        j = es_pos(lab, ES_ZK[sel[t]])
        if (i > 0 & j > 0) {
            VL[i, j] = ES_ZV[sel[t]]
            VL[j, i] = ES_ZV[sel[t]]
        }
    }
    nf = 0
    nf = nf + es_ok(c + " B: the vcov fixture is a complete lower triangle of " + strofreal(n) + " labels, no missing",
                    rows(sel) == n * (n + 1) / 2 & missing(VL) == 0)
    idx = J(n, 1, 0)
    for (i = 1; i <= n; i++) {
        nmv = es_lab2name(lab[i], ind, fac, stp)
        idx[i] = es_col(stp, nmv[1], nmv[2])
    }
    nmat  = 0
    nunm  = 0
    bad   = 0
    worst = 0
    for (i = 1; i <= n; i++) {
        for (j = 1; j <= i; j++) {
            if (idx[i] == 0 | idx[j] == 0) {
                nunm++
                continue
            }
            d = V[idx[i], idx[j]]
            if (missing(d) | missing(VL[i, j])) {
                bad++
                printf("{err}    %s: V_std[%s, %s] is missing (dwlsmv %g, lavaan %g)\n", c, lab[i], lab[j], d, VL[i, j])
                continue
            }
            si  = (VL[i, i] > 0 ? VL[i, i] : 0)
            sj  = (VL[j, j] > 0 ? VL[j, j] : 0)
            tol = 1e-8 + 1e-5 * sqrt(si * sj)
            r   = abs(d - VL[i, j]) / tol
            nmat++
            if (r > worst) {
                worst = r
            }
            if (r > 1) {
                bad++
                printf("{err}    %s: V_std[%s, %s] dwlsmv %g, lavaan %g (ratio %9.2e)\n", c, lab[i], lab[j], d, VL[i, j], r)
            }
        }
    }
    printf("{txt}  %s B: V_std elements compared %f, without a dwlsmv row (counted, not asserted) %f, worst ratio %9.2e of the tier\n",
           c, nmat, nunm, worst)
    nf = nf + es_ok(c + " B: every compared V_std element within 1e-8 + 1e-5 sqrt(V_L,ii V_L,jj)", bad == 0 & nmat > 0)
    return(nf)
}
// ---- C: the block rows are exact (ESS3(c)) ------------------------------------------------------------------------
// g, V: the standardized values and covariance; eb, eV, estp: e(b), e(V) and its stripe (the first q rows of g and V
// are e(b)'s columns, by assertion in the caller)
real scalar es_blockexact(string scalar c, real rowvector g, real matrix V, real rowvector eb, real matrix eV,
                          string matrix estp, string rowvector ind, string rowvector blk)
{
    real rowvector S
    real matrix Vsym
    real scalar i, q, nf, p
    string scalar nm, inner, a, z
    nf = 0
    q  = cols(eb)
    S  = J(1, 0, .)
    for (i = 1; i <= q; i++) {
        if (anyof(ind, estp[i, 1])) {
            if (anyof(blk, estp[i, 2])) {
                S = S, i
            }
        }
        else if (estp[i, 1] == "/") {
            nm = estp[i, 2]
            if (substr(nm, 1, 4) == "cov(" & substr(nm, 1, 6) != "cov(e.") {
                inner = substr(nm, 5, strlen(nm) - 5)
                p     = strpos(inner, ",")
                if (p > 0) {
                    a = substr(inner, 1, p - 1)
                    z = substr(inner, p + 1, .)
                    if (anyof(blk, a) & anyof(blk, z)) {
                        S = S, i
                    }
                }
            }
        }
    }
    nf = nf + es_ok(c + " C: the block set (block loadings and block-block covariances) is not empty (" + strofreal(cols(S)) + " rows)",
                    cols(S) > 0)
    if (cols(S) == 0) {
        return(nf)
    }
    Vsym = (eV + eV') / 2
    nf = nf + es_ok(c + " C: standardized block loadings and block correlations equal e(b) exactly", es_same(g[S], eb[S]))
    nf = nf + es_ok(c + " C: their principal sub-matrix of V_std equals that of (e(V) + e(V)')/2 exactly",
                    es_same(V[S, S], Vsym[S, S]))
    printf("{txt}  %s C (printed): max |e(V) - e(V)'| on those rows %9.2e\n", c, max(abs(eV[S, S] - eV[S, S]')))
    return(nf)
}
// ---- one C4 case: the std matrices from the posted e(), then checks B and C ---------------------------------------------
real scalar es_runcase(string scalar c, string scalar blkl)
{
    string rowvector ind, blk, fac
    string matrix stp, estp
    real rowvector g, eb
    real matrix V, eV
    real scalar nf, q, nI
    dwlsmv_m11_std("es_bs", "es_Vs", "es_Cs")
    g    = st_matrix("es_bs")
    V    = st_matrix("es_Vs")
    stp  = st_matrixcolstripe("es_bs")
    eb   = st_matrix("e(b)")
    eV   = st_matrix("e(V)")
    estp = st_matrixcolstripe("e(b)")
    ind  = tokens(st_global("e(indicators)"))
    blk  = tokens(blkl)
    q    = cols(eb)
    nI   = cols(ind)
    nf   = 0
    nf = nf + es_ok(c + " A: the std matrices have q + nI columns and V is square of that size",
                    cols(g) == q + nI & rows(V) == q + nI & cols(V) == q + nI & rows(stp) == q + nI)
    if (nf > 0) {
        return(nf)
    }
    nf = nf + es_ok(c + " A: the first q rows of the std stripe are e(b) stripe", es_samestr(stp[|1, 1 \ q, 2|], estp))
    nf = nf + es_ok(c + " A: no missing value in the standardized values or the covariance", missing(g) == 0 & missing(V) == 0)
    fac = es_factors(blk, ind, estp)
    nf = nf + es_pts(c, g, V, stp, ind, fac)
    nf = nf + es_vcmp(c, V, stp, ind, fac)
    nf = nf + es_blockexact(c, g, V, eb, eV, estp, ind, blk)
    return(nf)
}
// ---- E: a pure block ---------------------------------------------------------------------------------------------------
real scalar es_runpure(string scalar blkl)
{
    string rowvector ind, blk, items
    string matrix stp, estp
    real rowvector g, eb
    real matrix V, eV, L, Phi
    real scalar nf, q, nI, j, k, f, th, d, worst, e0
    dwlsmv_m11_std("es_bs", "es_Vs", "es_Cs")
    g     = st_matrix("es_bs")
    V     = st_matrix("es_Vs")
    stp   = st_matrixcolstripe("es_bs")
    eb    = st_matrix("e(b)")
    eV    = st_matrix("e(V)")
    estp  = st_matrixcolstripe("e(b)")
    ind   = tokens(st_global("e(indicators)"))
    items = tokens(st_global("e(efa_items_b1)"))
    blk   = tokens(blkl)
    L     = st_matrix("e(Lambda_b1)")
    Phi   = st_matrix("e(Phi_b1)")
    q     = cols(eb)
    nI    = cols(ind)
    nf    = 0
    nf = nf + es_ok("pure E: the std matrices have q + nI columns, V square, e(Lambda_b1) is items x factors, e(Phi_b1) is factors x factors",
                    cols(g) == q + nI & rows(V) == q + nI & cols(V) == q + nI & rows(L) == cols(items) & cols(L) == cols(blk)
                    & rows(Phi) == cols(blk) & cols(Phi) == cols(blk) & cols(items) == nI)
    if (nf > 0) {
        return(nf)
    }
    nf = nf + es_ok("pure E: the first q rows of the std stripe are e(b) stripe", es_samestr(stp[|1, 1 \ q, 2|], estp))
    nf = nf + es_blockexact("pure", g, V, eb, eV, estp, ind, blk)
    worst = 0
    e0    = 0
    for (j = 1; j <= cols(items); j++) {
        k = es_col(stp, "/", "var(e." + items[j] + ")")
        if (k == 0) {
            nf = nf + es_ok("pure E: Theta row of " + items[j] + " exists", 0)
            continue
        }
        th = 1 - L[j, .] * Phi * L[j, .]'
        d  = abs(g[k] - th)
        if (d > worst) {
            worst = d
        }
        for (f = 1; f <= cols(blk); f++) {
            k = es_col(estp, items[j], blk[f])
            if (k > 0) {
                if (abs(eb[k] - L[j, f]) > e0) {
                    e0 = abs(eb[k] - L[j, f])
                }
            }
        }
    }
    printf("{txt}  pure E0 (printed): max |e(b) block loading - e(Lambda_b1)| %9.2e\n", e0)
    nf = nf + es_ok("pure E: every Theta row equals 1 - Lambda_j Phi Lambda_j' within 1e-12 (worst " + strofreal(worst, "%9.2e") + ")",
                    worst <= 1e-12)
    return(nf)
}
// ---- D: the row of a refit that corresponds to a row of the base --------------------------------------------------------
// base factor kf <-> refit factor prm[kf], base = s[kf] * refit (for a reversed item the row sign is also -1);
// a threshold cut k of a reversed item with nct + 1 categories is cut (nct + 1 - k) of the refit with the sign -1.
// eq2 is "" when the row has no counterpart in the model class this test covers.
void es_mapname(string scalar eq, string scalar nm, string rowvector ind, string rowvector blk, string rowvector rev,
                real rowvector prm, real rowvector s, string matrix stp0,
                string scalar eq2, string scalar nm2, real scalar sgn)
{
    real scalar kk, ka, kb, kf, lo, hi, c
    string scalar a, z, inner, item
    eq2 = ""
    nm2 = ""
    sgn = 1
    if (eq != "/" & substr(eq, 1, 1) == "/") {
        item = substr(eq, 2, .)
        eq2  = eq
        if (es_posr(rev, item) > 0) {
            kk  = strtoreal(substr(nm, 4, .))
            nm2 = "cut" + strofreal(es_nct(stp0, item) + 1 - kk)
            sgn = -1
        }
        else {
            nm2 = nm
        }
        return
    }
    if (eq == "/") {
        if (substr(nm, 1, 4) == "var(") {
            eq2 = eq
            nm2 = nm
            return
        }
        if (substr(nm, 1, 6) == "cov(e.") {
            return
        }
        if (substr(nm, 1, 4) == "cov(") {
            inner = substr(nm, 5, strlen(nm) - 5)
            c     = strpos(inner, ",")
            if (c == 0) {
                return
            }
            a  = substr(inner, 1, c - 1)
            z  = substr(inner, c + 1, .)
            ka = es_posr(blk, a)
            kb = es_posr(blk, z)
            if (ka == 0 | kb == 0) {
                return
            }
            lo = prm[ka]
            hi = prm[kb]
            if (lo > hi) {
                c  = lo
                lo = hi
                hi = c
            }
            eq2 = "/"
            nm2 = "cov(" + blk[lo] + "," + blk[hi] + ")"
            sgn = s[ka] * s[kb]
        }
        return
    }
    if (anyof(ind, eq)) {
        eq2 = eq
        kf  = es_posr(blk, nm)
        if (kf > 0) {
            nm2 = blk[prm[kf]]
            sgn = s[kf]
        }
        else {
            nm2 = nm
        }
        if (es_posr(rev, eq) > 0) {
            sgn = -sgn
        }
        return
    }
    if (anyof(blk, eq)) {
        return
    }
    eq2 = eq
    kf  = es_posr(blk, nm)
    if (kf > 0) {
        nm2 = blk[prm[kf]]
        sgn = s[kf]
    }
    else {
        nm2 = nm
    }
}
// ---- D: a refit (permuted item order and/or reverse-coded items) against the base fit, both from dwlsmv_m11_std --------
// bn0/Vn0 the base's Stata matrices, bn1/Vn1 the refit's. The refit's block factors are aligned to the base's by the
// exhaustive search described in the header.
real scalar es_cmpvar(string scalar tag, string scalar bn0, string scalar Vn0, string scalar bn1, string scalar Vn1,
                      string scalar blkl, string scalar revl)
{
    real rowvector g0, g1, prm, s, bprm, bs, idx, sgv
    real matrix V0, V1, LB, LV, pm
    string matrix stp0, stp1
    string rowvector ind, blk, rev, items
    string scalar eq2, nm2, item
    real scalar nf, m, n0, ip, ib, k, f, j, sg, d, dbest, dsec, unm, bad, worst, wse, r, x, y, se0, se1, nflip, nthr, ndup
    real scalar cvmax, cvbad, sc, a, bb, ncols, row, v0, v1
    nf   = 0
    g0   = st_matrix(bn0)
    V0   = st_matrix(Vn0)
    stp0 = st_matrixcolstripe(bn0)
    g1   = st_matrix(bn1)
    V1   = st_matrix(Vn1)
    stp1 = st_matrixcolstripe(bn1)
    ind  = tokens(st_global("e(indicators)"))
    blk  = tokens(blkl)
    rev  = tokens(revl)
    m    = cols(blk)
    n0   = cols(g0)
    nf = nf + es_ok(tag + " D: the base and the refit post the same number of rows", cols(g1) == n0 & rows(stp1) == n0)
    if (nf > 0) {
        return(nf)
    }
    // the block items and their loadings (the base's stripe order), the refit's rows sign-adjusted for reversed items
    items = J(1, 0, "")
    for (k = 1; k <= n0; k++) {
        if (anyof(ind, stp0[k, 1])) {
            if (stp0[k, 2] == blk[1]) {
                items = items, stp0[k, 1]
            }
        }
    }
    LB = J(cols(items), m, .)
    LV = J(cols(items), m, .)
    for (j = 1; j <= cols(items); j++) {
        for (f = 1; f <= m; f++) {
            k = es_col(stp0, items[j], blk[f])
            if (k > 0) {
                LB[j, f] = g0[k]
            }
            k = es_col(stp1, items[j], blk[f])
            if (k > 0) {
                LV[j, f] = g1[k] * (es_posr(rev, items[j]) > 0 ? -1 : 1)
            }
        }
    }
    nf = nf + es_ok(tag + " D: every block item has a loading on every block factor in both fits", missing(LB) == 0 & missing(LV) == 0)
    if (nf > 0) {
        return(nf)
    }
    pm    = es_perms(m)
    dbest = 1e300
    dsec  = 1e300
    bprm  = (1..m)
    bs    = J(1, m, 1)
    for (ip = 1; ip <= rows(pm); ip++) {
        for (ib = 0; ib < 2^m; ib++) {
            s = J(1, m, 1)
            for (k = 1; k <= m; k++) {
                s[k] = 1 - 2 * mod(floor(ib / 2^(k - 1)), 2)
            }
            d = 0
            for (k = 1; k <= m; k++) {
                x = max(abs(LB[., k] :- s[k] :* LV[., pm[ip, k]]))
                if (x > d) {
                    d = x
                }
            }
            if (d < dbest) {
                dsec  = dbest
                dbest = d
                bprm  = pm[ip, .]
                bs    = s
            }
            else if (d < dsec) {
                dsec = d
            }
        }
    }
    prm = bprm
    s   = bs
    printf("{txt}  %s D: alignment (from agreement, block loadings only): refit factor for base F1.. = %s, signs = %s; max|dLambda| best %9.2e, second %9.2e\n",
           tag, invtokens(strofreal(prm)), invtokens(strofreal(s)), dbest, dsec)
    // row correspondence
    idx = J(1, n0, 0)
    sgv = J(1, n0, 1)
    unm = 0
    for (k = 1; k <= n0; k++) {
        es_mapname(stp0[k, 1], stp0[k, 2], ind, blk, rev, prm, s, stp0, eq2, nm2, sg)
        if (eq2 == "") {
            printf("{err}    %s: base row %s : %s has no counterpart rule\n", tag, stp0[k, 1], stp0[k, 2])
            unm++
            continue
        }
        row = es_col(stp1, eq2, nm2)
        if (row == 0) {
            printf("{err}    %s: base row %s : %s has no row %s : %s in the refit\n", tag, stp0[k, 1], stp0[k, 2], eq2, nm2)
            unm++
            continue
        }
        idx[k] = row
        sgv[k] = sg
    }
    ndup = 0
    if (unm == 0) {
        ndup = n0 - rows(uniqrows(idx'))
    }
    nf = nf + es_ok(tag + " D: every base row has exactly one counterpart in the refit (a bijection)", unm == 0 & ndup == 0)
    if (nf > 0) {
        return(nf)
    }
    // points 1e-6 absolute, SEs 1e-5 relative; non-vacuity of the reversal
    bad    = 0
    worst  = 0
    wse    = 0
    nflip  = 0
    nthr   = 0
    for (k = 1; k <= n0; k++) {
        x = g0[k]
        y = sgv[k] * g1[idx[k]]
        if (missing(x) | missing(y)) {
            printf("{err}    %s: row %s : %s is missing (base %g, refit %g)\n", tag, stp0[k, 1], stp0[k, 2], x, y)
            bad++
            continue
        }
        r = abs(x - y) / 1e-6
        if (r > worst) {
            worst = r
        }
        if (r > 1) {
            printf("{err}    %s: %s : %s base %g, refit mapped %g (ratio %9.2e of 1e-6)\n", tag, stp0[k, 1], stp0[k, 2], x, y, r)
            bad++
        }
        se0 = sqrt(V0[k, k])
        se1 = sqrt(V1[idx[k], idx[k]])
        if (missing(se0) | missing(se1)) {
            printf("{err}    %s: SE of row %s : %s is missing (base %g, refit %g)\n", tag, stp0[k, 1], stp0[k, 2], se0, se1)
            bad++
            continue
        }
        if (se0 == 0) {
            if (se1 != 0) {
                printf("{err}    %s: SE of %s : %s is exactly 0 in the base and %g in the refit\n", tag, stp0[k, 1], stp0[k, 2], se1)
                bad++
            }
        }
        else {
            r = abs(se0 - se1) / se0 / 1e-5
            if (r > wse) {
                wse = r
            }
            if (r > 1) {
                printf("{err}    %s: SE of %s : %s base %g, refit %g (ratio %9.2e of 1e-5)\n", tag, stp0[k, 1], stp0[k, 2], se0, se1, r)
                bad++
            }
        }
        if (sgv[k] < 0 & abs(x) > 0.05) {
            if (stp0[k, 1] != "/" & substr(stp0[k, 1], 1, 1) == "/") {
                if (es_posr(rev, substr(stp0[k, 1], 2, .)) > 0) {
                    nthr++
                }
            }
            else if (es_posr(rev, stp0[k, 1]) > 0) {
                nflip++
            }
        }
    }
    nf = nf + es_ok(tag + " D: every point within 1e-6 absolute and every SE within 1e-5 relative (worst ratios " + strofreal(worst, "%9.2e") + " and " + strofreal(wse, "%9.2e") + ")", bad == 0)
    if (cols(rev) > 0) {
        nf = nf + es_ok(tag + " D: non-vacuity, a reversed loading and a reversed threshold whose sign flipped with |value| > 0.05 (" + strofreal(nflip) + " loadings, " + strofreal(nthr) + " threshold rows)", nflip > 0 & nthr > 0)
    }
    // printed: covariances on the correlation scale (the sign of a covariance follows the sign of its rows)
    cvmax = 0
    cvbad = 0
    for (k = 1; k <= n0; k++) {
        for (j = 1; j <= k; j++) {
            sc = V0[k, k] * V0[j, j]
            if (sc > 0) {
                v0 = V0[k, j]
                v1 = sgv[k] * sgv[j] * V1[idx[k], idx[j]]
                d  = abs(v0 - v1) / sqrt(sc)
                if (d > cvmax) {
                    cvmax = d
                }
                if (d > 1e-3) {
                    cvbad++
                }
            }
        }
    }
    printf("{txt}  %s D (printed, not asserted): V_std covariances mapped through the signs, max gap on the correlation scale %9.2e, %f elements above 1e-3\n",
           tag, cvmax, cvbad)
    return(nf)
}
// ---- G (added by the main session after the review, 2026-12-10): marker metric on the outside factor -------------------
// The standardized solution does not depend on the metric: every base row (unit variance) must be found by name in the
// marker fit, points within 1e-6 absolute, SEs within 1e-5 relative (the D tiers; chosen before measuring), and a SE
// of exactly 0 in one fit exactly 0 in the other. Exercises s_G != 1 in g and J_g, which the six C4 cases (all unit
// variance) do not.
real scalar es_cmpmetric(string scalar bn0, string scalar Vn0, string scalar bn1, string scalar Vn1)
{
    real rowvector g0, g1
    real matrix V0, V1
    string matrix s0, s1
    real scalar k, j, nf, bad, unm, worst, wse, r, se0, se1, nvarg
    g0 = st_matrix(bn0)
    V0 = st_matrix(Vn0)
    s0 = st_matrixcolstripe(bn0)
    g1 = st_matrix(bn1)
    V1 = st_matrix(Vn1)
    s1 = st_matrixcolstripe(bn1)
    bad   = 0
    unm   = 0
    worst = 0
    wse   = 0
    nvarg = 0
    for (k = 1; k <= cols(g0); k++) {
        j = es_col(s1, s0[k, 1], s0[k, 2])
        if (j == 0) {
            printf("{err}    G: row %s : %s has no row in the marker fit\n", s0[k, 1], s0[k, 2])
            unm++
            continue
        }
        if (missing(g0[k]) | missing(g1[j])) {
            bad++
            continue
        }
        r = abs(g0[k] - g1[j]) / 1e-6
        if (r > worst) {
            worst = r
        }
        if (r > 1) {
            printf("{err}    G: %s : %s unit variance %g, marker %g (ratio %9.2e of 1e-6)\n", s0[k, 1], s0[k, 2], g0[k], g1[j], r)
            bad++
        }
        se0 = sqrt(V0[k, k])
        se1 = sqrt(V1[j, j])
        if (se0 == 0 | se1 == 0) {
            if (se0 != se1) {
                printf("{err}    G: SE of %s : %s is %g (unit variance) and %g (marker)\n", s0[k, 1], s0[k, 2], se0, se1)
                bad++
            }
        }
        else {
            r = abs(se0 - se1) / se0 / 1e-5
            if (r > wse) {
                wse = r
            }
            if (r > 1) {
                printf("{err}    G: SE of %s : %s unit variance %g, marker %g (ratio %9.2e of 1e-5)\n", s0[k, 1], s0[k, 2], se0, se1, r)
                bad++
            }
        }
    }
    // non-vacuity: the marker fit's raw /var(G) or /var(e.G) is not 1, so s_G != 1 is exercised
    j = es_col(st_matrixcolstripe("e(b)"), "/", "var(e.G)")
    if (j > 0) {
        nvarg = (abs(st_matrix("e(b)")[j] - 1) > 0.05)
    }
    nf = 0
    nf = nf + es_ok("G: every unit-variance row is in the marker fit", unm == 0)
    nf = nf + es_ok("G: points within 1e-6 and SEs within 1e-5 relative of the unit-variance fit (worst ratios " + strofreal(worst, "%9.2e") + " and " + strofreal(wse, "%9.2e") + ")", bad == 0 & unm == 0)
    nf = nf + es_ok("G: non-vacuity, the marker fit's raw var(e.G) differs from 1 by more than 0.05", nvarg)
    return(nf)
}
// ---- F: e(V)'s stripes are e(b)'s ---------------------------------------------------------------------------------------
real scalar es_stripes()
{
    string matrix sb, sc, sr
    sb = st_matrixcolstripe("e(b)")
    sc = st_matrixcolstripe("e(V)")
    sr = st_matrixrowstripe("e(V)")
    return(es_samestr(sb, sc) & es_samestr(sb, sr))
}
end
* ---- the six C4 cases: fit through dwlsmv (unit variance, as lavaan's std.lv), then the Mata checks -------------------
capture program drop es_case
program es_case
    args c blk model opts
    quietly import delimited using "fixtures/data/esem_`c'.csv", clear varnames(1) delimiters(",")
    capture noisily quietly dwlsmv `model', `opts' efa(`blk') metric(unitvariance)
    if _rc {
        display as error "  case `c': dwlsmv rc " _rc
        c_local es_bad 1
        exit
    }
    local nf 1
    capture noisily mata: st_local("nf", strofreal(es_runcase("`c'", "`blk'")))
    c_local es_bad `nf'
end
* ---- one refit of case i for check D: data (reverse-coded where asked), fit, std matrices under the tag's names ---------
capture program drop es_fitvar
program es_fitvar
    args tag model revlist
    quietly import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
    foreach v of local revlist {
        quietly summarize `v', meanonly
        local mn = r(min)
        local mx = r(max)
        quietly replace `v' = `mn' + `mx' - `v'
    }
    capture noisily quietly dwlsmv `model', efa(F1 F2) metric(unitvariance)
    if _rc {
        display as error "  refit `tag': dwlsmv rc " _rc
        c_local es_bad 1
        exit
    }
    capture noisily mata: dwlsmv_m11_std("es_b`tag'", "es_V`tag'", "es_C`tag'")
    if _rc {
        display as error "  refit `tag': dwlsmv_m11_std rc " _rc
        c_local es_bad 1
        exit
    }
    c_local es_bad 0
end
display as text "B, C. the six C4 cases against lavaan's std.all solution and vcov.std.all; block rows exact"
local es_bad 1
es_case i   "F1 F2"    "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" ""
local nfail = `nfail' + `es_bad'
es_case ii  "F1 F2 F3" "(F1 F2 F3 -> y1-y9) (G1 -> y10-y12) (G2 -> y13-y15) (G1 <- F1 F2 F3) (G2 <- F1 F2 F3 G1)" ""
local nfail = `nfail' + `es_bad'
es_case iii "F1 F2"    "(F1 F2 -> y1-y6) (G -> y7-y9)" ""
local nfail = `nfail' + `es_bad'
es_case iv  "F1 F2"    "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" ""
local nfail = `nfail' + `es_bad'
es_case sh  "F1 F2"    "(F1 F2 -> y1-y6) (G -> y7 y8 y9 y4) (G <- F1 F2)" ""
local nfail = `nfail' + `es_bad'
es_case rc  "F1 F2"    "(F1 F2 -> y1-y6) (G -> y7-y9)" "cov(e.y2*e.y5 e.y3*e.y8)"
local nfail = `nfail' + `es_bad'
* ---- E. a pure block ------------------------------------------------------------------------------------------------------
display as text "E. a pure block (case iii data, y1-y6, efa(F1 F2), no outside factor)"
quietly import delimited using "fixtures/data/esem_iii.csv", clear varnames(1) delimiters(",")
capture noisily quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
if _rc {
    display as error "  E. dwlsmv rc " _rc
    local ++nfail
}
else {
    local nf 1
    capture noisily mata: st_local("nf", strofreal(es_runpure("F1 F2")))
    local nfail = `nfail' + `nf'
}
* ---- D. sign and order: permuted item order, reverse-coded items --------------------------------------------------
display as text "D. case i refit with a permuted block item order, with y2 (block) and y8 (outside) reverse-coded, and with both"
local es_bad 1
es_fitvar 0 "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" ""
if `es_bad' {
    local ++nfail
}
else {
    local blkperm "(F1 F2 -> y5 y3 y6 y1 y4 y2) (G -> y7-y9) (G <- F1 F2)"
    local blkbase "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)"
    foreach t in P R PR {
        local mdl "`blkbase'"
        local rv ""
        if "`t'" == "P" | "`t'" == "PR" {
            local mdl "`blkperm'"
        }
        if "`t'" == "R" | "`t'" == "PR" {
            local rv "y2 y8"
        }
        local es_bad 1
        es_fitvar `t' "`mdl'" "`rv'"
        if `es_bad' {
            local ++nfail
        }
        else {
            local nf 1
            capture noisily mata: st_local("nf", strofreal(es_cmpvar("`t'", "es_b0", "es_V0", "es_b`t'", "es_V`t'", "F1 F2", "`rv'")))
            local nfail = `nfail' + `nf'
        }
    }
}
* ---- G. marker metric on the outside factor (base es_b0 / es_V0: case i at unit variance, from D) ----------------------
display as text "G. case i at metric(marker) against the same fit at metric(unitvariance)"
quietly import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
capture noisily quietly dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2) metric(marker)
if _rc {
    display as error "  G. the marker fit: rc " _rc
    local ++nfail
}
else {
    capture noisily mata: dwlsmv_m11_std("es_bM", "es_VM", "es_CM")
    if _rc {
        display as error "  G. dwlsmv_m11_std on the marker fit: rc " _rc
        local ++nfail
    }
    else {
        local nf 1
        capture noisily mata: st_local("nf", strofreal(es_cmpmetric("es_b0", "es_V0", "es_bM", "es_VM")))
        local nfail = `nfail' + `nf'
    }
}
* ---- F. the command level: standardized with efa(), and the replay ------------------------------------------------------
display as text "F. dwlsmv ..., efa(F1 F2) metric(unitvariance) standardized, and the replay dwlsmv, standardized"
quietly import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
capture noisily dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2) metric(unitvariance) standardized
local rcf = _rc
if `rcf' {
    display as error "  F.1 the fit with standardized: rc `rcf', want 0: FAILED"
    local ++nfail
}
else {
    display as text "  F.1 the fit with standardized: rc 0: ok"
    mata: st_local("nf", strofreal(es_ok("F.2 e(V) row and column stripes equal e(b) stripe after the fit", es_stripes())))
    local nfail = `nfail' + `nf'
    capture noisily dwlsmv, standardized
    local rcr = _rc
    if `rcr' {
        display as error "  F.3 the replay dwlsmv, standardized: rc `rcr', want 0: FAILED"
        local ++nfail
    }
    else {
        display as text "  F.3 the replay dwlsmv, standardized: rc 0: ok"
        mata: st_local("nf", strofreal(es_ok("F.4 e(V) row and column stripes equal e(b) stripe after the replay", es_stripes())))
        local nfail = `nfail' + `nf'
    }
    * F.5 (added by the main session after the first run, 2026-12-10): F.1 and F.3 passed while the
    * replay printed the RAW rotated tables (the efa() display branch ignored standardized). What is
    * shown is now asserted: the standardized table with its Theta rows and the rotation note, and
    * not the rotated matrices.
    tempfile flog
    quietly log using `"`flog'"', text replace name(esf5)
    capture noisily dwlsmv, standardized
    local rc5 = _rc
    quietly log close esf5
    mata: es_f5 = cat(st_local("flog"))
    mata: st_local("f5a", strofreal(sum(strpos(es_f5, "Standardized (std.all)") :> 0)))
    mata: st_local("f5b", strofreal(sum(strpos(es_f5, "var(e.y1)") :> 0)))
    mata: st_local("f5c", strofreal(sum(strpos(es_f5, "conditional on the selected rotation") :> 0)))
    mata: st_local("f5d", strofreal(sum(strpos(es_f5, "Rotated loadings") :> 0)))
    mata: st_local("f5e", strofreal(sum(strpos(es_f5, "Rotation: geomin") :> 0)))
    * second run, same day: the block loadings were listed under "Covariates" (the table's factor
    * list came from variance rows only); the sections are asserted too
    mata: st_local("f5f", strofreal(sum(strpos(es_f5, "Loadings on F1") :> 0)))
    mata: st_local("f5g", strofreal(sum(strpos(es_f5, "Covariates") :> 0)))
    mata: st_local("f5h", strofreal(sum(strpos(es_f5, "Structural") :> 0)))
    display as text "  F.5 rc `rc5'; lines: std title `f5a', var(e.y1) `f5b', rotation note `f5c', rotated matrices `f5d', rotation line `f5e', Loadings on F1 `f5f', Covariates `f5g', Structural `f5h'"
    if `rc5' != 0 | `f5a' != 1 | `f5b' != 1 | `f5c' != 1 | `f5d' != 0 | `f5e' != 1 | `f5f' != 1 | `f5g' != 0 | `f5h' != 1 {
        display as error "  F.5 the replay shows the standardized table, not the rotated matrices: FAILED"
        local ++nfail
    }
    else display as text "  F.5 the replay shows the standardized table, not the rotated matrices: ok"
    * F.6: without e(V) (e(rot_nose) set by hand on the posted fit) standardized is refused, rc 198
    capture program drop es_setnose
    program es_setnose, eclass
        ereturn local rot_nose "chart"
    end
    es_setnose
    capture noisily dwlsmv, standardized
    local rc6 = _rc
    display as text "  F.6 standardized with e(rot_nose) set: rc `rc6' (want 198)"
    if `rc6' != 198 {
        display as error "  F.6 the refusal without standard errors: FAILED"
        local ++nfail
    }
    else display as text "  F.6 the refusal without standard errors: ok"
}
* F.7: a pure block at the command level (the table's factor list has no variance row at all there)
quietly import delimited using "fixtures/data/esem_iii.csv", clear varnames(1) delimiters(",")
tempfile flog7
quietly log using `"`flog7'"', text replace name(esf7)
capture noisily dwlsmv (F1 F2 -> y1-y6), efa(F1 F2) standardized
local rc7 = _rc
quietly log close esf7
mata: es_f7 = cat(st_local("flog7"))
mata: st_local("f7a", strofreal(sum(strpos(es_f7, "Loadings on F2") :> 0)))
mata: st_local("f7b", strofreal(sum(strpos(es_f7, "var(e.y6)") :> 0)))
mata: st_local("f7c", strofreal(sum(strpos(es_f7, "Covariates") :> 0)))
display as text "  F.7 pure block: rc `rc7'; Loadings on F2 `f7a', var(e.y6) `f7b', Covariates `f7c'"
if `rc7' != 0 | `f7a' != 1 | `f7b' != 1 | `f7c' != 0 {
    display as error "  F.7 a pure block with standardized: FAILED"
    local ++nfail
}
else display as text "  F.7 a pure block with standardized: ok"
* F.8 (after the review): the estimation path of a block with an outside factor, with thresholds and level(90)
quietly import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
tempfile flog8
quietly log using `"`flog8'"', text replace name(esf8)
capture noisily dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2) metric(unitvariance) standardized thresholds level(90)
local rc8 = _rc
quietly log close esf8
mata: es_f8 = cat(st_local("flog8"))
mata: st_local("f8a", strofreal(sum(strpos(es_f8, "Loadings on F1") :> 0)))
mata: st_local("f8b", strofreal(sum(strpos(es_f8, "Covariates") :> 0)))
mata: st_local("f8c", strofreal(sum(strpos(es_f8, "Rotated loadings") :> 0)))
mata: st_local("f8d", strofreal(sum(strpos(es_f8, "cut1") :> 0)))
mata: st_local("f8e", strofreal(sum(strpos(es_f8, "90% conf") :> 0)))
mata: st_local("f8f", strofreal(sum(strpos(es_f8, "Standardized (std.all)") :> 0)))
display as text "  F.8 rc `rc8'; Loadings on F1 `f8a', Covariates `f8b', rotated matrices `f8c', cut1 lines `f8d', 90% `f8e', std title `f8f'"
if `rc8' != 0 | `f8a' != 1 | `f8b' != 0 | `f8c' != 0 | `f8d' < 1 | `f8e' < 1 | `f8f' != 1 {
    display as error "  F.8 the estimation path shows the standardized table with thresholds at level 90: FAILED"
    local ++nfail
}
else display as text "  F.8 the estimation path shows the standardized table with thresholds at level 90: ok"
* F.9 (owner's pre-PR item 1, 2026-12-10): the SE/CI convention. The standardized table of an efa() fit always
* shows Std. err., z, P>|z| and the interval at level(); se and ci (which add SEs and intervals to the rotated
* matrices) have no effect with standardized: the replay's output with them equals the output without them, line
* for line (command echo lines removed).
tempfile flog9a flog9b
quietly log using `"`flog9a'"', text replace name(esf9a)
capture noisily dwlsmv, standardized
local rc9a = _rc
quietly log close esf9a
quietly log using `"`flog9b'"', text replace name(esf9b)
capture noisily dwlsmv, standardized se ci
local rc9b = _rc
quietly log close esf9b
mata: es_9a = cat(st_local("flog9a"))
mata: es_9b = cat(st_local("flog9b"))
mata: es_9a = select(es_9a, !(substr(es_9a, 1, 2) :== ". " :| substr(es_9a, 1, 2) :== "> "))
mata: es_9b = select(es_9b, !(substr(es_9b, 1, 2) :== ". " :| substr(es_9b, 1, 2) :== "> "))
* matrix == is 1 only for the same shape and every element equal (0, not an error, on a size mismatch)
mata: st_local("f9same", strofreal((es_9a == es_9b) & rows(es_9a) > 20))
mata: st_local("f9se", strofreal(sum(strpos(es_9a, "Std. err.") :> 0)))
mata: st_local("f9ci", strofreal(sum(strpos(es_9a, "conf. interval") :> 0)))
display as text "  F.9 rc `rc9a' / `rc9b'; identical output `f9same'; Std. err. header `f9se', interval header `f9ci'"
if `rc9a' != 0 | `rc9b' != 0 | `f9same' != 1 | `f9se' < 1 | `f9ci' < 1 {
    display as error "  F.9 standardized shows SEs and intervals, and se ci change nothing: FAILED"
    local ++nfail
}
else display as text "  F.9 standardized shows SEs and intervals, and se ci change nothing: ok"
* F.10 (owner's pre-PR item 2): the refusal without e(V) through the ESTIMATION path, and its replay, on data that
* reach release A's no-e(V) posting path naturally (test_rotse_post.do 6, pinned there: case_G with y1 == 0 & y2 == 1
* dropped gives e(rot_nose) = unconverged). The fit must stay posted (rc 198 comes after posting; C8-M13). F.6 covers
* the replay of a converged fit with e(rot_nose) set by hand.
import delimited using "fixtures/data/case_G.csv", clear varnames(1) delimiters(",")
drop if y1 == 0 & y2 == 1
tempfile flog10
quietly log using `"`flog10'"', text replace name(esf10)
capture noisily dwlsmv (F1 F2 -> y1-y6), efa(F1 F2) standardized
local rc10 = _rc
quietly log close esf10
local cmd10 "`e(cmd)'"
local nose10 "`e(rot_nose)'"
capture confirm matrix e(V)
local v10 = _rc
mata: es_10 = cat(st_local("flog10"))
mata: st_local("f10a", strofreal(sum(strpos(es_10, "standardized is not available") :> 0)))
capture noisily dwlsmv, standardized
local rc10r = _rc
display as text "  F.10 estimation rc `rc10' (want 198), e(cmd) '`cmd10'', e(rot_nose) '`nose10'', e(V) confirm rc `v10', refusal text lines `f10a'; replay rc `rc10r' (want 198)"
if `rc10' != 198 | "`cmd10'" != "dwlsmv" | "`nose10'" != "unconverged" | `v10' == 0 | `f10a' < 1 | `rc10r' != 198 {
    display as error "  F.10 the refusal without e(V), estimation and replay, fit kept: FAILED"
    local ++nfail
}
else display as text "  F.10 the refusal without e(V), estimation and replay, fit kept: ok"
adopath - "`here'/src/ado"
adopath - "`here'/build"
if `nfail' {
    display as error _n "test_esem_standardized: `nfail' failure(s)"
    exit 9
}
display as result "test_esem_standardized: standardized with efa() agrees with lavaan's std.all solution and vcov.std.all on the six C4 cases, leaves the block rows exact, is invariant to item order and reverse coding up to sign, and runs at the command level"
exit 0
