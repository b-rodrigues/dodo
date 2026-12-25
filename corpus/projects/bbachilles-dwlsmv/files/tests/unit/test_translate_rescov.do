*! Module 11: the residual-covariance surface (spec Module 11 Translation, D6's names table,
*! D9; derivation @sec-rescov). cov(e.ya*e.yb) is one canonical 'rescov' line, ptype 10, posted
*! as /cov(e.<earlier>,e.<later>).
*!
*! Executed under StataMP 18 on 2026-11-24 and it passes (check 6d caught a missing-value bug in
*! dwlsmv_m11_std on its first run; check 5's 1..K coding was a draft error).
*!
*! The command is distributed, so this builds build/ldwlsmv.mlib from src/mata first (as
*! test_translate.do does) and runs against the library and src/ado. Both adopath entries are
*! removed at the end.
*!
*! Checks:
*!   1  translation texts, exact: the rescov lines are asserted as exact strings, and the rest
*!      of the text must equal the same model's text without the cov() option (so nothing else
*!      changed). 1a cov(e.y1*e.y2); 1b the same pair written cov(e.y2*e.y1) (identical text);
*!      1c path order y3 y1 y4 y2 puts the earlier indicator first (rescov y3 y1), whichever
*!      order the user wrote; 1d @.3 gives 'fixed .3'; 1e @0 gives no row (text equal to the
*!      no-cov text); 1f two pairs (sorted); 1g metric(unitvariance) beside a rescov.
*!   2  refusals at rc 198 exactly, each with its own message (the log is read; rc alone cannot
*!      tell Module 11's 198 from sem's): 2a an equality constraint through two residual
*!      covariances; 2b cov(e.y1*e.F2) beside (F2 <- F1); 2c a rescov with group(g) through
*!      _dwlsmv_translate gives the RESCOV message, not the general multi-group one; 2d the same
*!      through dwlsmv with invariance(); neither multi-group message names scale, omega, ties
*!      or constraints (RC10 is open); 2e a rescov with an efa() block (since 2026-12-07,
*!      release C: the interim refusal of a block inside a larger model, D5 being lifted).
*!   3  end to end, cell P4 (fixtures/data/rescov_long.csv, lavaan_rescov_parameters.csv, rows
*!      cell == P4 and free == 1): e(b) at spec 7.2's theta-hat tier, SEs at its SE tier, the
*!      exact list of e(b) names, three rescov lines in e(canon).
*!   4  a fixed rescov, cov(e.y1*e.y4@.2), marker metric: e(b) is .2 exactly, an e(Cns) row
*!      selects the column at .2, its e(V) row and column are zero, e(rank) = columns - rows.
*!   5  the marker-recovery helpers (Mata function): dwlsmv_m11_rectransform() maps ptype 10
*!      unchanged (the rescov's thetam equals its unit-variance value exactly, while a loading
*!      is divided by c_f), and dwlsmv_m11_recstarts() writes 'rescov y1 y4 free <that value>'.
*!   6  the standardized rescov row (@sec-standardize-rescov; added by the main session):
*!      6a the residual correlation theta_jk / sqrt(theta_jj theta_kk), from the table's own
*!      var(e.y) rows, 1e-12; 6b J_g against central differences of dwlsmv_m11_std on a
*!      structural fit with two rescovs (Phi != Psi), 1e-8 (test_standardized.do check 2); 6c a
*!      fixed rescov has a nonzero SE; 6d the guard: theta_11 < 0, and theta_11, theta_44 < 0
*!      (positive product), each give a missing row and SE, the other rescov row stays finite.
*!   7  the standardized solution against lavaan (tier 2, lavaan_rescov_standardized.csv from
*!      gen_rescov_std.R): cells P4 (unit variance) and P5 (marker), every row of
*!      dwlsmv_m11_std matched one to one with lavaan's std.all rows, values at spec 7.2's
*!      theta-hat tier (1e-5 abs + 1e-4 rel), SEs at its SE tier (1e-8 abs + 1e-5 rel; lavaan's
*!      forward-difference SE error, ~1.5e-8 relative, is far inside it); a row lavaan gives SE
*!      0 must have SE exactly 0 here, and only those (as test_standardized.do check 1).
*!      Tiers set before the first run.
*!
*! Return codes: 0 pass, 9 fail.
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
* the comparator (not in the library)
capture noisily do "tests/dwlsmv_assert.mata"
if _rc {
    display as error "test_translate_rescov: tests/dwlsmv_assert.mata failed to load"
    exit 9
}

local nfail 0

* ---- helpers ---------------------------------------------------------------------------------

* the data: rescov_long.csv, y1-y6 (codes 1-3, N = 1000), and a two-valued g for 2c
capture program drop tr_load
program tr_load
    import delimited using "fixtures/data/rescov_long.csv", ///
        clear varnames(1) delimiters(",") stringcols(_all)
    quietly destring y*, replace
    quietly generate byte g = mod(_n, 2)
end

* a translation that must succeed with exactly this text
capture program drop tr_lit
program tr_lit
    args label model opts metric expect
    capture noisily _dwlsmv_translate , paths(`model') semopts(`opts') metric(`metric')
    if _rc {
        display as error "  `label': rc " _rc
        c_local tr_bad 1
        exit
    }
    if `"`r(canon)'"' != `"`expect'"' {
        display as error "  `label': canonical text differs"
        display as error "    got:  `r(canon)'"
        display as error "    want: `expect'"
        c_local tr_bad 1
        exit
    }
    display as text "  `label': ok"
    c_local tr_bad 0
end

* the text with cov() must be the text of the same model without it, plus exactly the expected
* rescov lines (appended: 'rescov' sorts after 'psi', and the lines sort among themselves)
capture program drop tr_ok
program tr_ok
    args label model opts metric expect
    capture noisily _dwlsmv_translate , paths(`model') semopts() metric(`metric')
    if _rc {
        display as error "  `label': baseline rc " _rc
        c_local tr_bad 1
        exit
    }
    local base `"`r(canon)'"'
    capture noisily _dwlsmv_translate , paths(`model') semopts(`opts') metric(`metric')
    if _rc {
        display as error "  `label': rc " _rc
        c_local tr_bad 1
        exit
    }
    local want `"`base'"'
    if `"`expect'"' != "" {
        local want `"`base';`expect'"'
    }
    if `"`r(canon)'"' != `"`want'"' {
        display as error "  `label': canonical text differs"
        display as error "    got:  `r(canon)'"
        display as error "    want: `want'"
        c_local tr_bad 1
        exit
    }
    display as text "  `label': ok (`expect')"
    c_local tr_bad 0
end

* run a command with its output captured; rc, whether the phrase appears, whether the OLD general
* multi-group message appears, and how many of the words RC10 keeps out of the message appear
capture program drop tr_run
program tr_run, rclass
    gettoken phrase 0 : 0
    capture mata: dwlsmv_m11_clear()
    ereturn clear
    tempfile lg
    quietly log using "`lg'", text replace name(trlog)
    capture noisily `0'
    local rc = _rc
    quietly log close trlog
    mata: st_local("found", strofreal(strpos(invtokens(cat(st_local("lg"))', " "), st_local("phrase")) > 0))
    mata: st_local("old", strofreal(strpos(invtokens(cat(st_local("lg"))', " "), "more than one group; dwlsmv fits a single group") > 0))
    mata: st_local("hits", strofreal(tr_hits(invtokens(cat(st_local("lg"))', " "))))
    return scalar rc    = `rc'
    return scalar found = `found'
    return scalar old   = `old'
    return scalar hits  = `hits'
end

mata:
// how many of the words RC10 keeps out of the grouped message occur in the text (case-insensitive)
real scalar tr_hits(string scalar txt)
{
    string rowvector w
    string scalar t
    real scalar i, n

    w = ("scale", "omega", "tie", "constrain")
    t = strlower(txt)
    n = 0
    for (i = 1; i <= cols(w); i++) {
        if (strpos(t, w[i]) > 0) {
            n++
        }
    }
    return(n)
}
end

* a refusal: rc 198 exactly, and the message names it
capture program drop tr_refuse
program tr_refuse
    gettoken label 0 : 0
    gettoken phrase 0 : 0
    tr_run "`phrase'" `0'
    local rc = r(rc)
    local found = r(found)
    if `rc' != 198 | !`found' {
        display as error "  `label': rc `rc' (want 198); phrase found: `found' (`phrase')"
        c_local tr_bad 1
        exit
    }
    display as text "  `label': rc 198, message names it"
    c_local tr_bad 0
end

* ---- Mata functions for checks 3, 4 and 5 (defined before use; struct work stays inside a function) ----
mata:
// the first letter upper case: lavaan's f1 is the model's F1
string scalar tr_fl(string scalar s)
{
    return(strupper(substr(s, 1, 1)) + substr(s, 2, .))
}

// a lavaan parameter (lhs, op, rhs) -> the e(b) name of D6, or "" when no rule applies
string scalar tr_lname(string scalar lhs, string scalar op, string scalar rhs)
{
    if (op == "=~") {
        return(rhs + ":" + tr_fl(lhs))
    }
    if (op == "|") {
        return("/" + lhs + ":cut" + substr(rhs, 2, .))
    }
    if (op == "~~") {
        if (substr(lhs, 1, 1) == "f") {
            return("/cov(" + tr_fl(lhs) + "," + tr_fl(rhs) + ")")
        }
        return("/cov(e." + lhs + ",e." + rhs + ")")
    }
    return("")
}

// 3: e(b) and the SEs of e(V) against the free P4 rows, at spec 7.2's tiers
// (theta-hat 1e-5 abs + 1e-4 rel; SE 1e-8 abs + 1e-5 rel). S columns: cell, lhs, op, rhs,
// free, est, se. Every free e(b) column must be matched by one row and vice versa.
real scalar tr_p4(string matrix S)
{
    real rowvector b
    real matrix V, C
    string matrix nm
    string colvector full
    real colvector k, seen
    real scalar i, j, nbad, nmatch, nfree, ra, rs, wa, ws
    string scalar nmx

    b    = st_matrix("e(b)")
    V    = st_matrix("e(V)")
    C    = st_matrix("e(Cns)")
    nm   = st_matrixcolstripe("e(b)")
    full = subinstr(nm[., 1] :+ ":" :+ nm[., 2], "/:", "/")
    nfree = cols(b) - rows(C)
    seen  = J(cols(b), 1, 0)
    nbad  = 0
    nmatch = 0
    wa    = 0
    ws    = 0
    for (i = 1; i <= rows(S); i++) {
        nmx = tr_lname(S[i, 2], S[i, 3], S[i, 4])
        if (nmx == "") {
            printf("{err}  3. no e(b) name rule for %s %s %s\n", S[i, 2], S[i, 3], S[i, 4])
            nbad++
            continue
        }
        k = selectindex(full :== nmx)
        if (rows(k) != 1) {
            printf("{err}  3. e(b) has no unique column %s\n", nmx)
            nbad++
            continue
        }
        j = k[1]
        seen[j] = 1
        nmatch++
        ra = dwlsmv_gapratio(b[j], strtoreal(S[i, 6]), 1e-5, 1e-4)
        rs = dwlsmv_gapratio(sqrt(V[j, j]), strtoreal(S[i, 7]), 1e-8, 1e-5)
        if (missing(ra)) {
            printf("{err}  3. %s: estimate ratio is missing\n", nmx)
            nbad++
        }
        else {
            wa = max((wa, ra))
            if (ra > 1) {
                printf("{err}  3. %s: estimate %21.15g vs lavaan %s, ratio %g of the tier\n", nmx, b[j], S[i, 6], ra)
                nbad++
            }
        }
        if (missing(rs)) {
            printf("{err}  3. %s: SE ratio is missing\n", nmx)
            nbad++
        }
        else {
            ws = max((ws, rs))
            if (rs > 1) {
                printf("{err}  3. %s: SE %21.15g vs lavaan %s, ratio %g of the tier\n", nmx, sqrt(V[j, j]), S[i, 7], rs)
                nbad++
            }
        }
    }
    for (j = 1; j <= cols(b); j++) {
        if (!any(C[., j] :!= 0)) {
            if (!seen[j]) {
                printf("{err}  3. free e(b) column %s has no lavaan row\n", full[j])
                nbad++
            }
        }
    }
    if (nmatch != nfree) {
        printf("{err}  3. %f lavaan rows matched, e(b) has %f free columns\n", nmatch, nfree)
        nbad++
    }
    printf("{txt}  3. %f P4 rows: worst estimate ratio %8.2e of the theta-hat tier, worst SE ratio %8.2e of the SE tier\n", nmatch, wa, ws)
    return(nbad)
}

// 3: the three rescov lines are in e(canon), exactly (lines separated by ; or a newline)
real scalar tr_canon3(string scalar canon)
{
    string rowvector lines, want, got
    real scalar i

    lines = tokens(subinstr(canon, char(10), ";"), ";")
    want  = ("rescov y1 y4 free", "rescov y2 y5 free", "rescov y3 y6 free")
    got   = J(1, 0, "")
    for (i = 1; i <= cols(lines); i++) {
        if (substr(lines[i], 1, 6) == "rescov") {
            got = got, strtrim(lines[i])
        }
    }
    if (cols(got) != 3) {
        printf("{err}  3. e(canon) has %f rescov lines, expected 3\n", cols(got))
        return(1)
    }
    if (got != want) {
        printf("{err}  3. e(canon) rescov lines are %s\n", invtokens(got, " | "))
        return(1)
    }
    printf("{txt}  3. e(canon) carries the three rescov lines\n")
    return(0)
}

// 4: the fixed rescov is exactly .2, selected alone by an e(Cns) row at .2, with a zero e(V)
// row and column, and e(rank) = columns - constraints
real scalar tr_fixed()
{
    real rowvector b
    real matrix V, C
    string matrix nm
    string colvector full
    real colvector k, rr
    real scalar j, nbad

    b    = st_matrix("e(b)")
    V    = st_matrix("e(V)")
    C    = st_matrix("e(Cns)")
    nm   = st_matrixcolstripe("e(b)")
    full = subinstr(nm[., 1] :+ ":" :+ nm[., 2], "/:", "/")
    k    = selectindex(full :== "/cov(e.y1,e.y4)")
    if (rows(k) != 1) {
        printf("{err}  4. e(b) has no unique column /cov(e.y1,e.y4): %s\n", invtokens(full', " "))
        return(1)
    }
    j    = k[1]
    nbad = 0
    if (b[j] != .2) {
        printf("{err}  4. e(b) is %21.15g, not .2\n", b[j])
        nbad++
    }
    rr = selectindex(C[., j] :!= 0)
    if (rows(rr) != 1) {
        printf("{err}  4. %f e(Cns) rows touch the column, expected 1\n", rows(rr))
        nbad++
    }
    else {
        if (sum(C[rr[1], 1..cols(b)] :!= 0) != 1) {
            printf("{err}  4. the e(Cns) row selects more than one column\n")
            nbad++
        }
        if (C[rr[1], j] != 1) {
            printf("{err}  4. the e(Cns) coefficient is not 1\n")
            nbad++
        }
        if (C[rr[1], cols(C)] != .2) {
            printf("{err}  4. the e(Cns) right-hand side is %21.15g, not .2\n", C[rr[1], cols(C)])
            nbad++
        }
    }
    if (any(V[j, .] :!= 0) | any(V[., j] :!= 0)) {
        printf("{err}  4. e(V) is not zero in the fixed row and column\n")
        nbad++
    }
    if (st_numscalar("e(rank)") != cols(b) - rows(C)) {
        printf("{err}  4. e(rank) %f, columns - constraints %f\n", st_numscalar("e(rank)"), cols(b) - rows(C))
        nbad++
    }
    printf("{txt}  4. fixed rescov: e(b) = %g, one Cns row, zero e(V) row and column, rank %f\n", b[j], st_numscalar("e(rank)"))
    return(nbad)
}

// 5: dwlsmv_m11_rectransform() and dwlsmv_m11_recstarts() on a hand-written marker text with
// one free rescov (y4 over y1: row 4, column 1 of the lower triangle over 'ind')
real scalar tr_rec()
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar pm, pu, pk
    string scalar canon, txt, pref, tail
    string colvector reasons
    string rowvector L
    real colvector marker, thU, thM, c
    string colvector fac
    real scalar i, kk, ku, kl, nbad, nr, x, r

    nbad  = 0
    canon = "factor F1 F2;ind y1 y2 y3 y4 y5 y6;lambda F1 y2 free;lambda F1 y3 free;" +
            "lambda F2 y5 free;lambda F2 y6 free;metric marker F1 y1;metric marker F2 y4;" +
            "psi F1 F1 free;psi F2 F1 free;psi F2 F2 free;rescov y1 y4 free"
    fac   = ("F1" \ "F2")
    // rescov_long is coded 1..3; Stage 1 takes 0..K-1
    st    = dwls_sample_stats(st_data(., tokens("y1 y2 y3 y4 y5 y6")) :- 1, J(6, 1, 3))
    pm    = dwls_identify(subinstr(canon, ";", char(10)), st.map)
    pu    = dwls_identify(subinstr(dwlsmv_m11_recuvtext(canon), ";", char(10)), st.map)
    if (!dwlsmv_m11_receligible(pm, fac, marker, reasons)) {
        printf("{err}  5. the marker table is not eligible: %s\n", invtokens(reasons', "; "))
        return(1)
    }
    thU = J(pu.npar, 1, .)
    for (i = 1; i <= pu.npar; i++) {
        thU[i] = 0.3 + 0.017 * i
    }
    r = dwlsmv_m11_rectransform(pm, pu, thU, marker, thM, c)
    if (r != 0) {
        printf("{err}  5. rectransform returned %f\n", r)
        return(1)
    }

    // the rescov row in each table, and one loading as the control
    kk = 0
    ku = 0
    kl = 0
    nr = 0
    for (i = 1; i <= pm.nall; i++) {
        if (pm.ptype[i] == 10) {
            kk = i
            nr++
        }
        if (pm.ptype[i] == 1) {
            if (pm.row[i] == 2) {
                if (pm.col[i] == 1) {
                    kl = i
                }
            }
        }
    }
    for (i = 1; i <= pu.nall; i++) {
        if (pu.ptype[i] == 10) {
            ku = i
        }
    }
    if (nr != 1 | kk == 0 | ku == 0 | kl == 0) {
        printf("{err}  5. the tables do not hold exactly one rescov row and the control loading\n")
        return(1)
    }
    if (pm.row[kk] != 4 | pm.col[kk] != 1 | !pm.free[kk] | !pu.free[ku]) {
        printf("{err}  5. the rescov row is not free at (4, 1)\n")
        nbad++
    }
    x = thU[pu.fidx[ku]]
    if (thM[pm.fidx[kk]] != x) {
        printf("{err}  5. rescov thetam %21x differs from its unit-variance value %21x\n", thM[pm.fidx[kk]], x)
        nbad++
    }
    // the control: lambda_{y2,F1} is divided by c_1 (the map is not the identity)
    for (i = 1; i <= pu.nall; i++) {
        if (pu.ptype[i] == 1) {
            if (pu.row[i] == 2) {
                if (pu.col[i] == 1) {
                    if (thM[pm.fidx[kl]] != thU[pu.fidx[i]] / c[1]) {
                        printf("{err}  5. control: lambda y2 F1 is not u / c_1\n")
                        nbad++
                    }
                }
            }
        }
    }
    if (c[1] == 1 | c[2] == 1) {
        printf("{err}  5. the control has no power: a c_f is exactly 1\n")
        nbad++
    }

    // recstarts: exactly one rescov line, 'rescov y1 y4 free <x>', x read back identically
    txt  = dwlsmv_m11_recstarts(canon, pm, thM)
    L    = tokens(txt, ";")
    pref = "rescov y1 y4 free "
    nr   = 0
    for (i = 1; i <= cols(L); i++) {
        if (substr(L[i], 1, 6) == "rescov") {
            nr++
            if (substr(L[i], 1, strlen(pref)) != pref) {
                printf("{err}  5. the rescov line is %s\n", L[i])
                nbad++
            }
            else {
                tail = substr(L[i], strlen(pref) + 1, .)
                if (strtoreal(tail) != x) {
                    printf("{err}  5. the start %s reads back as %21x, not %21x\n", tail, strtoreal(tail), x)
                    nbad++
                }
            }
        }
    }
    if (nr != 1) {
        printf("{err}  5. recstarts wrote %f rescov lines\n", nr)
        nbad++
    }
    // and the text reads back through dwls_identify() with that start on the free row
    pk = dwls_identify(subinstr(txt, ";", char(10)), st.map)
    for (i = 1; i <= pk.nall; i++) {
        if (pk.ptype[i] == 10) {
            if (!pk.free[i] | pk.value[i] != x) {
                printf("{err}  5. the restarted table holds %21x for the rescov, free %f\n", pk.value[i], pk.free[i])
                nbad++
            }
        }
    }
    printf("{txt}  5. rescov: thetam = u exactly (%21x), c = (%g, %g), start line written and read back\n", x, c[1], c[2])
    return(nbad)
}
end

* ---- reference fixture, read before the data replace it (stringcols, comma, strtoreal) -------
import delimited using "fixtures/expected/lavaan_rescov_parameters.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TRR_S = st_sdata(., ("cell", "lhs", "op", "rhs", "free", "est", "se"))
mata: TRR_S = select(TRR_S, (TRR_S[., 1] :== "P4") :& (TRR_S[., 5] :== "1"))
mata: st_local("nP4", strofreal(rows(TRR_S)))
if `nP4' != 22 {
    display as error "test_translate_rescov: the fixture holds `nP4' free P4 rows, expected 22"
    local ++nfail
}
import delimited using "fixtures/expected/lavaan_rescov_standardized.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TRR_Z = st_sdata(., ("cell", "lhs", "op", "rhs", "est_std", "se"))
mata: st_local("nZ", strofreal(rows(TRR_Z)))
if `nZ' != 60 {
    display as error "test_translate_rescov: the standardized fixture holds `nZ' rows, expected 60"
    local ++nfail
}

tr_load

* ---- 1. translation ---------------------------------------------------------------------------
display as text "1. translation: rescov lines, exact"
tr_lit "1  baseline text (anchor)" "(F1 -> y1 y2 y3 y4)" "" "marker" ///
    "factor F1;ind y1 y2 y3 y4;lambda F1 y2 free;lambda F1 y3 free;lambda F1 y4 free;metric marker F1 y1;psi F1 F1 free"
local nfail = `nfail' + `tr_bad'
tr_ok "1a cov(e.y1*e.y2)" "(F1 -> y1 y2 y3 y4)" "cov(e.y1*e.y2)" "marker" ///
    "rescov y1 y2 free"
local nfail = `nfail' + `tr_bad'
tr_ok "1b cov(e.y2*e.y1), same text" "(F1 -> y1 y2 y3 y4)" "cov(e.y2*e.y1)" "marker" ///
    "rescov y1 y2 free"
local nfail = `nfail' + `tr_bad'
tr_ok "1c y3 y1 y4 y2, cov(e.y1*e.y3)" "(F1 -> y3 y1 y4 y2)" "cov(e.y1*e.y3)" "marker" ///
    "rescov y3 y1 free"
local nfail = `nfail' + `tr_bad'
tr_ok "1c2 y3 y1 y4 y2, cov(e.y3*e.y1)" "(F1 -> y3 y1 y4 y2)" "cov(e.y3*e.y1)" "marker" ///
    "rescov y3 y1 free"
local nfail = `nfail' + `tr_bad'
tr_ok "1d @.3" "(F1 -> y1 y2 y3 y4)" "cov(e.y1*e.y2@.3)" "marker" ///
    "rescov y1 y2 fixed .3"
local nfail = `nfail' + `tr_bad'
tr_ok "1e @0 writes no row" "(F1 -> y1 y2 y3 y4)" "cov(e.y1*e.y2@0)" "marker" ""
local nfail = `nfail' + `tr_bad'
tr_ok "1f two pairs" "(F1 -> y1 y2 y3 y4)" "cov(e.y1*e.y2 e.y3*e.y4)" "marker" ///
    "rescov y1 y2 free;rescov y3 y4 free"
local nfail = `nfail' + `tr_bad'
tr_ok "1f2 two pairs, written in reverse" "(F1 -> y1 y2 y3 y4)" "cov(e.y3*e.y4 e.y1*e.y2)" "marker" ///
    "rescov y1 y2 free;rescov y3 y4 free"
local nfail = `nfail' + `tr_bad'
tr_ok "1g metric(unitvariance)" "(F1 -> y1 y2 y3 y4)" "cov(e.y1*e.y2)" "unitvariance" ///
    "rescov y1 y2 free"
local nfail = `nfail' + `tr_bad'

* ---- 2. refusals, rc 198 -----------------------------------------------------------------------
display as text "2. refusals, rc 198, each with its own message"
tr_refuse "2a one constraint through two rescov" "ties several parameters" ///
    _dwlsmv_translate , paths((F1 -> y1 y2 y3 y4)) semopts(cov(e.y1*e.y2@c e.y3*e.y4@c))
local nfail = `nfail' + `tr_bad'
tr_refuse "2b cov(e.y1*e.F2)" "a covariance between an indicator's residual and a factor" ///
    _dwlsmv_translate , paths((F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1)) semopts(cov(e.y1*e.F2))
local nfail = `nfail' + `tr_bad'

* 2c: through _dwlsmv_translate, group(g) as a sem option (as test_translate.do 4.9 does)
local m2c "residual covariances among indicators are not available with more than one group in this version. No model was fitted."
tr_run "`m2c'" _dwlsmv_translate , paths((F1 -> y1 y2 y3 y4)) semopts(cov(e.y1*e.y2) group(g))
if r(rc) != 198 | !r(found) | r(old) | r(hits) {
    display as error "  2c FAILED: rc " r(rc) ", rescov message " r(found) ", general message " r(old) ", forbidden words " r(hits)
    local ++nfail
}
else {
    display as text "  2c rc 198, the rescov message; not the general one; no scale/omega/tie/constrain"
}

* 2d: through the command, a grouped fit with invariance() (mg_E.csv, as test_invariance_flow.do)
import delimited using "fixtures/data/mg_E.csv", clear varnames(1) delimiters(",")
tr_run "`m2c'" dwlsmv (F -> y1 y2 y3 y4 y5), cov(e.y1*e.y2) group(g) invariance(configural) metric(unitvariance)
if r(rc) != 198 | !r(found) | r(old) | r(hits) {
    display as error "  2d FAILED: rc " r(rc) ", rescov message " r(found) ", general message " r(old) ", forbidden words " r(hits)
    local ++nfail
}
else {
    display as text "  2d rc 198 through dwlsmv, invariance(configural); the rescov message; no scale/omega/tie/constrain"
}
tr_load

* 2e: an efa() block. D5 is lifted for efa() (release C, Gate B B1a; Gate C B3) and, since the ado wiring of
* session 14, a block inside a larger model fits: the residual covariance of two block items is a free
* /cov(e.y1,e.y2) column of the rotated e(b), and e(n_efa) is 1. Run on esem_i.csv; tr_load restores the data.
import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
capture noisily quietly dwlsmv (F1 F2 -> y1-y6), efa(F1 F2) cov(e.y1*e.y2)
local rc2e = _rc
local nefa2e = .
local pos2e 0
if `rc2e' == 0 {
    local nefa2e = e(n_efa)
    local names2e : colfullnames e(b)
    local pos2e : list posof "/cov(e.y1,e.y2)" in names2e
}
if `rc2e' != 0 | `nefa2e' != 1 | `pos2e' == 0 {
    display as error "  2e FAILED: rc `rc2e' (want 0); e(n_efa) `nefa2e' (want 1); /cov(e.y1,e.y2) at `pos2e' (want > 0)"
    local ++nfail
}
else {
    display as text "  2e efa() block with cov(e.y1*e.y2) fits; /cov(e.y1,e.y2) is in e(b)"
}
tr_load

* ---- 3. end to end, cell P4 ---------------------------------------------------------------------
display as text "3. cell P4 against lavaan (tier 2), theta-hat and SE tiers of spec 7.2"
capture noisily quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(e.y1*e.y4 e.y2*e.y5 e.y3*e.y6) metric(unitvariance)
local rc3 = _rc
if `rc3' {
    display as error "  3. the fit failed, rc `rc3'"
    local ++nfail
}
else {
    local names : colfullnames e(b)
    local want "/y1:cut1 /y1:cut2 /y2:cut1 /y2:cut2 /y3:cut1 /y3:cut2 /y4:cut1 /y4:cut2 /y5:cut1 /y5:cut2 /y6:cut1 /y6:cut2 y1:F1 y2:F1 y3:F1 y4:F2 y5:F2 y6:F2 /var(F1) /cov(F1,F2) /var(F2) /cov(e.y1,e.y4) /cov(e.y2,e.y5) /cov(e.y3,e.y6)"
    if "`names'" != "`want'" {
        display as error "  3. e(b) names differ"
        display as error "    got:  `names'"
        display as error "    want: `want'"
        local ++nfail
    }
    else {
        display as text "  3. e(b) names: the exact list"
    }
    mata: st_local("t3", strofreal(tr_p4(TRR_S)))
    local nfail = `nfail' + `t3'
    mata: st_local("t3c", strofreal(tr_canon3(st_global("e(canon)"))))
    local nfail = `nfail' + `t3c'
}

* ---- 4. a fixed rescov, marker metric -----------------------------------------------------------
display as text "4. cov(e.y1*e.y4@.2), marker metric"
capture noisily quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(e.y1*e.y4@.2)
local rc4 = _rc
if `rc4' {
    display as error "  4. the fit failed, rc `rc4'"
    local ++nfail
}
else {
    if e(converged) != 1 {
        display as error "  4. e(converged) is " e(converged)
        local ++nfail
    }
    mata: st_local("t4", strofreal(tr_fixed()))
    local nfail = `nfail' + `t4'
    if strpos(`"`e(canon)'"', "rescov y1 y4 fixed .2") == 0 {
        display as error "  4. e(canon) lacks 'rescov y1 y4 fixed .2'"
        local ++nfail
    }
}

* ---- 5. marker-recovery helpers -------------------------------------------------------------------
display as text "5. recovery: rectransform maps ptype 10 unchanged; recstarts writes its start"
mata: st_local("t5", strofreal(tr_rec()))
local nfail = `nfail' + `t5'

* ---- 6. the standardized rescov row (derivation @sec-standardize-rescov) -------------------------
* Tolerances set before the first run: 1e-12 for the value identity (rounding), 1e-8 for J_g
* (test_standardized.do check 2 and the derivation's claim-2 budget).
display as text "6. standardized: the residual correlation"
capture program drop tr_repost
program tr_repost, eclass
    ereturn repost b = `1'
end
mata:
void tr_fdcol(real scalar k, real scalar h)
{
    external real matrix tr_Jfd
    tr_Jfd[., k] = (st_matrix("tr_gp") - st_matrix("tr_gm"))' / (2 * h)
}
// 6a: each rescov row is theta_jk / sqrt(theta_jj theta_kk), from the raw e(b) and the
// standardized table's own var(e.y) rows; returns the worst gap, missing if a row is absent
real scalar tr_g6(string rowvector pairs)
{
    real rowvector b, g
    string matrix sb, sg
    string colvector fb, fg
    real scalar i, w, kb, kg, ka, kz
    string rowvector yz

    b  = st_matrix("e(b)")
    sb = st_matrixcolstripe("e(b)")
    fb = subinstr(sb[., 1] :+ ":" :+ sb[., 2], "/:", "/")
    g  = st_matrix("tr_bs")
    sg = st_matrixcolstripe("tr_bs")
    fg = subinstr(sg[., 1] :+ ":" :+ sg[., 2], "/:", "/")
    w  = 0
    for (i = 1; i <= cols(pairs); i++) {
        yz = tokens(pairs[i], ",")
        kb = selectindex(fb :== "/cov(e." + yz[1] + ",e." + yz[3] + ")")
        kg = selectindex(fg :== "/cov(e." + yz[1] + ",e." + yz[3] + ")")
        ka = selectindex(fg :== "/var(e." + yz[1] + ")")
        kz = selectindex(fg :== "/var(e." + yz[3] + ")")
        if (rows(kb) != 1 | rows(kg) != 1 | rows(ka) != 1 | rows(kz) != 1) {
            return(.)
        }
        w = max((w, abs(g[kg] - b[kb] / sqrt(g[ka] * g[kz]))))
    }
    return(w)
}
end

* 6a, 6b: a structural model with two rescovs, marker metric (F2 endogenous, so Phi != Psi)
capture noisily quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6) (F2 <- F1), cov(e.y1*e.y4 e.y2*e.y3)
if _rc {
    display as error "  6. the structural fit failed, rc " _rc
    local ++nfail
}
else {
    mata: dwlsmv_m11_std("tr_bs", "tr_Vs", "tr_Cs")
    mata: st_local("g6", strofreal(tr_g6(("y1,y4", "y2,y3"))))
    display as text "  6a |g - theta_jk / sqrt(theta_jj theta_kk)| = " %9.2e `g6' " (1e-12)"
    if missing(`g6') | `g6' >= 1e-12 {
        local ++nfail
    }
    tempname b0 bp V0 Vs
    matrix `b0' = e(b)
    matrix `V0' = e(V)
    matrix `Vs' = tr_Vs
    local q = colsof(`b0')
    local h = 1e-6
    mata: tr_Jfd = J(cols(st_matrix("tr_bs")), `q', 0)
    forvalues k = 1/`q' {
        if el(`V0', `k', `k') == 0 continue
        matrix `bp' = `b0'
        matrix `bp'[1, `k'] = `b0'[1, `k'] + `h'
        tr_repost `bp'
        mata: dwlsmv_m11_std("tr_gp", "tr_x", "tr_y")
        matrix `bp' = `b0'
        matrix `bp'[1, `k'] = `b0'[1, `k'] - `h'
        tr_repost `bp'
        mata: dwlsmv_m11_std("tr_gm", "tr_x", "tr_y")
        mata: tr_fdcol(`k', `h')
    }
    matrix `bp' = `b0'
    tr_repost `bp'
    mata: st_local("r6", strofreal(max(abs(tr_Jfd * st_matrix("`V0'") * tr_Jfd' - st_matrix("`Vs'"))) / max(abs(st_matrix("`Vs'")))))
    display as text "  6b J_g vs central differences: max |J_fd V J_fd' - V_std| / max |V_std| = " %9.2e `r6' " (1e-8)"
    if missing(`r6') | `r6' >= 1e-8 {
        local ++nfail
    }
}

* 6c: a fixed rescov is standardized with a nonzero SE (it depends on Lambda, Phi through theta_jj)
capture noisily quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(e.y1*e.y4@.2)
if _rc {
    display as error "  6c the fit failed, rc " _rc
    local ++nfail
}
else {
    mata: dwlsmv_m11_std("tr_bs", "tr_Vs", "tr_Cs")
    local k6 = colnumb(tr_bs, "/cov(e.y1,e.y4)")
    local v6 = tr_bs[1, `k6']
    local s6 = tr_Vs[`k6', `k6']
    display as text "  6c fixed rescov: standardized " %9.6f `v6' ", variance " %9.2e `s6' " (> 0)"
    if missing(`k6') | missing(`v6') | missing(`s6') | `s6' <= 0 | `v6' == .2 {
        local ++nfail
    }
}

* 6d: the guard. e(b) reposted with lambda_11 = 1.2 (theta_11 < 0), then also lambda_44 = 1.2
* (both negative: the bare product is positive, the row must still be missing); the rescov row not
* touching y1 or y4 stays finite
capture noisily quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(e.y1*e.y4 e.y2*e.y5) metric(unitvariance)
if _rc {
    display as error "  6d the fit failed, rc " _rc
    local ++nfail
}
else {
    tempname b0 bp
    matrix `b0' = e(b)
    foreach w in one both {
        matrix `bp' = `b0'
        matrix `bp'[1, colnumb(`b0', "y1:F1")] = 1.2
        if "`w'" == "both" matrix `bp'[1, colnumb(`b0', "y4:F2")] = 1.2
        tr_repost `bp'
        mata: dwlsmv_m11_std("tr_bs", "tr_Vs", "tr_Cs")
        local k14 = colnumb(tr_bs, "/cov(e.y1,e.y4)")
        local k25 = colnumb(tr_bs, "/cov(e.y2,e.y5)")
        local ok = missing(tr_bs[1, `k14']) & missing(tr_Vs[`k14', `k14']) & !missing(tr_bs[1, `k25']) & !missing(tr_Vs[`k25', `k25'])
        display as text "  6d theta < 0 (`w'): g_14 = " tr_bs[1, `k14'] ", its variance " tr_Vs[`k14', `k14'] "; g_25 = " %9.6f tr_bs[1, `k25'] ": `ok'"
        if !`ok' {
            local ++nfail
        }
    }
    tr_repost `b0'
}

* ---- 7. the standardized solution against lavaan (tier 2), cells P4 and P5 ---------------------
display as text "7. standardized vs lavaan std.all (tier 2), theta-hat and SE tiers of spec 7.2"
mata:
// lavaan's std.all row -> dwlsmv's standardized name: tr_lname plus the variance rows
string scalar tr_sname(string scalar lhs, string scalar op, string scalar rhs)
{
    if (op == "~~" & lhs == rhs) {
        if (substr(lhs, 1, 1) == "f") {
            return("/var(" + tr_fl(lhs) + ")")
        }
        return("/var(e." + lhs + ")")
    }
    return(tr_lname(lhs, op, rhs))
}

// dwlsmv_m11_std on the current e() against the fixture rows of one cell; returns the failures
real scalar tr_std7(string matrix Z, string scalar cell)
{
    string matrix stp, fx
    string colvector nm
    real rowvector g
    real matrix V
    real colvector used, k
    real scalar i, bad, ra, rs, wa, ws, a, b, lse

    dwlsmv_m11_std("tr_bs7", "tr_Vs7", "tr_Cs7")
    g    = st_matrix("tr_bs7")
    V    = st_matrix("tr_Vs7")
    stp  = st_matrixcolstripe("tr_bs7")
    nm   = subinstr(stp[., 1] :+ ":" :+ stp[., 2], "/:", "/")
    fx   = select(Z, Z[., 1] :== cell)
    used = J(rows(nm), 1, 0)
    bad  = 0
    wa   = 0
    ws   = 0
    for (i = 1; i <= rows(fx); i++) {
        k = selectindex(nm :== tr_sname(fx[i, 2], fx[i, 3], fx[i, 4]))
        if (rows(k) != 1) {
            printf("{err}  7. %s: lavaan row %s %s %s has no unique dwlsmv row\n", cell, fx[i, 2], fx[i, 3], fx[i, 4])
            bad++
            continue
        }
        used[k[1]] = used[k[1]] + 1
        a   = g[k[1]]
        b   = strtoreal(fx[i, 5])
        lse = strtoreal(fx[i, 6])
        ra  = dwlsmv_gapratio(a, b, 1e-5, 1e-4)
        if (missing(ra) | ra > 1) {
            printf("{err}  7. %s: %s value %21.15g vs lavaan %s, ratio %g of the tier\n", cell, nm[k[1]], a, fx[i, 5], ra)
            bad++
        }
        else {
            wa = max((wa, ra))
        }
        if (lse == 0) {
            if (V[k[1], k[1]] != 0) {
                printf("{err}  7. %s: %s has SE 0 in lavaan, variance %g here\n", cell, nm[k[1]], V[k[1], k[1]])
                bad++
            }
        }
        else {
            if (V[k[1], k[1]] == 0) {
                printf("{err}  7. %s: %s has SE 0 here, %s in lavaan\n", cell, nm[k[1]], fx[i, 6])
                bad++
            }
            rs = dwlsmv_gapratio(sqrt(V[k[1], k[1]]), lse, 1e-8, 1e-5)
            if (missing(rs) | rs > 1) {
                printf("{err}  7. %s: %s SE %21.15g vs lavaan %s, ratio %g of the tier\n", cell, nm[k[1]], sqrt(V[k[1], k[1]]), fx[i, 6], rs)
                bad++
            }
            else {
                ws = max((ws, rs))
            }
        }
    }
    if (any(used :!= 1) | rows(fx) != rows(nm)) {
        printf("{err}  7. %s: %f lavaan rows, %f dwlsmv rows, %f matched exactly once\n", cell, rows(fx), rows(nm), sum(used :== 1))
        bad++
    }
    printf("{txt}  7. %s: %f rows matched of %f; worst value ratio %8.2e of the theta-hat tier, worst SE ratio %8.2e of the SE tier\n",
           cell, sum(used :== 1), rows(nm), wa, ws)
    return(bad)
}
end
foreach c7 in P4 P5 {
    local met = cond("`c7'" == "P4", "metric(unitvariance)", "")
    capture noisily quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), cov(e.y1*e.y4 e.y2*e.y5 e.y3*e.y6) `met'
    if _rc {
        display as error "  7. `c7': the fit failed, rc " _rc
        local ++nfail
        continue
    }
    mata: st_local("t7", strofreal(tr_std7(TRR_Z, "`c7'")))
    local nfail = `nfail' + `t7'
}

adopath - "`here'/src/ado"
adopath - "`here'/build"

if `nfail' {
    display as error _n "test_translate_rescov: `nfail' failure(s)"
    exit 9
}
display as result "test_translate_rescov: cov(e.ya*e.yb) translates to one rescov line (earlier indicator first, @v fixed, @0 no row), the refusals are rc 198 with their own messages, cell P4 matches lavaan at the theta-hat and SE tiers, a fixed rescov is constrained, recovery carries ptype 10 unchanged, standardized shows the residual correlation, and the standardized solution matches lavaan on P4 and P5 at the theta-hat and SE tiers"
exit 0
