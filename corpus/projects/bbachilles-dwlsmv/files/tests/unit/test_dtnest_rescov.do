*! DIFFTEST nesting at G = 1 when a residual covariance (ptype 10, surface
*! cov(e.ya*e.yb)) is free in H1 and absent or fixed in H0 (residual-covariance
*! package section 9; coverage gap B3 of the step 6 review).
*!
*! Drafted 2026-11-27 by a read-only agent; first run green 2026-11-27,
*! StataMP 16.1, unchanged from the draft.
*!
*! Rule under test: spec Module 12 check 8 (spec 4425-4430) with the absent-row
*! default of spec 1323-1325 (ptype 10 absent reads 0). dwlsmv_dtnest has no
*! ptype 10 code; it reads 0 because the type is not 6 (dwlsmv_dtnest.mata:100).
*!
*! Part 1, Mata level: hand-written canonical texts, two steps per case.
*!   PRECONDITION  dwls_identify() accepts both texts (rc 0), otherwise a test
*!                 design failure, not a finding about dwlsmv_dtnest.
*!   CHECK         dwlsmv_dtnest(): rc 0 and the returned d, or rc 3498 exactly.
*! Base text: two factors, three indicators each, unit variance, psi F2 F1 free,
*! all indicators 3 categories. A = rescov y1 y4, B = y2 y5, C = y3 y6.
*!   1  (A,B) in (A,B,C)                                     d 1
*!   2  () in (A,B,C)                                        d 3
*!   3  H0 has C fixed 0 (row present), H1 frees C           d 1
*!   4  H0 has no C row, H1 has C fixed 0 plus B free        d 1  (absent = fixed 0)
*!   5  H0 has C fixed 0.2, H1 frees C                       d 1  (restriction, any value)
*!   6  H0's B carries a start 0.1, H1's does not            d 1  (start never read)
*!   7  H0 spells the pair "rescov y4 y1", H1 "rescov y1 y4"  d 1
*!   16 C fixed 0.2 in both, B freed in H1                   d 1
*!   Refused, rc 3498 exactly:
*!   8  reversed 1; 9 H0 = (A,B,C), H1 = (A,B,C fixed 0) (free in H0, fixed 0 in H1)
*!   10 absent in H0, fixed 0.2 in H1 (B freed too, d 1)
*!   11 C fixed 0.2 in H0, absent in H1 (B freed in H1, d 1)
*!   12 C fixed 0.2 against 0.3 (B freed in H1, d 1)
*!   13 (A) against (B): equal counts, different pair
*!   14 identical models, d 0; 15 case 1 with H1's df shifted by 2
*!   17 B free in H0, fixed 0 in H1, d 1 through two freed cross-loadings
*!      lambda F1 y4 and F2 y1 (one alone gave d 0, so rule d < 1 refused it
*!      first and M4 survived): only the free-in-H0/fixed-in-H1 rule refuses it.
*!
*! Part 2, front end (difftest), cell P4's data and structure (rescov_long.csv,
*!   (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), metric(unitvariance)):
*!   h0 = cov(e.y1*e.y4 e.y2*e.y5), h1 = P4's three, hz = none, hfx = y3*y6@.2,
*!   hat0 = h0's text with a third pair @0 (no row is written), hA, hB = one
*!   different pair each.
*!   2a difftest h0 h1: d 1, status tested, T_d3 finite and >= 0, p in [0,1],
*!      d equals the e(df_T3) difference
*!   2b difftest hz h1: d 3
*!   2c difftest h1 h0 (reversed) is SORTED, not refused (check 9): same steps
*!      and row names h0:h1 as 2a
*!   2d hat0 posts the same e(canon) as h0 and reproduces 2a
*!   2e difftest hfx h1: d 1 (fixed nonzero in H0, free in H1)
*!   2f difftest hA hB refused, rc 3498, "dwlsmv check 8" printed
*!
*! MUTANTS (each must turn this file red; apply in a scratch worktree):
*!   M1 dwlsmv_dtnest.mata:100  absent default: t == 6 ? 1 : (t == 10 ? 1 : 0)
*!      kills case 4
*!   M2 dwlsmv_dtnest.mata:361  `if (v0 != v1)` -> `if (0)`   kills 11, 12
*!   M3 dwlsmv_dtnest.mata:382  H1-only fixed rows not compared with the default
*!      (`if (v1 != ...)` -> `if (0)`)                         kills 10
*!   M4 dwlsmv_dtnest.mata:334  `par1.free[j] == 0` -> `0`   kills 17
*!   M5 dwlsmv_dtnest.mata:412  `d < 1` -> `d < 0`            kills 14, 2f
*!   M6 dwlsmv_dtnest.mata:418  df comparison removed          kills 15
*!   M7 dwlsmv_dtchain.mata: the sort by par.npar removed      kills 2c
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

quietly do tools/build_mlib.do
quietly do tests/dwlsmv_assert.mata
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

mata:

string scalar tn_join(string rowvector lines)
{
    string scalar s
    real scalar i

    s = ""
    for (i = 1; i <= cols(lines); i++) {
        s = s + lines[i] + char(10)
    }
    return(s)
}

string rowvector tn_base()
{
    return(("factor F1 F2", "ind y1 y2 y3 y4 y5 y6",
            "lambda F1 y1 free", "lambda F1 y2 free", "lambda F1 y3 free",
            "lambda F2 y4 free", "lambda F2 y5 free", "lambda F2 y6 free",
            "metric unitvariance F1", "metric unitvariance F2",
            "psi F2 F1 free"))
}

// The lines added to the base for case id; side 0 = H0, 1 = H1.
string rowvector tn_x(real scalar id, real scalar side)
{
    string scalar A, B, Bs, C, C0, C2, C3, X

    A  = "rescov y1 y4 free"
    B  = "rescov y2 y5 free"
    Bs = "rescov y2 y5 free 0.1"
    C  = "rescov y3 y6 free"
    C0 = "rescov y3 y6 fixed 0"
    C2 = "rescov y3 y6 fixed 0.2"
    C3 = "rescov y3 y6 fixed 0.3"
    X  = "lambda F1 y4 free"

    if (id == 1 | id == 15) {
        if (side == 0) {
            return((A, B))
        }
        return((A, B, C))
    }
    if (id == 2) {
        if (side == 0) {
            return(J(1, 0, ""))
        }
        return((A, B, C))
    }
    if (id == 3) {
        if (side == 0) {
            return((A, B, C0))
        }
        return((A, B, C))
    }
    if (id == 4) {
        if (side == 0) {
            return((A))
        }
        return((A, B, C0))
    }
    if (id == 5) {
        if (side == 0) {
            return((A, B, C2))
        }
        return((A, B, C))
    }
    if (id == 6) {
        if (side == 0) {
            return((A, Bs))
        }
        return((A, B, C))
    }
    if (id == 7) {
        if (side == 0) {
            return(("rescov y4 y1 free"))
        }
        return((A, B))
    }
    if (id == 8) {
        if (side == 0) {
            return((A, B, C))
        }
        return((A, B))
    }
    if (id == 9) {
        if (side == 0) {
            return((A, B, C))
        }
        return((A, B, C0))
    }
    if (id == 10) {
        if (side == 0) {
            return((A))
        }
        return((A, B, C2))
    }
    if (id == 11) {
        if (side == 0) {
            return((A, C2))
        }
        return((A, B))
    }
    if (id == 12) {
        if (side == 0) {
            return((A, C2))
        }
        return((A, B, C3))
    }
    if (id == 13) {
        if (side == 0) {
            return((A))
        }
        return((B))
    }
    if (id == 14) {
        return((A, B))
    }
    if (id == 16) {
        if (side == 0) {
            return((A, C2))
        }
        return((A, B, C2))
    }
    if (id == 17) {
        if (side == 0) {
            return((A, B))
        }
        return((A, "rescov y2 y5 fixed 0", X, "lambda F2 y1 free"))
    }
    _error("test_dtnest_rescov: unknown case id")
    return(J(1, 0, ""))
}

// (df shift added to H1's df, wanted rc, wanted d) per case id
real rowvector tn_num(real scalar id)
{
    if (id == 1)  return((0, 0, 1))
    if (id == 2)  return((0, 0, 3))
    if (id == 3)  return((0, 0, 1))
    if (id == 4)  return((0, 0, 1))
    if (id == 5)  return((0, 0, 1))
    if (id == 6)  return((0, 0, 1))
    if (id == 7)  return((0, 0, 1))
    if (id == 16) return((0, 0, 1))
    if (id == 15) return((2, 3498, .))
    return((0, 3498, .))
}

string scalar tn_why(real scalar id)
{
    string rowvector w

    w = ("1 (A,B) in (A,B,C)",
         "2 no rescov in (A,B,C), d 3",
         "3 C fixed 0 (row present) in H0, free in H1",
         "4 C absent in H0, C fixed 0 in H1 (B freed)",
         "5 C fixed 0.2 in H0, free in H1",
         "6 B start differs, never read",
         "7 pair spelled y4 y1 in H0, y1 y4 in H1",
         "8 reversed case 1",
         "9 C free in H0, fixed 0 in H1",
         "10 C absent in H0, fixed 0.2 in H1",
         "11 C fixed 0.2 in H0, absent in H1",
         "12 C fixed 0.2 against 0.3",
         "13 (A) against (B), equal counts",
         "14 identical models, d 0",
         "15 case 1, df difference disagrees",
         "16 C fixed 0.2 in both, B freed",
         "17 B free in H0, fixed 0 in H1, d 1 via cross-loading")
    return(w[id])
}

// structs stay inside functions
void tn_ident(real scalar id)
{
    struct dwlsmv_parmap  scalar p0, p1
    struct dwlsmv_statmap scalar m

    m  = dwlsmv_statmap_build(J(6, 1, 3))
    p0 = dwls_identify(tn_join((tn_base(), tn_x(id, 0))), m)
    p1 = dwls_identify(tn_join((tn_base(), tn_x(id, 1))), m)
}

real scalar tn_run(real scalar id)
{
    struct dwlsmv_parmap  scalar p0, p1
    struct dwlsmv_statmap scalar m
    real rowvector num

    num = tn_num(id)
    m   = dwlsmv_statmap_build(J(6, 1, 3))
    p0  = dwls_identify(tn_join((tn_base(), tn_x(id, 0))), m)
    p1  = dwls_identify(tn_join((tn_base(), tn_x(id, 1))), m)
    return(dwlsmv_dtnest(p0, p1, m.D - p0.npar, m.D - p1.npar + num[1], "H0", "H1"))
}

// 1 if the call leaves both tables as they were (case 5)
real scalar tn_unchanged(real scalar id)
{
    struct dwlsmv_parmap  scalar p0, p1
    struct dwlsmv_statmap scalar m
    real colvector v0, f0, v1, f1
    real scalar d

    m  = dwlsmv_statmap_build(J(6, 1, 3))
    p0 = dwls_identify(tn_join((tn_base(), tn_x(id, 0))), m)
    p1 = dwls_identify(tn_join((tn_base(), tn_x(id, 1))), m)
    v0 = p0.value
    f0 = p0.free
    v1 = p1.value
    f1 = p1.free
    d  = dwlsmv_dtnest(p0, p1, m.D - p0.npar, m.D - p1.npar, "H0", "H1")
    return(v0 == p0.value & f0 == p0.free & v1 == p1.value & f1 == p1.free)
}

end

local nfail 0
local npre  0
local ncase 17

* ---- Part 1: dwlsmv_dtnest on hand-written canonical tables --------------------
display as text "Part 1. dwlsmv_dtnest, ptype 10 rows"
forvalues i = 1/`ncase' {
    mata: st_local("why", tn_why(`i'))
    mata: st_local("want", strofreal(tn_num(`i')[2]))
    mata: st_local("wantd", strofreal(tn_num(`i')[3]))

    capture noisily mata: tn_ident(`i')
    local rc = _rc
    if `rc' {
        display as error "    case `i' PRECONDITION FAILED (dwls_identify rc `rc'): `why'"
        local ++npre
        continue
    }
    local dgot .
    capture noisily mata: st_local("dgot", strofreal(tn_run(`i')))
    local rc = _rc
    if `rc' == `want' & (`want' != 0 | "`dgot'" == "`wantd'") {
        display as text "    case `i' (rc `rc', d `dgot', as required): `why'"
    }
    else {
        display as error "    case `i' FAILED with rc `rc' and d `dgot', wanted rc `want' and d `wantd': `why'"
        local ++nfail
    }
}

mata: st_local("same", strofreal(tn_unchanged(5)))
if `same' != 1 {
    display as error "    dwlsmv_dtnest() modified a parameter table it was given"
    local ++nfail
}

* ---- Part 2: difftest end to end, P4's data and structure ----------------------
display as text "Part 2. difftest, rescov free in H1, absent or fixed in H0"

capture program drop tdr_refuse
program tdr_refuse
    args lbl cmd msg
    tempfile lg
    capture log close tdr
    quietly log using "`lg'", text replace name(tdr)
    capture noisily `cmd'
    local rc = _rc
    quietly log close tdr
    mata: st_local("hit", strofreal(strpos(invtokens(cat(st_local("lg"))'), st_local("msg")) > 0))
    if `rc' != 3498 | !`hit' {
        display as error "2f FAILED (`lbl'): rc `rc'; message '`msg'' printed: `hit'"
        c_local bad 1
    }
    else {
        c_local bad 0
    }
end

import delimited using "fixtures/data/rescov_long.csv", clear varnames(1) ///
    delimiters(",") stringcols(_all)
quietly destring y*, replace

local mA (F1 -> y1 y2 y3) (F2 -> y4 y5 y6)

quietly dwlsmv `mA', cov(e.y1*e.y4 e.y2*e.y5) metric(unitvariance)
estimates store h0
local c0 `"`e(canon)'"'
local df0 = e(df_T3)
quietly dwlsmv `mA', cov(e.y1*e.y4 e.y2*e.y5 e.y3*e.y6) metric(unitvariance)
estimates store h1
local df1 = e(df_T3)
quietly dwlsmv `mA', metric(unitvariance)
estimates store hz
quietly dwlsmv `mA', cov(e.y1*e.y4 e.y2*e.y5 e.y3*e.y6@.2) metric(unitvariance)
estimates store hfx
quietly dwlsmv `mA', cov(e.y1*e.y4 e.y2*e.y5 e.y3*e.y6@0) metric(unitvariance)
estimates store hat0
local cat0 `"`e(canon)'"'
quietly dwlsmv `mA', cov(e.y1*e.y4) metric(unitvariance)
estimates store hA
quietly dwlsmv `mA', cov(e.y2*e.y5) metric(unitvariance)
estimates store hB

* 2a
capture noisily quietly difftest h0 h1
local rc = _rc
matrix S2a = r(steps)
if `rc' | S2a[1, 1] != 1 | S2a[1, 6] != 1 | missing(S2a[1, 2]) | missing(S2a[1, 3]) {
    display as error "2a FAILED: rc `rc', d " S2a[1, 1] ", status " S2a[1, 6] ", T_d3 " S2a[1, 2]
    local ++nfail
}
else if S2a[1, 2] < 0 | S2a[1, 3] < 0 | S2a[1, 3] > 1 | `df0' - `df1' != 1 {
    display as error "2a FAILED: T_d3 " S2a[1, 2] ", p " S2a[1, 3] ", df difference " `df0' - `df1'
    local ++nfail
}
else {
    display as text "2a ok: d 1, T_d3 " S2a[1, 2] ", p " S2a[1, 3]
}

* 2b
capture noisily quietly difftest hz h1
local rc = _rc
matrix S2b = r(steps)
if `rc' | S2b[1, 1] != 3 | missing(S2b[1, 2]) | S2b[1, 2] < 0 {
    display as error "2b FAILED: rc `rc', d " S2b[1, 1] ", T_d3 " S2b[1, 2]
    local ++nfail
}
else {
    display as text "2b ok: d 3, T_d3 " S2b[1, 2]
}

* 2c
capture noisily quietly difftest h1 h0
local rc = _rc
matrix S2c = r(steps)
local rs : rowfullnames S2c
if `rc' | "`rs'" != "h0:h1" | S2c[1, 1] != 1 | reldif(S2c[1, 2], S2a[1, 2]) > 1e-12 | reldif(S2c[1, 3], S2a[1, 3]) > 1e-12 {
    display as error "2c FAILED: rc `rc', steps `rs', d " S2c[1, 1] ", T_d3 " S2c[1, 2] " vs " S2a[1, 2]
    local ++nfail
}
else {
    display as text "2c ok: reversed call is sorted to h0:h1, same statistic"
}

* 2d
if `"`c0'"' != `"`cat0'"' {
    display as error "2d FAILED: cov(e.y3*e.y6@0) did not leave e(canon) as h0's"
    display as error "    h0:   `c0'"
    display as error "    hat0: `cat0'"
    local ++nfail
}
else {
    capture noisily quietly difftest hat0 h1
    local rc = _rc
    matrix S2d = r(steps)
    if `rc' | S2d[1, 1] != 1 | reldif(S2d[1, 2], S2a[1, 2]) > 1e-10 {
        display as error "2d FAILED: rc `rc', d " S2d[1, 1] ", T_d3 " S2d[1, 2] " vs " S2a[1, 2]
        local ++nfail
    }
    else {
        display as text "2d ok: @0 writes no row and tests as the absent case"
    }
}

* 2e
capture noisily quietly difftest hfx h1
local rc = _rc
matrix S2e = r(steps)
if `rc' | S2e[1, 1] != 1 | (S2e[1, 6] != 1 & S2e[1, 6] != 2) {
    display as error "2e FAILED: rc `rc', d " S2e[1, 1] ", status " S2e[1, 6]
    local ++nfail
}
else if S2e[1, 6] == 1 & (missing(S2e[1, 2]) | S2e[1, 2] < 0) {
    display as error "2e FAILED: T_d3 " S2e[1, 2]
    local ++nfail
}
else {
    display as text "2e ok: fixed nonzero in H0, free in H1, d 1, status " S2e[1, 6]
}

* 2f
tdr_refuse "different pair, equal counts" "difftest hA hB" "dwlsmv check 8"
if `bad' {
    local ++nfail
}
else {
    display as text "2f ok: refused at rc 3498 by check 8"
}

if `npre' > 0 {
    display as error "test_dtnest_rescov: `npre' precondition failure(s); test-design problem"
    exit 9
}
if `nfail' > 0 {
    display as error "test_dtnest_rescov: `nfail' check(s) failed"
    exit 9
}
display as result "test_dtnest_rescov: a rescov free in H1 and absent or fixed in H0 is nested (d 1 and d 3), reversed order is refused at rc 3498 by dwlsmv_dtnest and sorted by difftest, absent equals fixed 0, a nonzero fixed H0 value is accepted, and every non-nested ptype 10 pair is refused at rc 3498"
