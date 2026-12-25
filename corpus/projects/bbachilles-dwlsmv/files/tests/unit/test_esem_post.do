*! Drafted by a read-only agent (release C, session 14, unit C6, part B); executed under StataMP 18 by the main
*! session 2026-12-07. The first run failed in four test-code places (the stub could not shadow the library function
*! before a mata drop; a transpose quote inside an inline expression macro; e(Cns)'s stripe equation is _Cns; test needs (_b[/cov(F1,G)]=0)
*! because of the comma), fixed; the second run passes.
*!
*! Release C, unit C6: the ADO wiring of the ESEM rotation. dwlsmv itself fits each C4 case (fixtures/data/esem_*.csv)
*! with efa() and the e() names of Gate C (spec section 5 Module 12, Release C Gate C conventions): e(rot), e(n_efa),
*! the per-block locals and matrices, release A's names as aliases of block 1, the joint e(V), e(Cns) for the fixed
*! outside parameters, the Wald test through Stata's own `test`, the code-6 (chart) path, and the display of the
*! outside parameters. The Mata routines (dwlsmv_m11_efa_rotate, dwlsmv_m11_efa_se) are tested by test_esem_rotate.do
*! and part A's test; this file tests what dwlsmv.ado does with them.
*!
*! Checks:
*!   0  skip (exit 8) when the rotation routine is absent, or the ado still carries the interim refusal
*!   1  the status paths of dwlsmv_m11_efa_se(), through a STUB of that function defined in this session (codes
*!      1 2 3 6 -> nose 3 4 5 6; no e(V), no e(Cns); T3 and fit indices posted; the code-6 note names the anchor items,
*!      says nothing of "unidentified", "not identified" or "wrong"; every other code keeps release A's reasons).
*!      The stub is dropped before check 2. Code 6 is not constructed from data: a recorded coverage gap of the
*!      fit-time path through the real routine (the brief for part A owns its constructed points).
*!   2  the six C4 cases, metric(unitvariance): e() names and content; aliases equal block 1 exactly; e(rot) layout;
*!      nose 0 and e(V) posted, symmetric, with e(b)'s stripe; e(b) equal to the Mata route's rotated e(b) (test_esem_rotate
*!      style, mreldif 1e-8, the precedent of that file's check 2; exact equality is reported); no block variance in
*!      e(b); e(Cns) rows exactly the fixed outside variances (value 1, zero V rows and columns); `test` on the paths (or
*!      the covariances) of the block with the outside factor: r(df) and r(chi2) equal to the Mata quadratic form
*!      from e(b), e(V) at 1e-10 relative; the same quadratic form from lavaan's and Mplus's fixtures as a REPORTED
*!      diagnostic (not a pass criterion, not counted)
*!   3  metric(marker), the default: the outside factor's marker is a fixed row (e(Cns), zero V row), the block stays at
*!      unit variance, e(metric) marker, the header says so
*!   4  release A: a pure block posts every release A name, no e(Cns), e(metric) unitvariance whatever metric() says,
*!      e(rot_nose) absent, e(n_efa) 1
*!   5  display: the outside parameters are printed for a block inside a larger model and not for a pure block
*!
*! Tolerances, fixed before any run (2026-12-07, the agent's proposal, open to the main session's veto):
*!   Wald chi2 against the quadratic form of e(b), e(V)   1e-10 relative (one linear-algebra path, two implementations)
*!   e(b) against the Mata route                         mreldif 1e-8 (test_esem_rotate.do check 2's precedent)
*!   e(V) symmetry                                       mreldif 1e-12
*!   aliases, locals, names, e(rot) entries               exact
*!   diagnostic against lavaan and Mplus                  1e-3 relative on chi2, REPORTED ONLY (nothing in the spec fixes
*!                                                        a Wald tolerance; the SE row of 7.2 is 1e-5 on SEs; chosen
*!                                                        before measuring, not decided, and never counted as a failure)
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

scalar tp_nf = 0

* ---- 0. skips ---------------------------------------------------------------------------------------
capture mata: mata which dwlsmv_m11_efa_rotate()
if _rc {
    display as text "test_esem_post: dwlsmv_m11_efa_rotate() is absent; skipped"
    adopath - "`here'/src/ado"
    adopath - "`here'/build"
    exit 8
}
capture mata: mata which dwlsmv_m11_efa_se()
if _rc {
    display as text "test_esem_post: dwlsmv_m11_efa_se() is absent; skipped"
    adopath - "`here'/src/ado"
    adopath - "`here'/build"
    exit 8
}

* ---- helpers ------------------------------------------------------------------------------------------
capture program drop tp_ck
program tp_ck
    args lbl ok
    if "`ok'" == "1" {
        display as text "  `lbl': ok"
    }
    else {
        display as error "  `lbl': FAILED"
        scalar tp_nf = scalar(tp_nf) + 1
    }
end

* whether the file holds the phrase: c_local tp_found
capture program drop tp_has
program tp_has
    args lg phrase
    mata: st_local("tpf", strofreal(strpos(invtokens(cat(st_local("lg"))', " "), st_local("phrase")) > 0))
    c_local tp_found `tpf'
end

* reference fixtures, read before any data replace them (stringcols, comma, strtoreal)
import delimited using "fixtures/expected/lavaan_esem.csv", clear varnames(1) delimiters(",") stringcols(_all)
mata: TP_LEC = st_sdata(., "case")
mata: TP_LEQ = st_sdata(., "quantity")
mata: TP_LEL = st_sdata(., "label")
mata: TP_LEV = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/lavaan_esem_vcov.csv", clear varnames(1) delimiters(",") stringcols(_all)
mata: TP_LVC = st_sdata(., "case")
mata: TP_LVR = st_sdata(., "row")
mata: TP_LVK = st_sdata(., "col")
mata: TP_LVV = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/mplus_esem.csv", clear varnames(1) delimiters(",") stringcols(_all)
mata: TP_MEC = st_sdata(., "case")
mata: TP_MEQ = st_sdata(., "quantity")
mata: TP_MEL = st_sdata(., "label")
mata: TP_MEV = strtoreal(st_sdata(., "value"))
import delimited using "fixtures/expected/mplus_esem_vcov.csv", clear varnames(1) delimiters(",") stringcols(_all)
mata: TP_MVC = st_sdata(., "case")
mata: TP_MVR = st_sdata(., "row")
mata: TP_MVK = st_sdata(., "col")
mata: TP_MVV = strtoreal(st_sdata(., "value"))

mata:

// the column of a stripe with the given (equation, name), 0 if none or more than one
real scalar tp_pos(string matrix stp, string scalar eq, string scalar nm)
{
    real colvector k

    k = selectindex((stp[., 1] :== eq) :& (stp[., 2] :== nm))
    if (rows(k) != 1) {
        return(0)
    }
    return(k)
}

// the Wald quadratic form b' V^-1 b of the named parameters of e(b), e(V): a different code path from `test`
real scalar tp_quad(string rowvector eqs, string rowvector nms)
{
    real rowvector b, ix
    real matrix V
    string matrix stp
    real scalar i, j

    b   = st_matrix("e(b)")
    V   = st_matrix("e(V)")
    stp = st_matrixcolstripe("e(b)")
    ix  = J(1, cols(eqs), 0)
    for (i = 1; i <= cols(eqs); i++) {
        j = tp_pos(stp, eqs[i], nms[i])
        if (j == 0) {
            return(.)
        }
        ix[i] = j
    }
    return(b[ix] * luinv(V[ix, ix]) * b[ix]')
}

// the same quadratic form from a reference fixture (est rows and the vcov, lower triangle in either order)
real scalar tp_refquad(string colvector ec, string colvector eq, string colvector el, real colvector ev,
                       string colvector vc, string colvector vr, string colvector vk, real colvector vv,
                       string scalar cs, string rowvector labs)
{
    real scalar n, i, j
    real colvector k
    real rowvector b
    real matrix V

    n = cols(labs)
    b = J(1, n, .)
    V = J(n, n, .)
    for (i = 1; i <= n; i++) {
        k = selectindex((ec :== cs) :& (eq :== "est") :& (el :== labs[i]))
        if (rows(k) != 1) {
            return(.)
        }
        b[i] = ev[k]
        for (j = 1; j <= i; j++) {
            k = selectindex((vc :== cs) :& (((vr :== labs[i]) :& (vk :== labs[j])) :| ((vr :== labs[j]) :& (vk :== labs[i]))))
            if (rows(k) != 1) {
                return(.)
            }
            V[i, j] = vv[k]
            V[j, i] = vv[k]
        }
    }
    return(b * luinv(V) * b')
}

// the Mata route's rotated e(b) of one case (test_esem_rotate.do's tr_fit and the rotation call), at unit variance:
// canon is _dwlsmv_translate's text; fills the Stata matrix nbn; returns 0 on success
real scalar tp_mpath(string scalar canon, string scalar efalist, real scalar K, string scalar nbn)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit    scalar fit
    string rowvector lines, ind, fac
    string matrix stp
    string scalar out
    real matrix Y
    real colvector endo
    real rowvector bvec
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
        printf("{err}  tp_mpath: refused or efamsg not set: '%s'\n", st_local("efamsg"))
        return(1)
    }
    par = dwls_identify(subinstr(out, ";", char(10)), st.map)
    fit = dwls_fit(st, par)
    if (fit.converged != 1) {
        printf("{err}  tp_mpath: dwls_fit() did not converge\n")
        return(1)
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
    st_matrix("tp_b0", bvec)
    st_matrixcolstripe("tp_b0", stp)
    dwlsmv_m11_efa_rotate("tp_b0", out, "", "", nbn, "tp_lam0", "tp_phi0", efalist)
    return(0)
}

// e(Cns) against e(b), e(V): rows are exactly the columns with an exact zero V row and column, each a unit vector
// with the parameter's value last, stripe e(b)'s plus ("", "_r"); and those columns are exactly the expected
// ones (equation, name, value). Returns the number of failures.
real scalar tp_cns(string rowvector eqs, string rowvector nms, real rowvector vals)
{
    real matrix C, V
    real rowvector b
    real colvector z, d
    string matrix stp, cst
    real scalar nf, i, j, k

    nf  = 0
    b   = st_matrix("e(b)")
    V   = st_matrix("e(V)")
    stp = st_matrixcolstripe("e(b)")
    C   = st_matrix("e(Cns)")
    cst = st_matrixcolstripe("e(Cns)")
    k   = cols(b)
    d   = diagonal(V)
    z   = selectindex(d :== 0)
    if (rows(C) != rows(z) | cols(C) != k + 1) {
        printf("{err}  tp_cns: e(Cns) is %g x %g, %g zero V diagonals, %g parameters\n", rows(C), cols(C), rows(z), k)
        return(1)
    }
    if (rows(cst) != k + 1 | any(cst[1::k, .] :!= stp) | cst[k + 1, 1] != "_Cns" | cst[k + 1, 2] != "_r") {
        printf("{err}  tp_cns: the column stripe of e(Cns) is not e(b)'s plus _r\n")
        nf++
    }
    for (i = 1; i <= rows(C); i++) {
        j = z[i]
        if (any(C[i, 1..k] :!= e(j, k)) | C[i, k + 1] != b[j]) {
            printf("{err}  tp_cns: row %g of e(Cns) is not the unit vector of column %g with its value\n", i, j)
            nf++
        }
        if (any(V[j, .] :!= 0) | any(V[., j] :!= 0)) {
            printf("{err}  tp_cns: V row or column %g is not all zero\n", j)
            nf++
        }
    }
    if (cols(eqs) != rows(z)) {
        printf("{err}  tp_cns: %g fixed columns, %g expected\n", rows(z), cols(eqs))
        nf++
    }
    for (i = 1; i <= cols(eqs); i++) {
        j = tp_pos(stp, eqs[i], nms[i])
        if (j == 0) {
            printf("{err}  tp_cns: expected fixed column %s:%s is not in e(b)\n", eqs[i], nms[i])
            nf++
        }
        else if (!anyof(z, j)) {
            printf("{err}  tp_cns: %s:%s is not a fixed column\n", eqs[i], nms[i])
            nf++
        }
        else if (b[j] != vals[i]) {
            printf("{err}  tp_cns: %s:%s is %g, expected %g\n", eqs[i], nms[i], b[j], vals[i])
            nf++
        }
    }
    return(nf)
}

end

* ---- 0b. a probe of the interim refusal: an unpatched ado exits 198 here, which is a skip, not a failure
import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
capture quietly dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2) metric(unitvariance)
if _rc == 198 {
    display as text "test_esem_post: dwlsmv still refuses a block inside a larger model (rc 198); skipped"
    adopath - "`here'/src/ado"
    adopath - "`here'/build"
    exit 8
}

* ---- 1. the status paths, through a stub of dwlsmv_m11_efa_se() --------------------------------------------
* The stub masks the library function for this section only (a function in memory is found before the library).
* It returns TP_STUBRC and leaves rot_cond missing; code 6 also sets rot_anchors (unused by the ado, which derives the
* anchors from e(efa_items_b1)). If the definition itself fails, that is a failure of this section, reported.
display as text "1. status paths of dwlsmv_m11_efa_se() through a stub: nose 3 4 5 6, no e(V), no e(Cns)"
mata: TP_STUBRC = 0
tempname fh
tempfile stubf
file open `fh' using "`stubf'", write text replace
file write `fh' `"mata:"' _n
file write `fh' `"real scalar dwlsmv_m11_efa_se(string scalar bn, string scalar vn, string scalar canon, string scalar rbn, string scalar lamn, string scalar phin, string scalar vrn, string scalar efalist)"' _n
file write `fh' `"{"' _n
file write `fh' `"    external real scalar TP_STUBRC"' _n
file write `fh' `"    if (TP_STUBRC == 1 | TP_STUBRC == 2) {"' _n
file write `fh' `"        st_local("rot_cond", "")"' _n
file write `fh' `"    }"' _n
file write `fh' `"    else {"' _n
file write `fh' `"        st_local("rot_cond", ".")"' _n
file write `fh' `"    }"' _n
file write `fh' `"    if (TP_STUBRC == 6) {"' _n
file write `fh' `"        st_local("rot_anchors", "y1 y2")"' _n
file write `fh' `"    }"' _n
file write `fh' `"    return(TP_STUBRC)"' _n
file write `fh' `"}"' _n
file write `fh' `"end"' _n
file close `fh'
capture mata: mata drop dwlsmv_m11_efa_se()
capture noisily do "`stubf'"
local stubok = (_rc == 0)

import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
local k 0
foreach pair in "1 3 rank" "2 4 critical" "3 5 acov" "6 6 chart" {
    local ++k
    gettoken sc rest : pair
    gettoken nc word : rest
    local word = strtrim("`word'")
    mata: TP_STUBRC = `sc'
    tempfile lg`k'
    quietly log using "`lg`k''", text replace name(tplog)
    capture noisily dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
    local rc = _rc
    quietly log close tplog
    tp_ck "1.`k' stub status `sc': the fit completes (rc `rc')" `=(`rc' == 0)'
    if `rc' continue
    tempname R
    matrix `R' = e(rot)
    tp_ck "1.`k' e(rot)[1,nose] == `nc'" `=(`R'[1, 10] == `nc')'
    tp_ck "1.`k' e(rot_nose) == `word'" `=("`e(rot_nose)'" == "`word'")'
    capture confirm matrix e(V)
    tp_ck "1.`k' no e(V) (rc 111)" `=(_rc == 111)'
    local emats : e(matrices)
    tp_ck "1.`k' no e(Cns)" `=(`: list posof "Cns" in emats' == 0)'
    tp_ck "1.`k' e(b) posted, properties b eigen" `=("`e(properties)'" == "b eigen")'
    tp_ck "1.`k' T3 and the fit indices posted" `=(e(T3) < . & e(rmsea_s) < . & e(cfi_s) < . & e(tli_s) < .)'
    tp_ck "1.`k' e(rot)[1,cond] missing (stub left it missing)" `=missing(`R'[1, 9])'
    local es : e(scalars)
    tp_ck "1.`k' e(rot_cond) not posted" `=(`: list posof "rot_cond" in es' == 0)'
    tp_has "`lg`k''" "No standard errors are reported for the rotated estimates"
    tp_ck "1.`k' the header says no standard errors" `=(`tp_found' == 1)'
    if `sc' == 6 {
        tp_has "`lg`k''" "echelon chart"
        tp_ck "1.6 the note names the chart" `=(`tp_found' == 1)'
        tp_has "`lg`k''" "anchored at the items y1 y2"
        tp_ck "1.6 the note names the anchor items y1 y2" `=(`tp_found' == 1)'
        foreach bad in "unidentified" "not identified" "wrong" "Reason:" {
            tp_has "`lg`k''" "`bad'"
            tp_ck "1.6 the note does not contain '`bad''" `=(`tp_found' == 0)'
        }
    }
    else {
        tp_has "`lg`k''" "Reason:"
        tp_ck "1.`k' release A's reason line is kept" `=(`tp_found' == 1)'
    }
}
* session 15 (C6 review, gap 6; mutant C6-M47): a status the routine does not define (4, 5, 7) is an internal
* error, rc 3498, never a silent posting
foreach sc in 4 5 7 {
    mata: TP_STUBRC = `sc'
    capture noisily dwlsmv (F1 F2 -> y1-y6), efa(F1 F2)
    local rc = _rc
    tp_ck "1.u stub status `sc' (undefined): internal error rc 3498 (rc `rc')" `=(`rc' == 3498)'
}
tp_ck "1.0 the stub could be defined over the library function" `stubok'
capture noisily mata: mata drop dwlsmv_m11_efa_se()
mata: mata mlib index

* ---- one C4 case through dwlsmv ----------------------------------------------------------------------------
* args: case, K, block, model, sem options, metric, block items, fixed rows ("/" equation, names, then values),
*       the Wald parameters (eq:name ...), lavaan's labels of them
capture program drop tp_case
program tp_case
    args c K blk model opts mt items fixnm fixval wald labs
    import delimited using "fixtures/data/esem_`c'.csv", clear varnames(1) delimiters(",")
    * the Mata route first: _dwlsmv_translate runs sem noestimate and replaces e()
    capture noisily _dwlsmv_translate , paths(`model') semopts(`opts') metric(unitvariance) efa(`blk')
    if _rc {
        tp_ck "`c': _dwlsmv_translate (rc `=_rc')" 0
        exit
    }
    local canon `"`r(canon)'"'
    capture matrix drop tp_nb
    capture noisily mata: st_local("mpe", strofreal(tp_mpath(st_local("canon"), "`blk'", `K', "tp_nb")))
    tp_ck "`c': the Mata route runs" `=("`mpe'" == "0")'
    capture noisily quietly dwlsmv `model', `opts' efa(`blk') metric(`mt')
    local rc = _rc
    tp_ck "`c': dwlsmv fits (rc `rc')" `=(`rc' == 0)'
    if `rc' exit

    * ---- the names of Gate C
    tp_ck "`c': e(n_efa) == 1" `=(e(n_efa) == 1)'
    tp_ck "`c': e(efa_b1) == `blk'" `=("`e(efa_b1)'" == "`blk'")'
    tp_ck "`c': e(efa_items_b1) == `items'" `=("`e(efa_items_b1)'" == "`items'")'
    tp_ck "`c': e(efa_role_b1) exogenous" `=("`e(efa_role_b1)'" == "exogenous")'
    tp_ck "`c': e(rotation_b1) geomin oblique" `=("`e(rotation_b1)'" == "geomin oblique")'
    tp_ck "`c': e(rot_input_b1) raw" `=("`e(rot_input_b1)'" == "raw")'
    tp_ck "`c': e(rot_common_b1) common" `=("`e(rot_common_b1)'" == "common")'
    tempname L1 L2 P1 P2 R
    matrix `L1' = e(Lambda)
    matrix `L2' = e(Lambda_b1)
    matrix `P1' = e(Phi)
    matrix `P2' = e(Phi_b1)
    local rn1 : rownames `L2'
    local cn1 : colnames `L2'
    local rn0 : rownames `L1'
    local cn0 : colnames `L1'
    tp_ck "`c': e(Lambda_b1) rows are the block's items, columns the factors" `=("`rn1'" == "`items'" & "`cn1'" == "`blk'")'
    tp_ck "`c': e(Lambda) is e(Lambda_b1), values and stripes, exactly" `=(mreldif(`L1', `L2') == 0 & "`rn0'" == "`rn1'" & "`cn0'" == "`cn1'")'
    tp_ck "`c': e(Phi) is e(Phi_b1), exactly" `=(mreldif(`P1', `P2') == 0)'
    tp_ck "`c': e(efa) is e(efa_b1); e(rotation) is e(rotation_b1)" `=("`e(efa)'" == "`e(efa_b1)'" & "`e(rotation)'" == "`e(rotation_b1)'")'
    local nbk : word count `blk'
    tp_ck "`c': e(Phi_b1) is square, one row per block factor" `=(rowsof(`P2') == `nbk' & colsof(`P2') == `nbk')'

    * ---- e(rot)
    matrix `R' = e(rot)
    local rcn : colnames `R'
    local rrn : rownames `R'
    local rre : roweq `R'
    tp_ck "`c': e(rot) is 1 x 10" `=(rowsof(`R') == 1 & colsof(`R') == 10)'
    tp_ck "`c': e(rot) columns" `=("`rcn'" == "starts converged minima atbest Q gpnorm eps gap cond nose")'
    tp_ck "`c': e(rot) row name b1" `=("`rrn'" == "b1")'
    tp_ck "`c': e(rot) row equation blank (`rre')" `=(inlist("`rre'", "_", ""))'
    foreach s in starts converged minima atbest Q gpnorm eps gap {
        tp_ck "`c': e(rot_`s') == e(rot)[1,`s'], exactly" `=(e(rot_`s') == `R'[1, colnumb(`R', "`s'")])'
    }
    tp_ck "`c': e(rot)[1,starts] == 30" `=(`R'[1, 1] == 30)'
    tp_ck "`c': e(rot)[1,nose] == 0 and no e(rot_nose)" `=(`R'[1, 10] == 0 & "`e(rot_nose)'" == "")'
    tp_ck "`c': e(rot)[1,cond] is e(rot_cond)" `=(`R'[1, 9] == e(rot_cond) & e(rot_cond) < .)'

    * ---- e(V), e(b)
    capture confirm matrix e(V)
    tp_ck "`c': e(V) is posted" `=(_rc == 0)'
    if _rc exit
    tempname Vm bm
    matrix `Vm' = e(V)
    matrix `bm' = e(b)
    local bcn : colfullnames `bm'
    local vcn : colfullnames `Vm'
    local vrn : rowfullnames `Vm'
    tp_ck "`c': e(V) is k x k with e(b)'s stripe on rows and columns" `=(colsof(`Vm') == colsof(`bm') & rowsof(`Vm') == colsof(`bm') & "`vcn'" == "`bcn'" & "`vrn'" == "`bcn'")'
    tempname Vt
    matrix `Vt' = `Vm''
    tp_ck "`c': e(V) symmetric" `=(mreldif(`Vm', `Vt') < 1e-12)'
    tp_ck "`c': e(properties) is b V eigen" `=("`e(properties)'" == "b V eigen")'
    foreach f of local blk {
        tp_ck "`c': no block variance /var(`f') in e(b)" `=(`: list posof "/var(`f')" in bcn' == 0)'
    }
    * the rotated e(b) against the Mata route (test_esem_rotate style)
    capture confirm matrix tp_nb
    if !_rc {
        local ncn : colfullnames tp_nb
        tp_ck "`c': e(b)'s stripe is the Mata route's" `=("`ncn'" == "`bcn'")'
        local md = mreldif(`bm', tp_nb)
        tp_ck "`c': e(b) equals the Mata route to 1e-8 (mreldif `=strofreal(`md', "%9.2e")'; exact `=(`md' == 0)')" `=(`md' < 1e-8)'
    }

    * ---- e(Cns): the fixed outside parameters, in the rotated order
    local emats : e(matrices)
    local hasc = (`: list posof "Cns" in emats' > 0)
    tp_ck "`c': e(Cns) posted (a fixed outside variance or marker exists)" `hasc'
    if `hasc' {
        local eqs
        local nms
        local vals
        foreach n of local fixnm {
            local eqs `eqs' /
        }
        mata: st_local("nfc", strofreal(tp_cns(tokens(st_local("eqs")), tokens(st_local("fixnm")), strtoreal(tokens(st_local("fixval"))))))
        tp_ck "`c': e(Cns) rows are exactly the fixed rows (`fixnm')" `=("`nfc'" == "0")'
    }

    * ---- the Wald test through test
    local tl
    local meq
    local mnm
    foreach t of local wald {
        gettoken eq nm : t, parse(":")
        local nm = substr("`nm'", 2, .)
        local meq `meq' `eq'
        local mnm `mnm' `nm'
        if "`eq'" == "/" local tl `tl' (_b[/`nm']=0)
        else local tl `tl' [`eq']`nm'
    }
    capture noisily test `tl'
    local trc = _rc
    local tdf = r(df)
    local tchi = r(chi2)
    local nw : word count `wald'
    tp_ck "`c': test `wald' runs (rc `trc')" `=(`trc' == 0)'
    if `trc' exit
    tp_ck "`c': r(df) == `nw'" `=(`tdf' == `nw')'
    mata: st_local("q", strofreal(tp_quad(tokens(st_local("meq")), tokens(st_local("mnm"))), "%21.0g"))
    tp_ck "`c': r(chi2) == b'V^-1 b from e(b), e(V) to 1e-10 relative (`=strofreal(`tchi', "%12.6f")' against `=strofreal(`q', "%12.6f")')" ///
        `=(abs(`tchi' - `q') <= 1e-10 * abs(`q'))'
    * diagnostics, reported only
    mata: st_local("ql", strofreal(tp_refquad(TP_LEC, TP_LEQ, TP_LEL, TP_LEV, TP_LVC, TP_LVR, TP_LVK, TP_LVV, "`c'", tokens(st_local("labs"))), "%21.0g"))
    mata: st_local("qm", strofreal(tp_refquad(TP_MEC, TP_MEQ, TP_MEL, TP_MEV, TP_MVC, TP_MVR, TP_MVK, TP_MVV, "`c'", tokens(st_local("labs"))), "%21.0g"))
    display as text "  `c' DIAGNOSTIC (not counted, tolerance 1e-3 relative chosen before measuring): Wald chi2(`nw') dwlsmv " ///
        %9.4f `tchi' ", lavaan " %9.4f `ql' " (rel " %9.2e abs(`tchi' - `ql') / abs(`ql') "), Mplus " %9.4f `qm' ///
        " (rel " %9.2e abs(`tchi' - `qm') / abs(`qm') ")"
end

* ---- 2. the six C4 cases at unit variance ------------------------------------------------------------------
display as text "2. the six C4 cases, metric(unitvariance), through dwlsmv"
tp_case i  4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" "" unitvariance "y1 y2 y3 y4 y5 y6" "var(e.G)" "1" "G:F1 G:F2" "G~F1 G~F2"
tp_case ii 4 "F1 F2 F3" "(F1 F2 F3 -> y1-y9) (G1 -> y10-y12) (G2 -> y13-y15) (G1 <- F1 F2 F3) (G2 <- F1 F2 F3 G1)" "" unitvariance ///
    "y1 y2 y3 y4 y5 y6 y7 y8 y9" "var(e.G1) var(e.G2)" "1 1" "G1:F1 G1:F2 G1:F3" "G1~F1 G1~F2 G1~F3"
tp_case iii 4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9)" "" unitvariance "y1 y2 y3 y4 y5 y6" "var(G)" "1" "/:cov(F1,G) /:cov(F2,G)" "G~~F1 G~~F2"
tp_case iv 2 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" "" unitvariance "y1 y2 y3 y4 y5 y6" "var(e.G)" "1" "G:F1 G:F2" "G~F1 G~F2"
* sh: y4 is a shared item; its block loading is a row of e(Lambda), its outside loading y4:G a free row of e(b)
tp_case sh 4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7 y8 y9 y4) (G <- F1 F2)" "" unitvariance "y1 y2 y3 y4 y5 y6" "var(e.G)" "1" "G:F1 G:F2" "G~F1 G~F2"
tp_case rc 4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9)" "cov(e.y2*e.y5 e.y3*e.y8)" unitvariance "y1 y2 y3 y4 y5 y6" "var(G)" "1" "/:cov(F1,G) /:cov(F2,G)" "G~~F1 G~~F2"

* ---- 3. the marker metric (the default): the OUTSIDE factor's marker is fixed ---------------------------------
display as text "3. metric(marker): the block stays at unit variance, the outside factor takes its marker"
import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
tempfile lgm
* the efa_se test hook (private instrumentation): absent before the fit, so the check after it is meaningful
mata: rmexternal("dwlsmv_m11_efa_J")
mata: rmexternal("dwlsmv_m11_efa_H")
quietly log using "`lgm'", text replace name(tplog)
capture noisily dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2), efa(F1 F2)
local rc = _rc
quietly log close tplog
tp_ck "3.1 the default-metric fit runs (rc `rc')" `=(`rc' == 0)'
mata: st_local("hk", strofreal(findexternal("dwlsmv_m11_efa_J") == NULL & findexternal("dwlsmv_m11_efa_H") == NULL))
tp_ck "3.1h a production fit creates neither test-hook external" `=("`hk'" == "1")'
if !`rc' {
    tp_ck "3.2 e(metric) marker" `=("`e(metric)'" == "marker")'
    local emats : e(matrices)
    tp_ck "3.3 e(Cns) posted" `=(`: list posof "Cns" in emats' > 0)'
    capture noisily mata: st_local("nfc", strofreal(tp_cns(("y7"), ("G"), (1))))
    tp_ck "3.4 e(Cns) is exactly the marker y7:G at 1 (and /var(e.G) is free)" `=("`nfc'" == "0")'
    local bcn : colfullnames e(b)
    tp_ck "3.5 /var(e.G) is a free parameter of e(b)" `=(`: list posof "/var(e.G)" in bcn' > 0)'
    capture noisily test [G]F1 [G]F2
    tp_ck "3.6 test [G]F1 [G]F2: r(df) == 2" `=(_rc == 0 & r(df) == 2)'
    tp_has "`lgm'" "block factors at unit variance"
    tp_ck "3.7 the header says the block is at unit variance and the others at marker" `=(`tp_found' == 1)'
    tp_has "`lgm'" "Parameters outside the block"
    tp_ck "3.8 the outside parameters are displayed" `=(`tp_found' == 1)'
    tp_has "`lgm'" "constrained"
    tp_ck "3.9 the fixed marker is marked constrained in the table (ereturn display + e(Cns))" `=(`tp_found' == 1)'
    * replay says the same
    tempfile lgr
    quietly log using "`lgr'", text replace name(tplog)
    capture noisily dwlsmv
    local rrc = _rc
    quietly log close tplog
    tp_ck "3.10 replay runs (rc `rrc')" `=(`rrc' == 0)'
    tp_has "`lgr'" "Parameters outside the block"
    tp_ck "3.11 replay displays the outside parameters" `=(`tp_found' == 1)'
}

* ---- 3b. session 15 (C6 review gaps 4 and 5) ----------------------------------------------------------------
* e(Cns) carries the user's fixed VALUE, not 1 (mutant C6-M58): marker y7@1 and a fixed loading y8@0.8 (a scale
* value other than 1 is refused by Module 11, so the non-unit value is on a loading that does not set the scale)
display as text "3b. a fixed outside value other than 1; a block-outside covariance in the outside table"
quietly import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
capture noisily dwlsmv (F1 F2 -> y1-y6) (G -> y7@1 y8@0.8 y9) (G <- F1 F2), efa(F1 F2)
local rc = _rc
tp_ck "3b.1 the fit with y7@1 y8@0.8 runs (rc `rc')" `=(`rc' == 0)'
if !`rc' {
    capture noisily mata: st_local("nfc", strofreal(tp_cns(("y7", "y8"), ("G", "G"), (1, 0.8))))
    tp_ck "3b.2 e(Cns) is exactly y7:G at 1 and y8:G at 0.8" `=("`nfc'" == "0")'
}
* a covariance of a block factor with an outside factor is an outside parameter and is displayed
* (mutant C6-M59): case iii, cov(F1,G) and cov(F2,G)
quietly import delimited using "fixtures/data/esem_iii.csv", clear varnames(1) delimiters(",")
tempfile lg3
quietly log using "`lg3'", text replace name(tplog)
capture noisily dwlsmv (F1 F2 -> y1-y6) (G -> y7-y9), efa(F1 F2) metric(unitvariance)
local rc = _rc
quietly log close tplog
tp_ck "3b.3 case iii fits (rc `rc')" `=(`rc' == 0)'
if !`rc' {
    foreach c in "cov(F1,G)" "cov(F2,G)" {
        tp_has "`lg3'" "`c'"
        tp_ck "3b.4 the outside table shows `c'" `=(`tp_found' == 1)'
    }
}

* ---- 4. release A: a pure block -----------------------------------------------------------------------------
display as text "4. release A: a pure block posts release A's names and nothing fixed"
import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
tempfile lgp
quietly log using "`lgp'", text replace name(tplog)
capture noisily dwlsmv (F1 F2 -> y1-y6), efa(F1 F2) metric(marker)
local rc = _rc
quietly log close tplog
tp_ck "4.1 the pure-block fit runs (rc `rc')" `=(`rc' == 0)'
if !`rc' {
    local es : e(scalars)
    local em : e(macros)
    local ex : e(matrices)
    foreach s in rot_starts rot_converged rot_minima rot_atbest rot_Q rot_gpnorm rot_eps rot_gap rot_cond n_efa {
        tp_ck "4.2 e(`s') exists" `=(`: list posof "`s'" in es' > 0)'
    }
    foreach s in efa rotation efa_b1 efa_items_b1 efa_role_b1 rotation_b1 rot_input_b1 rot_common_b1 metric {
        tp_ck "4.3 e(`s') exists" `=(`: list posof "`s'" in em' > 0)'
    }
    foreach s in Lambda Phi Ev Lambda_b1 Phi_b1 rot {
        tp_ck "4.4 e(`s') exists" `=(`: list posof "`s'" in ex' > 0)'
    }
    capture confirm matrix e(V)
    tp_ck "4.4b e(V) exists" `=(_rc == 0)'
    tp_ck "4.5 no e(Cns), no e(rot_nose)" `=(`: list posof "Cns" in ex' == 0 & `: list posof "rot_nose" in em' == 0)'
    tp_ck "4.6 e(metric) unitvariance whatever metric() says" `=("`e(metric)'" == "unitvariance")'
    tp_ck "4.7 e(efa_items_b1) is every indicator" `=("`e(efa_items_b1)'" == "`e(indicators)'")'
    local bcn : colfullnames e(b)
    local nvar 0
    foreach w of local bcn {
        if substr("`w'", 1, 5) == "/var(" local ++nvar
    }
    tp_ck "4.8 e(b) holds no variance" `=(`nvar' == 0)'
    tp_has "`lgp'" "Parameters outside the block"
    tp_ck "4.9 nothing is displayed for the outside parameters of a pure block" `=(`tp_found' == 0)'
    tp_has "`lgp'" "block factors at unit variance"
    tp_ck "4.10 the header's metric line is release A's" `=(`tp_found' == 0)'
}

* ---- end -------------------------------------------------------------------------------------------------------
adopath - "`here'/src/ado"
adopath - "`here'/build"

if scalar(tp_nf) > 0 {
    display as error _n "test_esem_post: " scalar(tp_nf) " failure(s)"
    exit 9
}
display as result "test_esem_post: a block inside a larger model fits through dwlsmv; the Gate C names, e(rot), the joint e(V), e(Cns) of the fixed outside parameters and the Wald test agree; the status paths and the code-6 note behave; the pure block is release A's"
exit 0
