*! Executed under StataMP 18 on 2026-12-07 and it passes (release C, session 12, unit C5; drafted
*! by a read-only agent, installed and run by the main session). What broke first: two Mata
*! arguments named 'new', a reserved word (r(3000)). Worst T3 ratio to its tier: 2.5e-2 (case rc);
*! df exact in all six cases under both metrics.
*!
*! Module 11 writes the echelon canonical text for ONE exploratory (efa()) block inside a larger
*! structural model, and refuses the patterns that are not closed under rotation (ES2).
*! dwlsmv_m11_efa_canon(canon, efalist) returns the echelon text, sets local efamsg (empty on
*! success) and local efaout ("1" if the model has anything outside the block: a factor not in
*! efa(), or any rescov line; "0" for a pure block). dwlsmv.ado refuses every efaout == 1 model
*! at rc 198 with an interim message in this build (session 13 builds the rotation).
*!
*! Checks:
*!   1  Mata unit tests, hand-written inputs, exact string comparison, run inside Mata functions:
*!      1a pure block (m = 1, 2, 3; either psi spelling), release A's rule, efaout "0"
*!      1b block F1 F2 on y1-y6 + G on y7-y9 (marker), beta G F1, beta G F2
*!      1c exogenous G covarying with both block factors (both psi spellings), no paths
*!      1d three-factor block, G1 <- block, G2 <- block + G1 (chain)
*!      1e interleaved ind order (an outside item first); a shared item serving as the anchor;
*!         the same with m = 3
*!      1f rescov lines (block-block, block-outside) pass through verbatim, efaout "1"
*!      1g df = 0 accepted on a non-pure model, df = -1 refused
*!   2  refusals, each with its EXACT text (a mutant that drops the name fails): efa() names,
*!      a path into the block, (h) constrained loading / path / covariance / variance, a fixed
*!      or missing within-block psi, another directive, (g) partial item, (b) partial paths,
*!      (d) partial covariances, (e) both, the order of the checks, both df texts
*!   3  surface through dwlsmv on fixtures/data/esem_i.csv: exact rc 198 and the message in the
*!      log for (b) (d) (g) (h)-marker (h)-path (h)-tie (h)-covariance and a path into the block;
*!      the interim refusal for case i's model and for a pure block + cov(e.y1*e.y2); rc 498 (sem's
*!      own refusal) for (e) in both spellings with the (e) text absent; a pure block with
*!      metric(unitvariance) and with metric(marker) runs (rc 0, e(converged) 1) and e(b) equals
*!      the default fit's to 1e-10
*!   4  per C4 case (i ii iii iv sh rc), under metric(marker) and metric(unitvariance):
*!      _dwlsmv_translate with efa() -> dwlsmv_m11_efa_canon (efamsg empty, efaout "1", exactly
*!      m(m-1)/2 'fixed 0' block loadings at the echelon positions, every within-block psi fixed 0)
*!      -> dwls_identify / dwls_fit / dwls_inference -> df equals the fixture's exactly and T3
*!      equals lavaan's T3 (fixtures/expected/lavaan_esem.csv, cases from gen_esem_data.R)
*!
*! Tolerances, fixed before the first run (2026-12-07):
*!   T3 against lavaan: 1e-6 abs + 1e-5 rel (spec 7.2's test-statistic tier)
*!   df, counts, every message and every echelon text: exact
*!   e(b) of a pure block under metric(unitvariance) / metric(marker) against the default: 1e-10
*!     relative (mreldif; the brief's value, chosen before any run)
*!   (N-1)F against lavaan's T is printed, not asserted.
*!
*! D11 (marker recovery) is not attempted with a block (Gate C): check 4 calls dwls_identify() and
*! dwls_fit() directly, never dwlsmv_m11_rec*, so no recovery can fire. If a marker-metric text
*! fails dwls_identify()'s rank check or dwls_fit() does not converge, the case FAILS and says so.
*!
*! The command is distributed, so this builds build/ldwlsmv.mlib from src/mata first (as
*! test_efa_surface.do does) and runs against the library and src/ado. Both adopath entries are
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
* the comparator (not in the library)
capture noisily do "tests/dwlsmv_assert.mata"
if _rc {
    display as error "test_esem_canon: tests/dwlsmv_assert.mata failed to load"
    exit 9
}

local nfail 0

* ---- helpers ------------------------------------------------------------------------------------

* run a command with its output captured: rc, whether the phrase appears, whether "No model was fitted."
* appears
capture program drop tc_run
program tc_run, rclass
    gettoken phrase 0 : 0
    capture mata: dwlsmv_m11_clear()
    ereturn clear
    tempfile lg
    quietly log using "`lg'", text replace name(tclog)
    capture noisily `0'
    local rc = _rc
    quietly log close tclog
    mata: st_local("found", strofreal(strpos(invtokens(cat(st_local("lg"))', " "), st_local("phrase")) > 0))
    mata: st_local("found2", strofreal(strpos(invtokens(cat(st_local("lg"))', " "), "No model was fitted.") > 0))
    return scalar rc     = `rc'
    return scalar found  = `found'
    return scalar found2 = `found2'
end

* a refusal: the given rc exactly, the phrase in the log, and "No model was fitted."
capture program drop tc_ref
program tc_ref
    gettoken label 0 : 0
    gettoken want 0 : 0
    gettoken phrase 0 : 0
    tc_run "`phrase'" `0'
    local rc = r(rc)
    local found = r(found)
    local found2 = r(found2)
    if `rc' != `want' | !`found' | !`found2' {
        display as error "  `label': rc `rc' (want `want'); phrase found `found'; 'No model was fitted.' found `found2'"
        display as error "    phrase: `phrase'"
        c_local tc_bad 1
        exit
    }
    display as text "  `label': rc `want', message found"
    c_local tc_bad 0
end

* a model that fits (since session 14, a block inside a larger model): rc 0 and e(n_efa) == 1
capture program drop tc_fit
program tc_fit
    gettoken label 0 : 0
    capture mata: dwlsmv_m11_clear()
    ereturn clear
    capture noisily quietly `0'
    local rc = _rc
    local nefa = .
    if `rc' == 0 local nefa = e(n_efa)
    if `rc' != 0 | `nefa' != 1 {
        display as error "  `label': rc `rc' (want 0); e(n_efa) `nefa' (want 1)"
        c_local tc_bad 1
        exit
    }
    display as text "  `label': fitted, e(n_efa) == 1"
    c_local tc_bad 0
end

capture program drop tc_load
program tc_load
    import delimited using "fixtures/data/esem_i.csv", clear varnames(1) delimiters(",")
end

* one C4 case: translate under both metrics, then the Mata check
capture program drop tc_case
program tc_case
    args c K blk model opts
    import delimited using "fixtures/data/esem_`c'.csv", clear varnames(1) delimiters(",")
    foreach mt in marker unitvariance {
        capture noisily _dwlsmv_translate , paths(`model') semopts(`opts') metric(`mt') efa(`blk')
        if _rc {
            display as error "  case `c' `mt': _dwlsmv_translate rc " _rc
            c_local tc_bad 1
            exit
        }
        local canon_`mt' `"`r(canon)'"'
        local ind `r(ind)'
    }
    local nf 1
    capture noisily mata: st_local("nf", strofreal(tc_fitcase("`c'", st_local("canon_marker"), st_local("canon_unitvariance"), "`blk'", "`ind'", `K')))
    c_local tc_bad `nf'
end

* ---- reference fixture, read before any data replace it (stringcols, comma, strtoreal) ----------
import delimited using "fixtures/expected/lavaan_esem.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TC_C = st_sdata(., "case")
mata: TC_Q = st_sdata(., "quantity")
mata: TC_L = st_sdata(., "label")
mata: TC_V = strtoreal(st_sdata(., "value"))

* ---- Mata: builders, unit tests, the case check ---------------------------------------------------
mata:

// ---- message texts (exact; see the contract in the file header) ----

string scalar tc_ht()
{
    return("The rotation sets the block's parameters, so a path, covariance or loading involving the block can be free or fixed at 0, never constrained or fixed elsewhere.")
}

string scalar tc_h(string scalar what)
{
    return("efa(): " + what + " is constrained. " + tc_ht())
}

string scalar tc_cov()
{
    return("efa(): constraints on the factor covariances are not available with efa(); the rotation sets the factor correlations.")
}

string scalar tc_m2(string scalar f, string scalar x)
{
    return("efa(): " + f + " is predicted by " + x + ". A block factor cannot be predicted in this version.")
}

string scalar tc_mg(string scalar y, string scalar fin, string scalar fout)
{
    return("efa(): " + y + " loads on " + fin + " but not on " + fout + ". An item loads on every factor of the block or on none.")
}

string scalar tc_mb(string scalar g, string scalar fin, string scalar fout)
{
    return("efa(): " + g + " is predicted by " + fin + " but not by " + fout + ". An outside factor is predicted by every factor of the block or by none.")
}

string scalar tc_md(string scalar g, string scalar fin, string scalar fout)
{
    return("efa(): " + g + " covaries with " + fin + " but not with " + fout + ". An outside factor covaries with every factor of the block or with none.")
}

string scalar tc_me(string scalar g)
{
    return("efa(): " + g + " has both a path from the block and a covariance with it. With both, the model is not identified after rotation. Declare either the paths or the covariances.")
}

// ---- line builders ----

// y<a> ... y<b>
string rowvector tc_ys(real scalar a, real scalar b)
{
    string rowvector r
    real scalar j

    r = J(1, 0, "")
    for (j = a; j <= b; j++) {
        r = r, ("y" + strofreal(j))
    }
    return(r)
}

string scalar tc_indl(real scalar a, real scalar b)
{
    return("ind " + invtokens(tc_ys(a, b)))
}

// lambda lines for factor f on items ys; an item in fx is 'fixed 0'
string rowvector tc_lam(string scalar f, string rowvector ys, string rowvector fx)
{
    string rowvector out
    real scalar j

    out = J(1, 0, "")
    for (j = 1; j <= cols(ys); j++) {
        if (anyof(fx, ys[j])) {
            out = out, ("lambda " + f + " " + ys[j] + " fixed 0")
        }
        else {
            out = out, ("lambda " + f + " " + ys[j] + " free")
        }
    }
    return(out)
}

string scalar tc_j(string rowvector L)
{
    return(invtokens(L, ";"))
}

string rowvector tc_rep(string rowvector L, string scalar old, string scalar repl)
{
    string rowvector R
    real scalar j

    if (!anyof(L, old)) {
        errprintf("  tc_rep: no line '%s' (test bug)\n", old)
    }
    R = L
    for (j = 1; j <= cols(R); j++) {
        if (R[j] == old) {
            R[j] = repl
        }
    }
    return(R)
}

string rowvector tc_del(string rowvector L, string scalar old)
{
    if (!anyof(L, old)) {
        errprintf("  tc_del: no line '%s' (test bug)\n", old)
    }
    return(select(L, L :!= old))
}

// insert new immediately before the line 'before'
string rowvector tc_ins(string rowvector L, string scalar before, string scalar ins)
{
    real rowvector k
    string rowvector head

    k = selectindex(L :== before)
    if (cols(k) < 1) {
        errprintf("  tc_ins: no line '%s' (test bug)\n", before)
        return(L)
    }
    if (k[1] > 1) {
        head = L[1..(k[1] - 1)]
    }
    else {
        head = J(1, 0, "")
    }
    return((head, ins, L[k[1]..cols(L)]))
}

// ---- hand-written inputs, in the order dwlsmv_translate writes them (sorted: beta, lambda,
// metric, psi, rescov) ----

// 1a: pure block F1 F2 on y1-y6
string rowvector tc_in_pure2(string scalar psi)
{
    string rowvector Y6, N0

    Y6 = tc_ys(1, 6)
    N0 = J(1, 0, "")
    return((("factor F1 F2", tc_indl(1, 6)),
            tc_lam("F1", Y6, N0), tc_lam("F2", Y6, N0),
            ("metric unitvariance F1", "metric unitvariance F2", psi)))
}

string rowvector tc_ex_pure2(string scalar psi)
{
    string rowvector Y6, N0

    Y6 = tc_ys(1, 6)
    N0 = J(1, 0, "")
    return((("factor F1 F2", tc_indl(1, 6)),
            tc_lam("F1", Y6, N0), tc_lam("F2", Y6, ("y1")),
            ("metric unitvariance F1", "metric unitvariance F2", psi)))
}

// 1b: block F1 F2 on y1-y6, G on y7-y9 (marker y7), beta G F1, beta G F2
string rowvector tc_in_1b()
{
    string rowvector Y6, N0

    Y6 = tc_ys(1, 6)
    N0 = J(1, 0, "")
    return((("factor F1 F2 G", tc_indl(1, 9), "beta G F1 free", "beta G F2 free"),
            tc_lam("F1", Y6, N0), tc_lam("F2", Y6, N0),
            ("lambda G y8 free", "lambda G y9 free", "metric marker G y7",
             "metric unitvariance F1", "metric unitvariance F2", "psi F2 F1 free", "psi G G free")))
}

string rowvector tc_ex_1b()
{
    string rowvector Y6, N0

    Y6 = tc_ys(1, 6)
    N0 = J(1, 0, "")
    return((("factor F1 F2 G", tc_indl(1, 9), "beta G F1 free", "beta G F2 free"),
            tc_lam("F1", Y6, N0), tc_lam("F2", Y6, ("y1")),
            ("lambda G y8 free", "lambda G y9 free", "metric marker G y7",
             "metric unitvariance F1", "metric unitvariance F2", "psi F2 F1 fixed 0", "psi G G free")))
}

// 1c: G exogenous, covarying with both block factors, no paths; both psi spellings
string rowvector tc_in_1c()
{
    string rowvector Y6, N0

    Y6 = tc_ys(1, 6)
    N0 = J(1, 0, "")
    return((("factor F1 F2 G", tc_indl(1, 9)),
            tc_lam("F1", Y6, N0), tc_lam("F2", Y6, N0),
            ("lambda G y8 free", "lambda G y9 free", "metric marker G y7",
             "metric unitvariance F1", "metric unitvariance F2",
             "psi F2 F1 free", "psi F2 G free", "psi G F1 free", "psi G G free")))
}

string rowvector tc_ex_1c()
{
    string rowvector Y6, N0

    Y6 = tc_ys(1, 6)
    N0 = J(1, 0, "")
    return((("factor F1 F2 G", tc_indl(1, 9)),
            tc_lam("F1", Y6, N0), tc_lam("F2", Y6, ("y1")),
            ("lambda G y8 free", "lambda G y9 free", "metric marker G y7",
             "metric unitvariance F1", "metric unitvariance F2",
             "psi F2 F1 fixed 0", "psi F2 G free", "psi G F1 free", "psi G G free")))
}

// 1d: block F1 F2 F3 on y1-y9; G1 on y10-y12, G2 on y13-y15; G1 <- block, G2 <- block + G1
string rowvector tc_in_1d()
{
    string rowvector Y9, N0

    Y9 = tc_ys(1, 9)
    N0 = J(1, 0, "")
    return((("factor F1 F2 F3 G1 G2", tc_indl(1, 15),
             "beta G1 F1 free", "beta G1 F2 free", "beta G1 F3 free",
             "beta G2 F1 free", "beta G2 F2 free", "beta G2 F3 free", "beta G2 G1 free"),
            tc_lam("F1", Y9, N0), tc_lam("F2", Y9, N0), tc_lam("F3", Y9, N0),
            ("lambda G1 y11 free", "lambda G1 y12 free", "lambda G2 y14 free", "lambda G2 y15 free",
             "metric marker G1 y10", "metric marker G2 y13",
             "metric unitvariance F1", "metric unitvariance F2", "metric unitvariance F3",
             "psi F2 F1 free", "psi F3 F1 free", "psi F3 F2 free", "psi G1 G1 free", "psi G2 G2 free")))
}

// the same, echelon: F2 fixed 0 on f2, F3 on f3; indl is the ind line
string rowvector tc_ex_1d(string rowvector f2, string rowvector f3, string scalar indl)
{
    string rowvector Y9, N0

    Y9 = tc_ys(1, 9)
    N0 = J(1, 0, "")
    return((("factor F1 F2 F3 G1 G2", indl,
             "beta G1 F1 free", "beta G1 F2 free", "beta G1 F3 free",
             "beta G2 F1 free", "beta G2 F2 free", "beta G2 F3 free", "beta G2 G1 free"),
            tc_lam("F1", Y9, N0), tc_lam("F2", Y9, f2), tc_lam("F3", Y9, f3),
            ("lambda G1 y11 free", "lambda G1 y12 free", "lambda G2 y14 free", "lambda G2 y15 free",
             "metric marker G1 y10", "metric marker G2 y13",
             "metric unitvariance F1", "metric unitvariance F2", "metric unitvariance F3",
             "psi F2 F1 fixed 0", "psi F3 F1 fixed 0", "psi F3 F2 fixed 0", "psi G1 G1 free", "psi G2 G2 free")))
}

// 1e: ind order y7 y4 y1 y2 y3 y5 y6 y8 y9 (an outside item first; the first BLOCK item is the
// shared item y4, which also loads on G)
string rowvector tc_in_1e()
{
    string rowvector Y6, N0

    Y6 = tc_ys(1, 6)
    N0 = J(1, 0, "")
    return((("factor F1 F2 G", "ind y7 y4 y1 y2 y3 y5 y6 y8 y9", "beta G F1 free", "beta G F2 free"),
            tc_lam("F1", Y6, N0), tc_lam("F2", Y6, N0),
            ("lambda G y4 free", "lambda G y8 free", "lambda G y9 free", "metric marker G y7",
             "metric unitvariance F1", "metric unitvariance F2", "psi F2 F1 free", "psi G G free")))
}

string rowvector tc_ex_1e()
{
    string rowvector Y6, N0

    Y6 = tc_ys(1, 6)
    N0 = J(1, 0, "")
    return((("factor F1 F2 G", "ind y7 y4 y1 y2 y3 y5 y6 y8 y9", "beta G F1 free", "beta G F2 free"),
            tc_lam("F1", Y6, N0), tc_lam("F2", Y6, ("y4")),
            ("lambda G y4 free", "lambda G y8 free", "lambda G y9 free", "metric marker G y7",
             "metric unitvariance F1", "metric unitvariance F2", "psi F2 F1 fixed 0", "psi G G free")))
}

// non-pure model for the df boundary: block F1 F2 on y1-y4, G on y5 y6 (marker y5), beta G F1, F2,
// nres of five rescov lines. Free lines after the echelon: 7 + 1 + 2 + 1 + nres; p = 6, 15 pairs
string rowvector tc_df2_res()
{
    return(("rescov y1 y2 free", "rescov y1 y3 free", "rescov y1 y4 free", "rescov y2 y3 free", "rescov y2 y4 free"))
}

string rowvector tc_in_df2(real scalar nres)
{
    string rowvector Y4, N0, R

    Y4 = tc_ys(1, 4)
    N0 = J(1, 0, "")
    R  = tc_df2_res()
    return((("factor F1 F2 G", tc_indl(1, 6), "beta G F1 free", "beta G F2 free"),
            tc_lam("F1", Y4, N0), tc_lam("F2", Y4, N0),
            ("lambda G y6 free", "metric marker G y5", "metric unitvariance F1", "metric unitvariance F2",
             "psi F2 F1 free", "psi G G free"),
            R[1..nres]))
}

string rowvector tc_ex_df2(real scalar nres)
{
    string rowvector Y4, N0, R

    Y4 = tc_ys(1, 4)
    N0 = J(1, 0, "")
    R  = tc_df2_res()
    return((("factor F1 F2 G", tc_indl(1, 6), "beta G F1 free", "beta G F2 free"),
            tc_lam("F1", Y4, N0), tc_lam("F2", Y4, ("y1")),
            ("lambda G y6 free", "metric marker G y5", "metric unitvariance F1", "metric unitvariance F2",
             "psi F2 F1 fixed 0", "psi G G free"),
            R[1..nres]))
}

// ---- the two assertion helpers ----

// a success: exact text, efamsg empty, efaout as given
real scalar tc_ok(string scalar lbl, string scalar canon, string scalar efalist,
                  string scalar want, string scalar wantout)
{
    string scalar got

    st_local("efamsg", "<unset>")
    st_local("efaout", "<unset>")
    got = dwlsmv_m11_efa_canon(canon, efalist)
    if (st_local("efamsg") != "") {
        printf("{err}  %s: refused or efamsg not set: '%s'\n", lbl, st_local("efamsg"))
        return(1)
    }
    if (got != want) {
        printf("{err}  %s: echelon text differs\n", lbl)
        printf("{err}    got:  %s\n", got)
        printf("{err}    want: %s\n", want)
        return(1)
    }
    if (st_local("efaout") != wantout) {
        printf("{err}  %s: efaout is '%s', want '%s'\n", lbl, st_local("efaout"), wantout)
        return(1)
    }
    printf("{txt}  %s: ok (efaout %s)\n", lbl, wantout)
    return(0)
}

// a refusal: efamsg is exactly wantmsg (the returned text on a refusal is not asserted)
real scalar tc_no(string scalar lbl, string scalar canon, string scalar efalist, string scalar wantmsg)
{
    string scalar got

    st_local("efamsg", "<unset>")
    got = dwlsmv_m11_efa_canon(canon, efalist)
    if (st_local("efamsg") != wantmsg) {
        printf("{err}  %s: efamsg differs\n", lbl)
        printf("{err}    got:  %s\n", st_local("efamsg"))
        printf("{err}    want: %s\n", wantmsg)
        return(1)
    }
    printf("{txt}  %s: refused with its own text\n", lbl)
    return(0)
}

// ---- check 1: successes ----

real scalar tc_u_ok()
{
    string rowvector Y3, Y6, N0, L
    real scalar nf

    nf = 0
    Y3 = tc_ys(1, 3)
    Y6 = tc_ys(1, 6)
    N0 = J(1, 0, "")

    // 1a: release A's rule, efaout "0"
    nf = nf + tc_ok("1a  pure block m = 2 (psi F2 F1)", tc_j(tc_in_pure2("psi F2 F1 free")), "F1 F2",
                    tc_j(tc_ex_pure2("psi F2 F1 fixed 0")), "0")
    nf = nf + tc_ok("1a  pure block m = 2 (psi F1 F2, the other spelling)", tc_j(tc_in_pure2("psi F1 F2 free")), "F1 F2",
                    tc_j(tc_ex_pure2("psi F1 F2 fixed 0")), "0")
    // m = 3 on six items: df = 0, accepted; F2 fixed on y1, F3 on y1 and y2
    L = (("factor F1 F2 F3", tc_indl(1, 6)),
         tc_lam("F1", Y6, N0), tc_lam("F2", Y6, N0), tc_lam("F3", Y6, N0),
         ("metric unitvariance F1", "metric unitvariance F2", "metric unitvariance F3",
          "psi F2 F1 free", "psi F3 F1 free", "psi F3 F2 free"))
    nf = nf + tc_ok("1a2 pure block m = 3, df = 0 accepted", tc_j(L), "F1 F2 F3",
                    tc_j((("factor F1 F2 F3", tc_indl(1, 6)),
                          tc_lam("F1", Y6, N0), tc_lam("F2", Y6, ("y1")), tc_lam("F3", Y6, ("y1", "y2")),
                          ("metric unitvariance F1", "metric unitvariance F2", "metric unitvariance F3",
                           "psi F2 F1 fixed 0", "psi F3 F1 fixed 0", "psi F3 F2 fixed 0"))), "0")
    // m = 1: nothing to anchor, no psi line
    L = (("factor F1", tc_indl(1, 3)), tc_lam("F1", Y3, N0), ("metric unitvariance F1"))
    nf = nf + tc_ok("1a3 pure block m = 1", tc_j(L), "F1", tc_j(L), "0")

    // 1b
    nf = nf + tc_ok("1b  block + G with paths from both", tc_j(tc_in_1b()), "F1 F2", tc_j(tc_ex_1b()), "1")
    // 1c
    nf = nf + tc_ok("1c  G covarying with both block factors", tc_j(tc_in_1c()), "F1 F2", tc_j(tc_ex_1c()), "1")
    // 1d: the anchors in the plain ind order, and with outside items interleaved
    nf = nf + tc_ok("1d  three-factor block, chain G2 <- G1", tc_j(tc_in_1d()), "F1 F2 F3",
                    tc_j(tc_ex_1d(("y1"), ("y1", "y2"), tc_indl(1, 15))), "1")
    // 1e
    nf = nf + tc_ok("1e  interleaved ind, shared item y4 is the anchor", tc_j(tc_in_1e()), "F1 F2", tc_j(tc_ex_1e()), "1")
    // 1e2: m = 3 with outside items y11 and y12 interleaved; block items in ind order y3 y1 y2 y4 ...
    nf = nf + tc_ok("1e2 m = 3, outside items interleaved, anchors y3 then y1",
                    tc_j(tc_rep(tc_in_1d(), tc_indl(1, 15), "ind y11 y3 y12 y1 y2 y4 y5 y6 y7 y8 y9 y10 y13 y14 y15")),
                    "F1 F2 F3",
                    tc_j(tc_ex_1d(("y3"), ("y3", "y1"), "ind y11 y3 y12 y1 y2 y4 y5 y6 y7 y8 y9 y10 y13 y14 y15")), "1")

    // 1f: rescov lines pass through verbatim, efaout "1"; block-block y2 y5, block-outside y3 y8
    L = (tc_in_1c(), "rescov y2 y5 free", "rescov y3 y8 free")
    nf = nf + tc_ok("1f  rescov block-block and block-outside", tc_j(L), "F1 F2",
                    tc_j((tc_ex_1c(), "rescov y2 y5 free", "rescov y3 y8 free")), "1")
    L = (tc_in_pure2("psi F2 F1 free"), "rescov y1 y2 free")
    nf = nf + tc_ok("1f2 pure block + one rescov: efaout 1", tc_j(L), "F1 F2",
                    tc_j((tc_ex_pure2("psi F2 F1 fixed 0"), "rescov y1 y2 free")), "1")

    // 1g: df = 0 on a non-pure model is accepted (the boundary of the refusal in check 2)
    nf = nf + tc_ok("1g  non-pure model, df = 0 accepted", tc_j(tc_in_df2(4)), "F1 F2",
                    tc_j(tc_ex_df2(4)), "1")
    return(nf)
}

// ---- check 2a: refusals, names, paths into the block, (h) ----

real scalar tc_u_h()
{
    string rowvector B, C, D, L
    string scalar efl
    real scalar nf

    nf  = 0
    B   = tc_in_1b()
    C   = tc_in_1c()
    D   = tc_in_1d()
    efl = "F1 F2"

    // efa() names (release A's texts)
    nf = nf + tc_no("2a  name not latent", tc_j(B), "F1 Z7", "efa(): Z7 is not a latent variable of the model.")
    nf = nf + tc_no("2a2 listed twice", tc_j(B), "F1 F2 F2", "efa(): F2 is listed twice.")

    // a beta line into a block factor, any status, first in line order
    L = tc_ins(tc_ins(B, "lambda F1 y1 free", "beta F2 G free"), "lambda F1 y1 free", "beta F1 G free")
    nf = nf + tc_no("2b  beta F2 G listed before beta F1 G: F2 first", tc_j(L), efl, tc_m2("F2", "G"))
    L = tc_ins(B, "lambda F1 y1 free", "beta F1 G fixed 0")
    nf = nf + tc_no("2b2 beta F1 G fixed 0 (any status)", tc_j(L), efl, tc_m2("F1", "G"))
    L = tc_ins(B, "lambda F1 y1 free", "beta F2 F1 free")
    nf = nf + tc_no("2b3 beta F2 F1: the predictor is named", tc_j(L), efl, tc_m2("F2", "F1"))
    // check 2 comes before the scan: an earlier-line constrained loading does not win
    L = tc_ins(tc_rep(B, "lambda F1 y2 free", "lambda F1 y2 fixed .5"), "lambda G y8 free", "beta F1 G free")
    nf = nf + tc_no("2b4 path into the block beats a constrained loading", tc_j(L), efl, tc_m2("F1", "G"))

    // (h) the scan, in line order
    nf = nf + tc_no("2c  lambda fixed .5", tc_j(tc_rep(B, "lambda F1 y2 free", "lambda F1 y2 fixed .5")), efl,
                    tc_h("the loading of y2 on F1"))
    nf = nf + tc_no("2c2 lambda fixed -1 (F2, y5)", tc_j(tc_rep(B, "lambda F2 y5 free", "lambda F2 y5 fixed -1")), efl,
                    tc_h("the loading of y5 on F2"))
    L = tc_rep(tc_del(B, "lambda F1 y1 free"), "metric unitvariance F1", "metric marker F1 y1")
    nf = nf + tc_no("2c3 metric marker F1 y1", tc_j(L), efl, tc_h("the loading of y1 on F1"))
    L = tc_rep(tc_del(B, "lambda F2 y4 free"), "metric unitvariance F2", "metric marker F2 y4")
    nf = nf + tc_no("2c4 metric marker F2 y4", tc_j(L), efl, tc_h("the loading of y4 on F2"))
    nf = nf + tc_no("2d  beta G F1 fixed .5", tc_j(tc_rep(B, "beta G F1 free", "beta G F1 fixed .5")), efl,
                    tc_h("the path G <- F1"))
    nf = nf + tc_no("2d2 beta G F2 fixed -.2", tc_j(tc_rep(B, "beta G F2 free", "beta G F2 fixed -.2")), efl,
                    tc_h("the path G <- F2"))
    nf = nf + tc_no("2e  psi G F1 fixed .3 (block factor named first)", tc_j(tc_rep(C, "psi G F1 free", "psi G F1 fixed .3")), efl,
                    tc_h("the covariance of F1 and G"))
    nf = nf + tc_no("2e2 psi F2 G fixed .3", tc_j(tc_rep(C, "psi F2 G free", "psi F2 G fixed .3")), efl,
                    tc_h("the covariance of F2 and G"))
    nf = nf + tc_no("2f  psi F1 F1 free (variance)", tc_j(tc_ins(B, "psi F2 F1 free", "psi F1 F1 free")), efl,
                    tc_h("the variance of F1"))
    nf = nf + tc_no("2f2 psi F2 F2 fixed 1", tc_j(tc_ins(B, "psi F2 F1 free", "psi F2 F2 fixed 1")), efl,
                    tc_h("the variance of F2"))
    L = tc_ins(tc_ins(B, "psi F2 F1 free", "psi F1 F1 free"), "psi F1 F1 free", "psi F2 F2 fixed 1")
    nf = nf + tc_no("2f3 variance lines: the first in line order", tc_j(L), efl, tc_h("the variance of F2"))
    // within-block psi: fixed at any value is release A's covariance text
    nf = nf + tc_no("2g  psi F2 F1 fixed 0", tc_j(tc_rep(B, "psi F2 F1 free", "psi F2 F1 fixed 0")), efl, tc_cov())
    nf = nf + tc_no("2g2 psi F2 F1 fixed .3", tc_j(tc_rep(B, "psi F2 F1 free", "psi F2 F1 fixed .3")), efl, tc_cov())
    // another directive, by its own line
    nf = nf + tc_no("2h  gamma line", tc_j((B, "gamma F1 x free")), efl,
                    "efa(): 'gamma F1 x free' is not available with efa() in this version.")
    nf = nf + tc_no("2h2 tie line", tc_j((B, "tie F1 y1 F2 y1")), efl,
                    "efa(): 'tie F1 y1 F2 y1' is not available with efa() in this version.")
    // the scan is in line order: a directive before a constrained loading wins, and the reverse
    L = tc_ins(tc_rep(B, "lambda F1 y2 free", "lambda F1 y2 fixed .5"), "lambda F1 y1 free", "gamma F1 x free")
    nf = nf + tc_no("2i  directive line before a constrained loading", tc_j(L), efl,
                    "efa(): 'gamma F1 x free' is not available with efa() in this version.")
    L = tc_rep(tc_rep(C, "lambda F1 y2 free", "lambda F1 y2 fixed .5"), "psi G F1 free", "psi G F1 fixed .3")
    nf = nf + tc_no("2i2 constrained loading before a constrained covariance", tc_j(L), efl,
                    tc_h("the loading of y2 on F1"))
    return(nf)
}

// ---- check 2b: refusals (g), (b), (d), (e), within-block count, df ----

real scalar tc_u_g()
{
    string rowvector B, C, D, L, Y4, N0, R
    string scalar efl, efl3
    real scalar nf

    nf   = 0
    B    = tc_in_1b()
    C    = tc_in_1c()
    D    = tc_in_1d()
    efl  = "F1 F2"
    efl3 = "F1 F2 F3"

    // (g) per item, in ind order; fixed 0 and absent both count as no loading
    nf = nf + tc_no("3a  y6 on F1 only", tc_j(tc_del(B, "lambda F2 y6 free")), efl, tc_mg("y6", "F1", "F2"))
    nf = nf + tc_no("3b  y2 on F2 only (Fin is F2, Fout is F1)", tc_j(tc_del(B, "lambda F1 y2 free")), efl, tc_mg("y2", "F2", "F1"))
    nf = nf + tc_no("3c  fixed 0 counts as no loading", tc_j(tc_rep(B, "lambda F2 y6 free", "lambda F2 y6 fixed 0")), efl,
                    tc_mg("y6", "F1", "F2"))
    nf = nf + tc_no("3d  m = 3: y5 on F1, F3 but not F2", tc_j(tc_del(D, "lambda F2 y5 free")), efl3, tc_mg("y5", "F1", "F2"))
    nf = nf + tc_no("3e  m = 3: y9 on F3 only", tc_j(tc_del(tc_del(D, "lambda F1 y9 free"), "lambda F2 y9 free")), efl3,
                    tc_mg("y9", "F3", "F1"))
    // two partial items: the first in ind order (y3), whatever the line order (F1's y5 line is first)
    nf = nf + tc_no("3f  two partial items: first in ind order", tc_j(tc_del(tc_del(B, "lambda F1 y5 free"), "lambda F2 y3 free")),
                    efl, tc_mg("y3", "F1", "F2"))

    // (b) per outside factor in factor-line order; fixed 0 is absent
    nf = nf + tc_no("4a  G predicted by F1 only", tc_j(tc_del(B, "beta G F2 free")), efl, tc_mb("G", "F1", "F2"))
    nf = nf + tc_no("4b  beta G F1 fixed 0 is absent", tc_j(tc_rep(B, "beta G F1 free", "beta G F1 fixed 0")), efl,
                    tc_mb("G", "F2", "F1"))
    nf = nf + tc_no("4c  G2 predicted by F1, F2 but not F3", tc_j(tc_del(D, "beta G2 F3 free")), efl3, tc_mb("G2", "F1", "F3"))
    nf = nf + tc_no("4d  G1 and G2 both partial: G1 first", tc_j(tc_del(tc_del(D, "beta G1 F1 free"), "beta G2 F3 free")), efl3,
                    tc_mb("G1", "F2", "F1"))
    nf = nf + tc_no("4e  G1 predicted by F3 only", tc_j(tc_del(tc_del(D, "beta G1 F1 free"), "beta G1 F2 free")), efl3,
                    tc_mb("G1", "F3", "F1"))

    // (d)
    nf = nf + tc_no("5a  G covaries with F1 only", tc_j(tc_del(C, "psi F2 G free")), efl, tc_md("G", "F1", "F2"))
    nf = nf + tc_no("5b  psi G F1 fixed 0 is absent", tc_j(tc_rep(C, "psi G F1 free", "psi G F1 fixed 0")), efl, tc_md("G", "F2", "F1"))
    nf = nf + tc_no("5c  paths in full, covariance partial", tc_j(tc_ins(B, "psi G G free", "psi G F1 free")), efl,
                    tc_md("G", "F1", "F2"))
    // order (b) before (d)
    nf = nf + tc_no("5d  partial paths and partial covariances: (b) first",
                    tc_j(tc_ins(tc_del(B, "beta G F2 free"), "psi G G free", "psi G F1 free")), efl, tc_mb("G", "F1", "F2"))

    // (e): paths from the whole block and covariances with the whole block
    L = tc_ins(tc_ins(B, "psi G G free", "psi F2 G free"), "psi G G free", "psi G F1 free")
    nf = nf + tc_no("6a  (e) with m = 2", tc_j(L), efl, tc_me("G"))
    L = tc_ins(tc_ins(tc_ins(D, "psi G1 G1 free", "psi G1 F1 free"), "psi G1 G1 free", "psi G1 F2 free"), "psi G1 G1 free", "psi G1 F3 free")
    nf = nf + tc_no("6b  (e) with m = 3, on G1", tc_j(L), efl3, tc_me("G1"))

    // within-block psi count m(m-1)/2: a missing row is a constraint (release A's text)
    nf = nf + tc_no("7a  pure block, psi row missing", tc_j(tc_del(tc_in_pure2("psi F2 F1 free"), "psi F2 F1 free")), efl, tc_cov())
    nf = nf + tc_no("7b  block + G, psi F2 F1 missing", tc_j(tc_del(B, "psi F2 F1 free")), efl, tc_cov())
    nf = nf + tc_no("7c  m = 3, psi F3 F2 missing", tc_j(tc_del(D, "psi F3 F2 free")), efl3, tc_cov())

    // df < 0: pure block (release A's text), then any other model
    L = (("factor F1 F2 F3 F4", tc_indl(1, 6)),
         tc_lam("F1", tc_ys(1, 6), J(1, 0, "")), tc_lam("F2", tc_ys(1, 6), J(1, 0, "")),
         tc_lam("F3", tc_ys(1, 6), J(1, 0, "")), tc_lam("F4", tc_ys(1, 6), J(1, 0, "")),
         ("metric unitvariance F1", "metric unitvariance F2", "metric unitvariance F3", "metric unitvariance F4",
          "psi F2 F1 free", "psi F3 F1 free", "psi F3 F2 free", "psi F4 F1 free", "psi F4 F2 free", "psi F4 F3 free"))
    nf = nf + tc_no("8a  pure block, 4 factors on 6 items", tc_j(L), "F1 F2 F3 F4",
                    "efa(): 4 factors on 6 indicators leave df = -3; the model is not identified.")
    nf = nf + tc_no("8b  non-pure model, df = -1", tc_j(tc_in_df2(5)), efl,
                    "efa(): the model leaves df = -1; it is not identified.")
    return(nf)
}

// ---- check 4: one case, both metrics ----

real scalar tc_get(string scalar c, string scalar q, string scalar l)
{
    external string colvector TC_C, TC_Q, TC_L
    external real colvector TC_V
    real colvector k

    k = selectindex((TC_C :== c) :& (TC_Q :== q) :& (TC_L :== l))
    if (rows(k) != 1) {
        return(.)
    }
    return(TC_V[k])
}

// the echelon text of one block: every block loading free except 'fixed 0' on block items 1..k-1
// for the k-th block factor (block items = items with a lambda line on the first block factor, in
// ind order); every within-block psi 'fixed 0'; exactly m(m-1)/2 of each. Returns the failure count.
real scalar tc_echelon(string scalar out, string rowvector efa)
{
    string rowvector lines, w, fac, ind, bf, bi
    real rowvector kk, jj
    real scalar i, j, k, m, nl, nz, np, bad, isfixed, wantfixed

    lines = select(tokens(out, ";"), tokens(out, ";") :!= ";")
    nl    = cols(lines)
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    bf    = J(1, 0, "")
    for (k = 1; k <= cols(fac); k++) {
        if (anyof(efa, fac[k])) {
            bf = bf, fac[k]
        }
    }
    m  = cols(bf)
    bi = J(1, 0, "")
    for (j = 1; j <= cols(ind); j++) {
        for (i = 3; i <= nl; i++) {
            w = tokens(lines[i])
            if (w[1] == "lambda") {
                if (w[2] == bf[1]) {
                    if (w[3] == ind[j]) {
                        bi = bi, ind[j]
                    }
                }
            }
        }
    }
    nz  = 0
    np  = 0
    bad = 0
    for (i = 3; i <= nl; i++) {
        w = tokens(lines[i])
        if (w[1] == "lambda") {
            if (anyof(bf, w[2])) {
                kk = selectindex(bf :== w[2])
                jj = selectindex(bi :== w[3])
                if (cols(jj) != 1) {
                    printf("{err}    echelon: %s is not a block item (a block factor loads on an outside item)\n", w[3])
                    bad++
                    continue
                }
                isfixed = 0
                if (w[4] == "fixed") {
                    if (cols(w) >= 5) {
                        isfixed = (w[5] == "0")
                    }
                }
                wantfixed = (jj[1] < kk[1])
                if (isfixed != wantfixed) {
                    printf("{err}    echelon: %s, want %s\n", lines[i], (wantfixed ? "fixed 0" : "free"))
                    bad++
                }
                nz = nz + isfixed
            }
        }
        else if (w[1] == "psi") {
            if (anyof(bf, w[2]) & anyof(bf, w[3])) {
                np++
                isfixed = 0
                if (w[4] == "fixed") {
                    if (cols(w) >= 5) {
                        isfixed = (w[5] == "0")
                    }
                }
                if (!isfixed) {
                    printf("{err}    echelon: %s, want fixed 0\n", lines[i])
                    bad++
                }
            }
        }
    }
    if (nz != m * (m - 1) / 2) {
        printf("{err}    echelon: %f fixed 0 block loadings, want %f\n", nz, m * (m - 1) / 2)
        bad++
    }
    if (np != m * (m - 1) / 2) {
        printf("{err}    echelon: %f within-block psi lines, want %f\n", np, m * (m - 1) / 2)
        bad++
    }
    return(bad)
}

// canonical texts (marker, unitvariance) of one C4 case -> echelon text -> fit -> df and T3
real scalar tc_fitcase(string scalar c, string scalar canonM, string scalar canonU,
                       string scalar efalist, string scalar vars, real scalar K)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit    scalar fit
    string rowvector cs, mts
    string scalar out
    real matrix Y
    real scalar nf, i, p, r, dfx, t3x, e

    nf  = 0
    cs  = (canonM, canonU)
    mts = ("marker", "unitvariance")
    dfx = tc_get(c, "test", "df")
    t3x = tc_get(c, "test", "T3")
    if (missing(dfx) | missing(t3x)) {
        printf("{err}  case %s: the fixture has no unique test/df or test/T3 row\n", c)
        return(1)
    }
    Y  = st_data(., tokens(vars))
    p  = cols(Y)
    st = dwls_sample_stats(Y, J(p, 1, K))
    for (i = 1; i <= 2; i++) {
        st_local("efamsg", "<unset>")
        st_local("efaout", "<unset>")
        out = dwlsmv_m11_efa_canon(cs[i], efalist)
        if (st_local("efamsg") != "") {
            printf("{err}  case %s %s: refused or efamsg not set: '%s'\n", c, mts[i], st_local("efamsg"))
            nf++
            continue
        }
        if (st_local("efaout") != "1") {
            printf("{err}  case %s %s: efaout is '%s', want '1'\n", c, mts[i], st_local("efaout"))
            nf++
        }
        e = tc_echelon(out, tokens(efalist))
        nf = nf + e
        par = dwls_identify(subinstr(out, ";", char(10)), st.map)
        fit = dwls_fit(st, par)
        if (fit.converged != 1) {
            printf("{err}  case %s %s: dwls_fit() did not converge\n", c, mts[i])
            nf++
            continue
        }
        dwls_inference(fit)
        r = dwlsmv_gapratio(fit.T3, t3x, 1e-6, 1e-5)
        printf("{txt}  case %s %s: p %g, npar %g, df %g vs %g, T3 %14.8f vs %14.8f, ratio %8.2e of the test-statistic tier; (N-1)F %12.6f vs T %12.6f\n",
               c, mts[i], p, par.npar, fit.T3_df, dfx, fit.T3, t3x, r, (st.N - 1) * fit.fmin, tc_get(c, "test", "T"))
        if (fit.T3_df != dfx) {
            printf("{err}  case %s %s: df %g, fixture %g\n", c, mts[i], fit.T3_df, dfx)
            nf++
        }
        if (!(r <= 1)) {
            printf("{err}  case %s %s: T3 ratio %g of the tier\n", c, mts[i], r)
            nf++
        }
    }
    return(nf)
}

end

* ---- 1. successes ---------------------------------------------------------------------------------
display as text "1. the echelon text, exact"
local n 0
capture noisily mata: st_local("n", strofreal(tc_u_ok()))
if _rc {
    display as error "  1. tc_u_ok() aborted, rc " _rc
    local ++nfail
}
local nfail = `nfail' + `n'

* ---- 2. refusals, exact texts ----------------------------------------------------------------------
display as text "2. refusals, exact texts (first failure, in the specified order)"
local n 0
capture noisily mata: st_local("n", strofreal(tc_u_h()))
if _rc {
    display as error "  2. tc_u_h() aborted, rc " _rc
    local ++nfail
}
local nfail = `nfail' + `n'
local n 0
capture noisily mata: st_local("n", strofreal(tc_u_g()))
if _rc {
    display as error "  2. tc_u_g() aborted, rc " _rc
    local ++nfail
}
local nfail = `nfail' + `n'

* ---- 3. surface through dwlsmv on esem_i.csv ----------------------------------------------------------
display as text "3. surface, rc 198 with the message in the log; rc 498 for sem's own refusal"
tc_load

local pb "(F1 F2 -> y1-y6)"
local pg "(G -> y7-y9)"

* the message texts come from the same builders as check 2
mata: st_local("mb",  tc_mb("G", "F1", "F2"))
mata: st_local("md",  tc_md("G", "F1", "F2"))
mata: st_local("mg",  tc_mg("y6", "F1", "F2"))
mata: st_local("mh1", tc_h("the loading of y1 on F1"))
mata: st_local("mh2", tc_h("the path G <- F1"))
mata: st_local("mh3", tc_h("the covariance of F1 and G"))
mata: st_local("m2",  tc_m2("F1", "G"))
mata: st_local("me",  tc_me("G"))

* 3a (b): a path from F1 only
tc_ref "3a  (b) (G <- F1)" 198 "`mb'" dwlsmv `pb' `pg' (G <- F1), efa(F1 F2)
local nfail = `nfail' + `tc_bad'
* 3b (d): cov(F2*G@0) leaves G covarying with F1 only (a fixed 0 leaves no psi row)
tc_ref "3b  (d) cov(F2*G@0)" 198 "`md'" dwlsmv `pb' `pg', cov(F2*G@0) efa(F1 F2)
local nfail = `nfail' + `tc_bad'
* 3c (g): y6 on F1 only
tc_ref "3c  (g) y6 on F1 only" 198 "`mg'" dwlsmv (F1 -> y1-y6) (F2 -> y1-y5) `pg' (G <- F1 F2), efa(F1 F2)
local nfail = `nfail' + `tc_bad'
* 3d (h): a marker on a block item (the loading of y1 on F1 fixed at 1)
tc_ref "3d  (h) (y1 <- F1@1 F2)" 198 "`mh1'" dwlsmv (y1 <- F1@1 F2) (y2 y3 y4 y5 y6 <- F1 F2) `pg' (G <- F1 F2), efa(F1 F2)
local nfail = `nfail' + `tc_bad'
* 3e (h): a path fixed at .5
tc_ref "3e  (h) (G <- F1@.5 F2)" 198 "`mh2'" dwlsmv `pb' `pg' (G <- F1@.5 F2), efa(F1 F2)
local nfail = `nfail' + `tc_bad'
* 3f (h): an equality through the block, refused by dwlsmv_tr_efatie
tc_ref "3f  (h) tie (G <- F1@a F2@a)" 198 "`mh2'" dwlsmv `pb' `pg' (G <- F1@a F2@a), efa(F1 F2)
local nfail = `nfail' + `tc_bad'
* 3g (h): a covariance fixed at .3
tc_ref "3g  (h) cov(F1*G@.3)" 198 "`mh3'" dwlsmv `pb' `pg', cov(F1*G@.3) efa(F1 F2)
local nfail = `nfail' + `tc_bad'
* 3h: a path into the block
tc_ref "3h  (F1 <- G)" 198 "`m2'" dwlsmv `pb' `pg' (F1 <- G), efa(F1 F2)
local nfail = `nfail' + `tc_bad'
* 3i: case i's model is accepted by Module 11 and, since session 14, fitted through the rotation
tc_fit "3i  case i's model fits" dwlsmv `pb' `pg' (G <- F1 F2), efa(F1 F2)
local nfail = `nfail' + `tc_bad'
* 3j: a pure block plus a residual covariance is efaout 1; it fits too
tc_fit "3j  pure block + cov(e.y1*e.y2) fits" dwlsmv `pb', cov(e.y1*e.y2) efa(F1 F2)
local nfail = `nfail' + `tc_bad'

* 3k (e): sem itself refuses (rc 498, probed 2026-12-07), so Module 11's own text is never reached
foreach sp in "cov(F1*G)" "cov(F1*e.G)" {
    tc_run "`me'" dwlsmv `pb' `pg' (G <- F1 F2), `sp' efa(F1 F2)
    if r(rc) != 498 | r(found) {
        display as error "  3k  (e) `sp': rc " r(rc) " (want 498); (e) text found " r(found) " (want 0)"
        local ++nfail
    }
    else {
        display as text "  3k  (e) `sp': rc 498, sem's own refusal, the (e) text absent"
    }
}
* 3l: cov(F1*e.G) with G exogenous and no paths: sem's own refusal, rc 498, as for B5's endogenous
* case in 3k (spec D4: no error term may covary with an exogenous variable). Run 2026-12-07: rc 498.
capture dwlsmv `pb' `pg', cov(F1*e.G) efa(F1 F2)
display as text "  3l  cov(F1*e.G) with G exogenous: rc " _rc
if _rc != 498 {
    display as error "  3l: rc " _rc ", not 498"
    local ++nfail
}

* 3m: a pure block under each metric runs and posts the default fit's e(b)
tc_load
capture noisily quietly dwlsmv `pb', efa(F1 F2)
if _rc {
    display as error "  3m  the default pure-block fit failed, rc " _rc
    local ++nfail
}
else {
    tempname b0 bm
    matrix `b0' = e(b)
    local nm0 : colfullnames `b0'
    foreach mt in unitvariance marker {
        capture noisily quietly dwlsmv `pb', efa(F1 F2) metric(`mt')
        if _rc {
            display as error "  3m  pure block with metric(`mt'): rc " _rc ", want 0"
            local ++nfail
            continue
        }
        matrix `bm' = e(b)
        local nmm : colfullnames `bm'
        local d = mreldif(`b0', `bm')
        display as text "  3m  pure block, metric(`mt'): e(converged) " e(converged) ", mreldif of e(b) against the default " %9.2e `d' " (1e-10)"
        if e(converged) != 1 | "`nmm'" != "`nm0'" | missing(`d') | `d' > 1e-10 {
            display as error "  3m  metric(`mt'): e(b) not the default fit's"
            local ++nfail
        }
    }
}

* ---- 4. the six C4 cases, translate -> canon -> fit, T3 and df against lavaan ----------------------
* Each model in sem syntax is gen_esem_data.R's pat_* list: block F1..Fm on items y1..y3m (every
* block item on every block factor); loads outside the block from pat$loads; paths from pat$paths;
* covs from pat$covs (sem frees the exogenous latent covariances by default, so a model with covs
* has no path or cov() for them); rescovs from pat$rescovs.
display as text "4. the six C4 cases against lavaan_esem.csv (T3 at 1e-6 abs + 1e-5 rel, df exact)"
* i:   pat_i: G <- F1, F2; G on y7-y9; 4 categories
tc_case i  4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" ""
local nfail = `nfail' + `tc_bad'
* ii:  pat_ii: m = 3, G1 on y10-y12, G2 on y13-y15; G1 <- F1 F2 F3, G2 <- F1 F2 F3 G1; 4 categories
tc_case ii 4 "F1 F2 F3" "(F1 F2 F3 -> y1-y9) (G1 -> y10-y12) (G2 -> y13-y15) (G1 <- F1 F2 F3) (G2 <- F1 F2 F3 G1)" ""
local nfail = `nfail' + `tc_bad'
* iii: pat_iii: G exogenous, covs F1~~G, F2~~G (sem's default), no paths; 4 categories
tc_case iii 4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9)" ""
local nfail = `nfail' + `tc_bad'
* iv:  case i's pattern, binary (2 categories)
tc_case iv 2 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)" ""
local nfail = `nfail' + `tc_bad'
* sh:  pat_sh = pat_i plus y4<-G (a shared item; G listed y7 y8 y9 y4 so the marker stays y7)
tc_case sh 4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7 y8 y9 y4) (G <- F1 F2)" ""
local nfail = `nfail' + `tc_bad'
* rc:  pat_rc = pat_iii plus rescov y2~~y5 (block-block) and y3~~y8 (block-outside)
tc_case rc 4 "F1 F2" "(F1 F2 -> y1-y6) (G -> y7-y9)" "cov(e.y2*e.y5 e.y3*e.y8)"
local nfail = `nfail' + `tc_bad'

adopath - "`here'/src/ado"
adopath - "`here'/build"

if `nfail' {
    display as error _n "test_esem_canon: `nfail' failure(s)"
    exit 9
}
display as result "test_esem_canon: the echelon text of an efa() block inside a structural model is exact on the closed patterns, every open pattern is refused with its own text, the surface refuses with rc 198 (sem's own 498 for (e)), a pure block runs under either metric, and the six C4 cases fit at lavaan's df and T3 under both metrics"
exit 0
