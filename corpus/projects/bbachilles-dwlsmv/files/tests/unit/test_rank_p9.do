*! Run of record per docs/notes/residual-covariances/prereg-p9.md §6 (this file's SHA-256 is recorded there); before hashing it ran only as out-of-domain smoke copies (2026-11-24). Result: result-p9.md.
*!
*! The rank study, P9: runs docs/notes/residual-covariances/prereg-p9.md section 3 exactly
*! (model of section 1, the dataset fixtures/data/rescov_p9.csv of section 2, acceptance of
*! section 3 step 4, diagnostics of section 3a, decision rule of section 5). No model, constant or
*! criterion differs from the frozen file. Stage 2 of that file adds this file's SHA-256 before
*! the run.
*!
*! P9: one factor F, four ordinal indicators with four categories, metric unitvariance F, four
*! free lambdas, rescov y2 y1 free and rescov y4 y3 free. 18 free parameters (12 tau, 4 lambda,
*! 2 rescov) against 18 sample statistics, so the count passes.
*!
*! Acceptance (the one deciding criterion): dwls_identify() refuses with rc 3498 exactly, at the
*! rank check (not the count check), and the ranks read from the Technical detail line of
*! production's own report (the line "rank(Delta) is <k0> at the starting values and <k2> at a
*! second point") are 17 and 17. The test computes NO rank of its own and does NOT re-implement
*! the theta(2) shift. Stage 1 (dwls_sample_stats) runs on the real data first; a failure there
*! is F4, "inconclusive, operational", printed as such and not as a mismatch.
*!
*! Data coding. rescov_p9.csv is coded 1..4 (gen_rescov.R: findInterval + 1); dwls_sample_stats()
*! wants 0..K-1, so every entry is reduced by 1, as test_inference_rescov.do does for
*! rescov_long.csv. lavaan treats the items as ordered, so its fit is invariant to the recoding.
*!
*! The MODEL LIST block below is the only place that names the model, its item subset, its
*! predicted class and its hand-counted free-parameter count. An out-of-domain smoke copy
*! replaces that block and nothing else (see smoke_controls.md).
*!
*! Diagnostics (section 3a), printed and never failing: D-a the second point's singular-value
*! ratio from the Technical detail line; D-b / D-c production's refusal text echoed verbatim
*! (the null directions are the "Set k of m" lines, and whether both rescov names appear is read
*! there); D-c whether the "stayed at" text, the no-hint text and the path-and-disturbance hint
*! appear. D-d (lavaan) and D-e (the command path) are not part of this file.
*!
*! Test return codes: exit 0 = pass, exit 9 = mismatch, F4, or count difference.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

local srcs : dir "src/mata" files "*.mata"
local srcs : list clean srcs
local types dwlsmv_types.mata
local srcs : list srcs - types
local load src/mata/dwlsmv_types.mata
foreach f of local srcs {
    local load `load' src/mata/`f'
}
foreach f of local load {
    quietly do "`f'"
}

mata:

// ===== BEGIN MODEL LIST (the only block an out-of-domain smoke copy replaces) ============

string rowvector rk_ids()
{
    return(("P9"))
}

// Outputs (by reference): the canonical lines, the number of leading items of the data used
// (y1..y<nitems>), categories per item, predicted class (A0, A2, R or C), predicted ranks
// (R only, else missing), hand-counted number of free parameters (prereg section 1).
void rk_model(string scalar id, string rowvector lines, real scalar nitems, real scalar K,
              string scalar pcls, real scalar pk0, real scalar pk2, real scalar npar_exp)
{
    if (id == "P9") {
        nitems   = 4
        K        = 4
        pcls     = "R"
        pk0      = 17
        pk2      = 17
        npar_exp = 18
        lines = ("factor F", "ind y1 y2 y3 y4",
                 "lambda F y1 free", "lambda F y2 free", "lambda F y3 free", "lambda F y4 free",
                 "metric unitvariance F", "rescov y2 y1 free", "rescov y4 y3 free")
    }
    else {
        _error("test_rank_p9: unknown model id")
    }
}

// ===== END MODEL LIST =====================================================================

end

mata:

// ---- helpers (no model content below this line) ----------------------------------------

string scalar rk_join(string rowvector lines)
{
    string scalar s
    real scalar i

    s = ""
    for (i = 1; i <= cols(lines); i++) {
        s = s + lines[i] + char(10)
    }
    return(s)
}

string scalar rk_slurp(string scalar path)
{
    real scalar fh
    string scalar line, out

    fh  = fopen(path, "r")
    out = ""
    while ((line = fget(fh)) != J(0, 0, "")) {
        out = out + line + char(10)
    }
    fclose(fh)
    return(out)
}

// The log as one line: newlines become blanks, so a message that production wraps over two
// lines (the Technical detail sentence does) can be searched as one string.
string scalar rk_flat(string scalar path)
{
    return(subinstr(rk_slurp(path), char(10), " ", .))
}

// The text between the first pre and the next post after it, trimmed; "" if either is absent.
string scalar rk_between(string scalar t, string scalar pre, string scalar post)
{
    real scalar p, q
    string scalar s

    p = strpos(t, pre)
    if (p == 0) {
        return("")
    }
    s = substr(t, p + strlen(pre), strlen(t))
    q = strpos(s, post)
    if (q == 0) {
        return("")
    }
    return(strtrim(substr(s, 1, q - 1)))
}

// The last blank-delimited token before marker, as a number; missing if absent.
real scalar rk_tokbefore(string scalar t, string scalar marker)
{
    real scalar p
    string rowvector tk

    p = strpos(t, marker)
    if (p <= 1) {
        return(.)
    }
    tk = tokens(substr(t, 1, p - 1))
    if (cols(tk) == 0) {
        return(.)
    }
    return(strtoreal(tk[cols(tk)]))
}

// 0 if Y has no missing value, only integers, and every entry in lo..hi; else 1, 2 or 3.
real scalar rk_datachk(real matrix Y, real scalar lo, real scalar hi)
{
    if (missing(Y) > 0) {
        return(1)
    }
    if (any(Y :!= floor(Y))) {
        return(2)
    }
    if (min(Y) < lo | max(Y) > hi) {
        return(3)
    }
    return(0)
}

// The log text, verbatim, one indented line each, so the run's own log carries what
// production printed (the per-pattern log is a tempfile and is gone afterwards).
void rk_echo(string scalar path)
{
    real scalar fh
    string scalar line

    fh = fopen(path, "r")
    while ((line = fget(fh)) != J(0, 0, "")) {
        printf("{txt}      | %s\n", line)
    }
    fclose(fh)
}

// Stage 1 on the real data, then dwls_identify() on the canonical text. Nothing is computed
// here beyond the passing-point read: no rank, no theta(2). The stage marker tells the caller
// where an abort happened (s1 = Stage 1 or map = class F4; id = production's identification).
// A return means dwls_identify() admitted the model.
void rk_run(string scalar id, real matrix Y)
{
    string rowvector lines
    string scalar pcls, pt
    real scalar nitems, K, pk0, pk2, npar_exp, dev
    real colvector il
    struct dwlsmv_stage1 scalar st1
    struct dwlsmv_parmap scalar par

    rk_model(id, lines, nitems, K, pcls, pk0, pk2, npar_exp)

    st_local("rk_stage", "s1")
    st1 = dwls_sample_stats(Y[., 1..nitems], J(nitems, 1, K))
    st_local("rk_D", strofreal(st1.map.D))

    st_local("rk_stage", "id")
    par = dwls_identify(rk_join(lines), st1.map)

    st_local("rk_stage", "done")
    st_local("rk_npar", strofreal(par.npar))

    // Passing point (prereg-p1p8 section 3 step 3): production writes theta(2) into par.value
    // when theta(2) is what passes; every free lambda at its theta(0) start 0.7 means theta(0).
    il = selectindex((par.ptype :== 1) :& (par.free :== 1))
    if (rows(il) == 0) {
        pt  = "none"
        dev = .
    }
    else {
        if (missing(par.value[il]) > 0) {
            pt  = "missing"
            dev = .
        }
        else {
            dev = max(abs(par.value[il] :- 0.7))
            if (dev <= 1e-12) {
                pt = "theta0"
            }
            else {
                pt = "theta2"
            }
        }
    }
    st_local("rk_pt", pt)
    st_local("rk_dev", strofreal(dev))
}

// One report line per pattern, then production's own text and the diagnostics.
// Returns 0 = observed class equals predicted (MATCH), 1 = MISMATCH, 2 = F4 / unclassified.
// Sets local rk_cbad = 1 when the hand counts of the model table (npar, D) are not the observed.
real scalar rk_report(string scalar id, real scalar rc, string scalar lgpath)
{
    string rowvector lines
    string scalar pcls, ocls, stage, pt, t, pred, obs, verdict, ptxt
    real scalar nitems, K, pk0, pk2, npar_exp, D, D_exp, npar_obs, k0, k2
    real scalar hascount, hasrank, match, smin, smax, cbad

    rk_model(id, lines, nitems, K, pcls, pk0, pk2, npar_exp)
    D_exp = nitems * (K - 1) + nitems * (nitems - 1) / 2
    pred  = pcls
    if (pcls == "R") {
        pred = "R(" + strofreal(pk0) + "," + strofreal(pk2) + ")"
    }
    st_local("rk_cbad", "0")
    t     = rk_flat(lgpath)
    stage = st_local("rk_stage")

    // F4: Stage 1, the map or the model build failed. Not a rank decision.
    if (stage == "" | stage == "s1") {
        printf("{err}%-4s rc %4.0f  F4 inconclusive, operational: Stage 1 or the map failed (predicted %s)\n",
               id, rc, pred)
        rk_echo(lgpath)
        return(2)
    }
    if (rc != 0 & rc != 3498) {
        printf("{err}%-4s rc %4.0f  F4 inconclusive, operational: rc is neither 0 nor 3498 (predicted %s)\n",
               id, rc, pred)
        rk_echo(lgpath)
        return(2)
    }

    D        = strtoreal(st_local("rk_D"))
    npar_obs = .
    k0       = .
    k2       = .
    ocls     = "?"
    pt       = ""
    ptxt     = ""
    hascount = (strpos(t, "more free parameters than sample statistics") > 0)
    hasrank  = (strpos(t, "Delta is rank deficient") > 0)

    if (rc == 0) {
        pt       = st_local("rk_pt")
        npar_obs = strtoreal(st_local("rk_npar"))
        if (pt == "theta0") {
            ocls = "A0"
        }
        else if (pt == "theta2") {
            ocls = "A2"
        }
        else {
            ocls = "A?"
        }
        ptxt = " point " + pt + " (max |lambda - 0.7| " + st_local("rk_dev") + ")"
    }
    else {
        if (hascount & !hasrank) {
            ocls     = "C"
            npar_obs = rk_tokbefore(t, " free parameter(s) against")
        }
        else if (hasrank & !hascount) {
            ocls     = "R"
            k0       = strtoreal(rk_between(t, "rank(Delta) is", "at the starting values and"))
            k2       = strtoreal(rk_between(t, "at the starting values and", "at a second"))
            npar_obs = strtoreal(rk_between(t, "point, with", "free parameters"))
        }
        else {
            printf("{err}%-4s rc %4.0f  F4/unclassified: rc 3498 with neither the count nor the rank message (predicted %s)\n",
                   id, rc, pred)
            rk_echo(lgpath)
            return(2)
        }
    }

    match = 0
    if (pcls == "R") {
        if (ocls == "R") {
            if (k0 == pk0 & k2 == pk2) {
                match = 1
            }
        }
    }
    else {
        if (ocls == pcls) {
            match = 1
        }
    }

    obs = ocls
    if (ocls == "R") {
        obs = "R(" + strofreal(k0) + "," + strofreal(k2) + ")"
    }
    verdict = "MISMATCH"
    if (match) {
        verdict = "MATCH"
    }
    printf("{txt}%-4s rc %4.0f  observed %-9s%s  predicted %-9s  %s\n",
           id, rc, obs, ptxt, pred, verdict)

    cbad = 0
    if (npar_obs != npar_exp | D != D_exp) {
        cbad = 1
    }
    st_local("rk_cbad", strofreal(cbad))
    printf("{txt}      counts: npar observed %s, hand count %s; D observed %s, formula %s%s\n",
           strofreal(npar_obs), strofreal(npar_exp), strofreal(D), strofreal(D_exp),
           (cbad ? "  COUNT DIFFERS from the model table" : ""))

    // Diagnostics, never failing (prereg section 3a).
    if (rc == 3498 & ocls == "R") {
        smin = strtoreal(rk_between(t, "singular value there is", "(largest:"))
        smax = strtoreal(rk_between(t, "(largest:", "). Singular"))
        if (missing(smin) | missing(smax) | smax == 0) {
            printf("{txt}      D-a: smallest/largest singular value not parsed from the Technical detail line\n")
        }
        else {
            printf("{txt}      D-a: second point: smallest %s, largest %s, ratio %s (theta(0) values are not printed)\n",
                   strofreal(smin), strofreal(smax), strofreal(smin / smax))
        }
    }
    else {
        printf("{txt}      D-a: no singular values printed (production prints them on a rank refusal only)\n")
    }
    printf("{txt}      D-c: stayed-at text %1.0f, no-hint text %1.0f, path-and-disturbance hint %1.0f (1 = present in the log)\n",
           (strpos(t, "stayed at") > 0), (strpos(t, "The problem remained when the starting values were changed") > 0),
           (strpos(t, "frees both a path and a disturbance covariance") > 0))
    if (id == "P6") {
        printf("{txt}      D-d: P6 admitted without a singular-value line; production prints no ratio on admission\n")
    }
    if (rc == 3498) {
        printf("{txt}      D-b / D-c: production's text, verbatim (null directions are the Set k of m lines)\n")
        rk_echo(lgpath)
    }
    return(1 - match)
}

end

// ---- provenance (prereg-p9 section 3a item 4) -----------------------------------------------
display as text "test_rank_p9: Stata " c(stata_version) " " c(flavor) ", processors " c(processors) ", " c(os) ", " c(current_date)
display as text "test_rank_p9: data fixtures/data/rescov_p9.csv (record the commit under test and the manifest entry beside the result)"
capture quietly checksum "fixtures/data/rescov_p9.csv"
if !_rc {
    display as text "test_rank_p9: Stata checksum of rescov_p9.csv " r(checksum) ", " r(filelen) " bytes"
}

// ---- data: stringcols(_all), explicit conversion, codes 1..4 -> 0..3 --------------------------
capture noisily import delimited using "fixtures/data/rescov_p9.csv", clear varnames(1) ///
    delimiters(",") stringcols(_all)
if _rc {
    display as error "test_rank_p9: F4 inconclusive, operational: rescov_p9.csv could not be read (rc " _rc ")"
    exit 9
}
mata: Y = strtoreal(st_sdata(., ("y1", "y2", "y3", "y4")))
mata: st_local("dchk", strofreal(rk_datachk(Y, 1, 4)))
mata: st_local("nobs", strofreal(rows(Y)))
if `dchk' != 0 {
    display as error "test_rank_p9: F4 inconclusive, operational: rescov_p9.csv failed the data check (code `dchk': 1 missing, 2 non-integer, 3 outside 1..4)"
    exit 9
}
// rescov_p9.csv is coded 1..4; dwls_sample_stats() wants 0..K-1.
mata: Y = Y :- 1
mata: st_local("dchk", strofreal(rk_datachk(Y, 0, 3)))
if `dchk' != 0 {
    display as error "test_rank_p9: F4 inconclusive, operational: recoded data outside 0..3"
    exit 9
}
display as text "test_rank_p9: N = `nobs', four items recoded from 1..4 to 0..3"

// ---- the pattern ---------------------------------------------------------------------------------
mata: st_local("ids", invtokens(rk_ids()))
local nids 0
local nmatch 0
local nmis 0
local nf4 0
local ncbad 0
tempfile lg
foreach id of local ids {
    local ++nids
    local rk_stage ""
    local rk_pt ""
    local rk_dev ""
    local rk_npar ""
    local rk_D ""
    local rk_cbad 0
    quietly log using "`lg'", text replace name(rk)
    capture noisily mata: rk_run("`id'", Y)
    local rc = _rc
    quietly log close rk
    mata: st_local("res", strofreal(rk_report("`id'", `rc', st_local("lg"))))
    if `res' == 0 {
        local ++nmatch
    }
    else if `res' == 1 {
        local ++nmis
    }
    else {
        local ++nf4
    }
    if `rk_cbad' == 1 {
        local ++ncbad
    }
}

display as text _n "test_rank_p9: `nids' pattern(s); MATCH `nmatch', MISMATCH `nmis', F4/unclassified `nf4', count differs `ncbad'"
if `nf4' > 0 {
    display as error "test_rank_p9: F4 inconclusive, operational; this is not a mismatch of the derivation. Fix the cause and run once more on the same model and data (prereg section 5)."
}
if `nmis' > 0 {
    display as error "test_rank_p9: FAIL, not rank 17 of 18 at both points with rc 3498 (prereg section 5: G-ID stop, reported, not re-run)"
}
if `ncbad' > 0 {
    display as error "test_rank_p9: observed parameter count or statistic count differs from the hand count of prereg section 1"
}
if `nf4' > 0 | `nmis' > 0 | `ncbad' > 0 {
    exit 9
}
display as result "test_rank_p9: pass -- rank 17 of 18 at the starting values and at the second point, rc 3498"
exit 0
