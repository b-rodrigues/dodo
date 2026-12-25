*! Run of record per docs/notes/residual-covariances/prereg-p1p8.md §6 (this file's SHA-256 is recorded there); before hashing it ran only as out-of-domain smoke copies (2026-11-24). Result: result-p1p8.md.
*!
*! The rank study, P1-P8: runs docs/notes/residual-covariances/prereg-p1p8.md section 3 exactly
*! (models of section 1, Case E data of section 2, classes A0 / A2 / R(k0,k2) / C, predicted
*! classes of the slot S1 table, diagnostics D-a to D-d of section 3a, decision rule of section 5).
*! No model, constant or criterion differs from the frozen file. Stage 2 of that file adds this
*! file's SHA-256 before the run.
*!
*! What it does. For each of P1, P2, P3, P4, P5, P6, P7a, P7b, P8: Stage 1 (dwls_sample_stats)
*! on the committed fixtures/data/case_E.csv (P1 on y1-y3, P2 and P3 on y1-y4, the rest on y1-y6,
*! three categories each, coded 0..2 as committed), then dwls_identify() on the canonical text
*! with that map, under capture noisily with a log open. Observed, all from production and with
*! NO rank and NO theta(2) computed here:
*!   - the return code;
*!   - on refusal, which check refused (count message or rank message), and for a rank refusal
*!     both ranks parsed from the Technical detail line (dwlsmv_id_rank.mata, the line that begins
*!     "rank(Delta) is <k0> at the starting values and <k2> at a second point");
*!   - on admission, which point passed: every free lambda (ptype 1) equal to its theta(0) start
*!     0.7 (to 1e-12) means theta(0); any other value means production wrote theta(2).
*! The observed class is compared with the predicted class (the block below). The study passes
*! when all nine match. A pattern whose Stage 1, map or build fails is F4, "inconclusive,
*! operational", printed as such and not as a mismatch; the file still exits 9.
*!
*! The MODEL LIST block below is the only place that names a model, its item subset, its
*! predicted class and its hand-counted free-parameter count. An out-of-domain smoke copy
*! replaces that block and nothing else (see smoke_controls.md).
*!
*! Diagnostics (section 3a), printed and never failing: D-a the second point's singular-value
*! ratio where production prints it; D-b the null directions as printed (production's text is
*! echoed verbatim for each refusal); D-c whether the "stayed at" text, the no-hint text and the
*! path-and-disturbance hint appear; D-d P6 is admitted, so production prints no ratio.
*!
*! Test return codes: exit 0 = pass, exit 9 = any mismatch, any F4, any count difference.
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
    return(("P1", "P2", "P3", "P4", "P5", "P6", "P7a", "P7b", "P8"))
}

// Outputs (by reference): the canonical lines, the number of leading items of Case E used
// (y1..y<nitems>), categories per item, predicted class (A0, A2, R or C), predicted ranks
// (R only, else missing), hand-counted number of free parameters (prereg section 1 table).
void rk_model(string scalar id, string rowvector lines, real scalar nitems, real scalar K,
              string scalar pcls, real scalar pk0, real scalar pk2, real scalar npar_exp)
{
    string rowvector l6, uv, res3

    K   = 3
    pk0 = .
    pk2 = .
    l6  = ("lambda F1 y1 free", "lambda F1 y2 free", "lambda F1 y3 free",
           "lambda F2 y4 free", "lambda F2 y5 free", "lambda F2 y6 free")
    uv  = ("metric unitvariance F1", "metric unitvariance F2")
    res3 = ("rescov y4 y1 free", "rescov y5 y2 free", "rescov y6 y3 free")

    if (id == "P1") {
        nitems = 3
        pcls   = "C"
        npar_exp = 10
        lines = ("factor F", "ind y1 y2 y3",
                 "lambda F y1 free", "lambda F y2 free", "lambda F y3 free",
                 "metric unitvariance F", "rescov y2 y1 free")
    }
    else if (id == "P2") {
        nitems = 4
        pcls   = "A0"
        npar_exp = 13
        lines = ("factor F", "ind y1 y2 y3 y4",
                 "lambda F y1 free", "lambda F y2 free", "lambda F y3 free", "lambda F y4 free",
                 "metric unitvariance F", "rescov y2 y1 free")
    }
    else if (id == "P3") {
        nitems = 4
        pcls   = "A2"
        npar_exp = 14
        lines = ("factor F1 F2", "ind y1 y2 y3 y4",
                 "lambda F1 y1 free", "lambda F1 y2 free",
                 "lambda F2 y3 free", "lambda F2 y4 free",
                 uv, "psi F2 F1 free", "rescov y3 y1 free")
    }
    else if (id == "P4") {
        nitems = 6
        pcls   = "A0"
        npar_exp = 22
        lines = ("factor F1 F2", "ind y1 y2 y3 y4 y5 y6", l6, uv, "psi F2 F1 free", res3)
    }
    else if (id == "P5") {
        nitems = 6
        pcls   = "A0"
        npar_exp = 22
        lines = ("factor F1 F2", "ind y1 y2 y3 y4 y5 y6",
                 "lambda F1 y2 free", "lambda F1 y3 free",
                 "lambda F2 y5 free", "lambda F2 y6 free",
                 "psi F1 F1 free", "psi F2 F2 free", "psi F2 F1 free",
                 "metric marker F1 y1", "metric marker F2 y4", res3)
    }
    else if (id == "P6") {
        nitems = 6
        pcls   = "A0"
        npar_exp = 23
        lines = ("factor F1 F2", "ind y1 y2 y3 y4 y5 y6", l6, "lambda F1 y4 free",
                 uv, "psi F2 F1 free", res3)
    }
    else if (id == "P7a") {
        nitems = 6
        pcls   = "A2"
        npar_exp = 20
        lines = ("factor F1 F2", "ind y1 y2 y3 y4 y5 y6", l6, uv,
                 "beta F2 F1 free", "rescov y2 y1 free")
    }
    else if (id == "P7b") {
        nitems = 6
        pcls   = "R"
        pk0    = 19
        pk2    = 20
        npar_exp = 21
        lines = ("factor F1 F2", "ind y1 y2 y3 y4 y5 y6", l6, uv,
                 "beta F2 F1 free", "psi F2 F1 free", "rescov y2 y1 free")
    }
    else if (id == "P8") {
        nitems = 6
        pcls   = "A2"
        npar_exp = 20
        lines = ("factor F1 F2", "ind y1 y2 y3 y4 y5 y6", l6, uv,
                 "beta F2 F1 free", "rescov y5 y4 free")
    }
    else {
        _error("test_rank_p1p8: unknown model id")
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

// ---- provenance (prereg section 3a item 4) --------------------------------------------------
display as text "test_rank_p1p8: Stata " c(stata_version) " " c(flavor) ", processors " c(processors) ", " c(os) ", " c(current_date)
display as text "test_rank_p1p8: data fixtures/data/case_E.csv (record its SHA-256 beside the result; the frozen value is in prereg-p1p8.md section 4)"
capture quietly checksum "fixtures/data/case_E.csv"
if !_rc {
    display as text "test_rank_p1p8: Stata checksum of case_E.csv " r(checksum) ", " r(filelen) " bytes"
}

// ---- data: stringcols(_all), then explicit conversion; integer codes 0..2 as committed -------
capture noisily import delimited using "fixtures/data/case_E.csv", clear varnames(1) ///
    delimiters(",") stringcols(_all)
if _rc {
    display as error "test_rank_p1p8: F4 inconclusive, operational: case_E.csv could not be read (rc " _rc ")"
    exit 9
}
mata: Y = strtoreal(st_sdata(., ("y1", "y2", "y3", "y4", "y5", "y6")))
mata: st_local("dchk", strofreal(rk_datachk(Y, 0, 2)))
mata: st_local("nobs", strofreal(rows(Y)))
if `dchk' != 0 {
    display as error "test_rank_p1p8: F4 inconclusive, operational: case_E.csv failed the data check (code `dchk': 1 missing, 2 non-integer, 3 outside 0..2)"
    exit 9
}
display as text "test_rank_p1p8: N = `nobs', six items coded 0..2"

// ---- the nine patterns -----------------------------------------------------------------------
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

display as text _n "test_rank_p1p8: `nids' patterns; MATCH `nmatch', MISMATCH `nmis', F4/unclassified `nf4', count differs `ncbad'"
if `nf4' > 0 {
    display as error "test_rank_p1p8: F4 inconclusive, operational in `nf4' pattern(s); this is not a mismatch of the derivation. Fix the cause and run once more on the same models and data (prereg section 5)."
}
if `nmis' > 0 {
    display as error "test_rank_p1p8: FAIL, `nmis' pattern(s) not as predicted (prereg section 5: reported, not re-run)"
}
if `ncbad' > 0 {
    display as error "test_rank_p1p8: `ncbad' pattern(s) whose observed parameter count or statistic count differs from the hand count of prereg section 1"
}
if `nf4' > 0 | `nmis' > 0 | `ncbad' > 0 {
    exit 9
}
display as result "test_rank_p1p8: pass -- all `nids' patterns observed as predicted (A0 / A2 / R / C, ranks and passing point)"
exit 0
