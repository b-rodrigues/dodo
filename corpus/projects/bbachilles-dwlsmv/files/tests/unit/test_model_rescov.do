*! Module 5: dwls_model() and dwls_delta() with residual covariances (ptype 10, 'rescov').
*!
*! Executed under StataMP 18 on 2026-11-23: checks 1-6 pass (worst sigma gap 5.6e-05 of
*! the 1e-12 budget, worst Delta gap 3.7e-04 of the 1e-8 tier).
*!
*! WHAT THIS FILE IS FOR. Derivation @sec-rescov RC1 (sigma carries theta_jk added to the
*! pair's correlation), RC2.1 (a free rescov column is the unit vector at its pair's
*! correlation row, zero in every threshold row), RC2.2 (no Delta column depends on any
*! theta_jk) and RC7 (the same in conditional mode, zero on the slope rows), plus the G > 1
*! refusal. Reference values are the tier-1 fixtures written by fixtures/generate/gen_rescov.R
*! for cells P4, P6 and P8 (closed-form sigma, complex-step Delta, base R): a second
*! implementation of the same model definition, differing in code and in the differentiation
*! method.
*!
*!   1   sigma(theta) against rescov_tier1_sigma.csv, matched by the index map's label (never
*!       by position), at spec Section 7.2's exact-identity row: 1e-12 absolute, no relative
*!       term (the tolerance of test_model.do check 1; two codings of one closed form).
*!   2   Delta against rescov_tier1_delta.csv (rows by s label, columns by free-parameter
*!       position via the theta fixture), at test_delta.do's tier: 1e-8 absolute and 1e-8
*!       relative (Section 7.2's bivariate-correlation tier; central difference against a
*!       complex step).
*!   3   RC2.1, on each cell: every free rescov column is exactly 0 in the threshold rows and
*!       equals the unit vector at its pair's correlation row (1e-8 tier). Each rescov row is
*!       then made fixed at its value: the table has one column fewer, the other columns agree
*!       with the free table's (1e-8 tier), sigma equals the free table's sigma (1e-12), and
*!       sigma at the value minus sigma at value 0 is the value at the pair's entry (1e-12
*!       absolute) and exactly 0 everywhere else (bitwise equal).
*!   4   RC2.2: Delta's non-rescov columns at two different sets of rescov values agree with
*!       each other and with Delta at the fixture's values (1e-8 tier).
*!   5   G > 1: dwls_model() and dwls_delta() given two maps and a table with a ptype 10 row
*!       and a valid group key abort with rc 3498 exactly, and the log carries the refusal's
*!       own text (dwlsmv_mg_check.mata). A control (the same call, no rescov row) must not
*!       show that text; it is a negative control, not a pass/fail on its own rc.
*!   6   RC7: a conditional model built by dwls_identify() from canonical text (one covariate,
*!       gamma, kappa on y4, rescov y2 y1; no data needed, the map alone carries K and q).
*!       The rescov column of Delta is exactly 0 on the threshold and slope rows and is the
*!       unit vector at its pair (1e-8 tier); sigma at theta_jk + 0.1 differs from sigma at
*!       theta_jk only at the pair's entry, by 0.1 (1e-12), and bitwise nowhere else (the
*!       slope rows included).
*!
*! No tolerance here is new, none was loosened, and none was chosen after seeing output.
*! Reference CSVs are read with stringcols(_all) and strtoreal(), delimiters(",") given, as
*! a project rule requires.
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
local load tests/dwlsmv_assert.mata src/mata/dwlsmv_types.mata
foreach f of local srcs {
    local load `load' src/mata/`f'
}
foreach f of local load {
    capture noisily do "`f'"
    if _rc {
        display as error "test_model_rescov: `f' failed to load"
        exit 9
    }
}

* ---- tier 1: the stated theta table of each cell ---------------------------------------
import delimited using "fixtures/expected/rescov_tier1_theta.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TH_C  = st_sdata(., "cell")
mata: TH_PT = strtoreal(st_sdata(., "ptype"))
mata: TH_N  = st_sdata(., "name")
mata: TH_RW = strtoreal(st_sdata(., "row"))
mata: TH_CL = strtoreal(st_sdata(., "col"))
mata: TH_FR = strtoreal(st_sdata(., "free"))
mata: TH_ID = strtoreal(st_sdata(., "idx"))
mata: TH_VL = strtoreal(st_sdata(., "value"))

* ---- tier 1: sigma(theta), keyed by the s label ----------------------------------------
import delimited using "fixtures/expected/rescov_tier1_sigma.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: SG_C = st_sdata(., "cell")
mata: SG_L = st_sdata(., "label")
mata: SG_V = strtoreal(st_sdata(., "value"))

* ---- tier 1: Delta, long format: s label, free-parameter name, value ------------------
import delimited using "fixtures/expected/rescov_tier1_delta.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: DL_C = st_sdata(., "cell")
mata: DL_R = st_sdata(., "row")
mata: DL_N = st_sdata(., "col")
mata: DL_V = strtoreal(st_sdata(., "value"))

mata:

string scalar tmr_join(string rowvector lines)
{
    string scalar s
    real scalar i

    s = ""
    for (i = 1; i <= cols(lines); i++) {
        s = s + lines[i] + char(10)
    }
    return(s)
}

string scalar tmr_slurp(string scalar path)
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

real scalar tmr_has(string scalar path, string scalar pat)
{
    return(strpos(tmr_slurp(path), pat) > 0)
}

// One failure counted, and printed, when the condition is false.
real scalar tmr_chk(real scalar ok, string scalar msg)
{
    if (!ok) {
        printf("{err}test_model_rescov: %s\n", msg)
        return(1)
    }
    return(0)
}

// ---------------------------------------------------------------------------
// The parameter table of one tier-1 cell, in the fixture's own order, with theta
// (the free values in idx order) and the free parameters' fixture names.
// ---------------------------------------------------------------------------
struct dwlsmv_parmap scalar tmr_cellpar(string scalar cell, real colvector theta,
                                        string colvector cn)
{
    external string colvector TH_C, TH_N
    external real colvector TH_PT, TH_RW, TH_CL, TH_FR, TH_ID, TH_VL
    struct dwlsmv_parmap scalar par
    real colvector ix
    real scalar i

    ix        = selectindex(TH_C :== cell)
    par.nall  = rows(ix)
    par.name  = TH_N[ix]
    par.ptype = TH_PT[ix]
    par.row   = TH_RW[ix]
    par.col   = TH_CL[ix]
    par.free  = TH_FR[ix]
    par.value = TH_VL[ix]
    par.fidx  = editmissing(TH_ID[ix], 0)
    par.grp   = J(par.nall, 1, 1)
    par.npar  = 0
    for (i = 1; i <= par.nall; i++) {
        if (par.free[i] == 1) {
            par.npar = par.npar + 1
        }
    }
    theta = J(par.npar, 1, .)
    cn    = J(par.npar, 1, "")
    for (i = 1; i <= par.nall; i++) {
        if (par.free[i] == 1) {
            if (par.fidx[i] < 1 | par.fidx[i] > par.npar) {
                _error("test_model_rescov: a free fixture row has no valid idx")
            }
            theta[par.fidx[i]] = par.value[i]
            cn[par.fidx[i]]    = par.name[i]
        }
    }
    return(par)
}

// sigma from the fixture for one cell, in the index map's order, by label.
// Entries with no match stay missing; the caller reports them.
real colvector tmr_fixsig(string scalar cell, struct dwlsmv_statmap scalar map)
{
    external string colvector SG_C, SG_L
    external real colvector SG_V
    real colvector out, ix, k
    real scalar i

    out = J(map.D, 1, .)
    ix  = selectindex(SG_C :== cell)
    for (i = 1; i <= map.D; i++) {
        k = selectindex(SG_L[ix] :== map.label[i])
        if (rows(k) == 1) {
            out[i] = SG_V[ix[k]]
        }
    }
    return(out)
}

// Delta from the fixture for one cell: rows by s label, columns by the free names cn.
real matrix tmr_fixdel(string scalar cell, struct dwlsmv_statmap scalar map,
                       string colvector cn)
{
    external string colvector DL_C, DL_R, DL_N
    external real colvector DL_V
    real matrix E
    real colvector ix, ir, ic
    real scalar a

    E  = J(map.D, rows(cn), .)
    ix = selectindex(DL_C :== cell)
    for (a = 1; a <= rows(ix); a++) {
        ir = selectindex(map.label :== DL_R[ix[a]])
        ic = selectindex(cn :== DL_N[ix[a]])
        if (rows(ir) == 1 & rows(ic) == 1) {
            E[ir, ic] = DL_V[ix[a]]
        }
    }
    return(E)
}

// The row of s for the correlation of indicators r and c (either order); 0 if absent.
real scalar tmr_pairrow(struct dwlsmv_statmap scalar map, real scalar r, real scalar c)
{
    real colvector ix
    string scalar lab

    lab = "y" + strofreal(min((r, c))) + "~~y" + strofreal(max((r, c)))
    ix  = selectindex(map.label :== lab)
    if (rows(ix) != 1) {
        return(0)
    }
    return(ix)
}

// A copy of the table with row i made fixed (at its current value); th2 is theta without
// that entry, and fidx is renumbered.
struct dwlsmv_parmap scalar tmr_fixrow(struct dwlsmv_parmap scalar par, real scalar i,
                                       real colvector th, real colvector th2)
{
    struct dwlsmv_parmap scalar q
    real scalar j, k

    q.name  = par.name
    q.ptype = par.ptype
    q.row   = par.row
    q.col   = par.col
    q.free  = par.free
    q.value = par.value
    q.fidx  = par.fidx
    q.grp   = par.grp
    q.nall  = par.nall
    q.npar  = par.npar - 1
    j       = par.fidx[i]
    q.free[i] = 0
    q.fidx[i] = 0
    for (k = 1; k <= par.nall; k++) {
        if (par.free[k] == 1 & par.fidx[k] > j) {
            q.fidx[k] = par.fidx[k] - 1
        }
    }
    th2 = th[selectindex((1::par.npar) :!= j)]
    return(q)
}

// ---------------------------------------------------------------------------
// Checks 1 to 4 on one tier-1 cell.
// ---------------------------------------------------------------------------
real scalar tmr_cell(string scalar cell)
{
    struct dwlsmv_parmap  scalar par, par2
    struct dwlsmv_statmap scalar map
    real colvector theta, th2, thA, thB, sg, sgx, s1, s0, e, cc, isr, tau, others
    real matrix Dm, Dx, D2, DA, DB
    string colvector cn
    real scalar nf, i, j, pr, worst1, worst2, worst3, worst3d, worst3s, worst3z, worst4, v, r

    nf  = 0
    map = dwlsmv_statmap_build(J(6, 1, 3))
    par = tmr_cellpar(cell, theta, cn)
    nf  = nf + tmr_chk(!missing(theta) & !missing(par.ptype) & !missing(par.free),
                       cell + ": theta table has missing entries")
    nf  = nf + tmr_chk(rows(selectindex(par.ptype :== 10)) > 0, cell + ": no ptype 10 row in the fixture")
    if (missing(theta)) {
        return(nf)
    }

    // ---- 1. sigma against the fixture, by label --------------------------------------
    sgx = tmr_fixsig(cell, map)
    nf  = nf + tmr_chk(!missing(sgx), cell + ": a sigma label has no fixture value")
    sg  = dwls_model(theta, par, map)
    worst1 = .
    if (!missing(sgx)) {
        worst1 = dwlsmv_gapratio(sg, sgx, 1e-12, 0)
        nf     = nf + tmr_chk(worst1 <= 1, cell + ": sigma disagrees with the fixture, ratio " + strofreal(worst1))
    }
    printf("{txt}  1. %-3s sigma vs tier 1      : worst ratio %8.2e of the 1e-12 budget over %f entries\n",
           cell, worst1, map.D)

    // ---- 2. Delta against the fixture (complex step) --------------------------------
    Dm = dwls_delta(theta, par, map)
    Dx = tmr_fixdel(cell, map, cn)
    nf = nf + tmr_chk(!missing(Dx), cell + ": a Delta cell has no fixture value")
    worst2 = .
    if (!missing(Dx) & rows(Dm) == rows(Dx) & cols(Dm) == cols(Dx)) {
        worst2 = dwlsmv_gapratio(Dm, Dx, 1e-8, 1e-8)
        nf     = nf + tmr_chk(worst2 <= 1, cell + ": Delta disagrees with the fixture, ratio " + strofreal(worst2))
    }
    else {
        nf = nf + tmr_chk(0, cell + ": Delta has the wrong shape or the fixture is incomplete")
    }
    printf("{txt}  2. %-3s Delta vs tier 1      : worst ratio %8.2e of the 1e-8 + 1e-8 budget over %f x %f entries\n",
           cell, worst2, rows(Dm), cols(Dm))

    // ---- 3. RC2.1, free and then fixed ----------------------------------------------
    tau     = 1::map.T
    worst3  = 0
    worst3d = 0
    worst3s = 0
    worst3z = 0
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 10 & par.free[i] == 1) {
            j  = par.fidx[i]
            pr = tmr_pairrow(map, par.row[i], par.col[i])
            nf = nf + tmr_chk(pr > map.T, cell + ": no correlation row for " + par.name[i])
            if (pr > map.T) {
                cc = Dm[., j]
                e  = J(map.D, 1, 0)
                e[pr] = 1
                nf = nf + tmr_chk(all(cc[tau] :== 0),
                                  cell + ": " + par.name[i] + " column is not exactly 0 on the threshold rows")
                r      = dwlsmv_gapratio(cc, e, 1e-8, 1e-8)
                worst3 = max((worst3, r))
                nf     = nf + tmr_chk(r <= 1, cell + ": " + par.name[i] + " column is not the unit vector, ratio " + strofreal(r))

                // the same row, fixed at its value
                v    = par.value[i]
                nf   = nf + tmr_chk(v != 0, cell + ": " + par.name[i] + " has value 0, the shift test would be vacuous")
                par2 = tmr_fixrow(par, i, theta, th2)
                s1   = dwls_model(th2, par2, map)
                nf   = nf + tmr_chk(par2.npar == par.npar - 1, cell + ": fixed table npar")
                r      = dwlsmv_gapratio(s1, sg, 1e-12, 0)
                worst3s = max((worst3s, r))
                nf     = nf + tmr_chk(r <= 1, cell + ": fixing " + par.name[i] + " at its value moves sigma, ratio " + strofreal(r))
                par2.value[i] = 0
                s0     = dwls_model(th2, par2, map)
                others = selectindex((1::map.D) :!= pr)
                nf     = nf + tmr_chk(all(s1[others] :== s0[others]),
                                      cell + ": fixing " + par.name[i] + " moves a sigma entry other than its pair")
                r       = dwlsmv_gapratio(s1[pr] - s0[pr], v, 1e-12, 0)
                worst3z = max((worst3z, r))
                nf      = nf + tmr_chk(r <= 1, cell + ": " + par.name[i] + " does not add its value to its pair, ratio " + strofreal(r))
                par2.value[i] = v
                D2 = dwls_delta(th2, par2, map)
                nf = nf + tmr_chk(cols(D2) == cols(Dm) - 1, cell + ": a fixed " + par.name[i] + " still has a column")
                if (cols(D2) == cols(Dm) - 1) {
                    r       = dwlsmv_gapratio(D2, Dm[., selectindex((1..cols(Dm)) :!= j)], 1e-8, 1e-8)
                    worst3d = max((worst3d, r))
                    nf      = nf + tmr_chk(r <= 1, cell + ": fixing " + par.name[i] + " changes another Delta column, ratio " + strofreal(r))
                }
            }
        }
    }
    printf("{txt}  3. %-3s RC2.1 unit column    : worst ratio %8.2e (1e-8 tier); fixed rows: Delta %8.2e (1e-8 tier), sigma vs free %8.2e, pair shift %8.2e (1e-12)\n",
           cell, worst3, worst3d, worst3s, worst3z)

    // ---- 4. RC2.2: no non-rescov column depends on any theta_jk ----------------------
    isr = J(par.npar, 1, 0)
    thA = theta
    thB = theta
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 10 & par.free[i] == 1) {
            isr[par.fidx[i]] = 1
            thA[par.fidx[i]] = -0.4
            thB[par.fidx[i]] = 0.25
        }
    }
    DA = dwls_delta(thA, par, map)
    DB = dwls_delta(thB, par, map)
    others = selectindex(isr :== 0)
    worst4 = max((dwlsmv_gapratio(DA[., others], DB[., others], 1e-8, 1e-8),
                  dwlsmv_gapratio(DA[., others], Dm[., others], 1e-8, 1e-8)))
    nf = nf + tmr_chk(worst4 <= 1, cell + ": a non-rescov Delta column moved with the rescov values, ratio " + strofreal(worst4))
    printf("{txt}  4. %-3s RC2.2 independence   : worst ratio %8.2e of the 1e-8 + 1e-8 budget (rescov values -0.4, 0.25, fixture)\n",
           cell, worst4)
    return(nf)
}

// ---------------------------------------------------------------------------
// Check 6, RC7: conditional mode, built by dwls_identify() from canonical text.
// ---------------------------------------------------------------------------
real scalar tmr_c6()
{
    struct dwlsmv_parmap  scalar par
    struct dwlsmv_statmap scalar map
    real colvector th, thx, sg, sx, e, slope, tau, others, cc, k
    real matrix Dm
    string scalar spec
    real scalar nf, i, jr, pr, r, npar

    nf   = 0
    spec = tmr_join(("factor F", "ind y1 y2 y3 y4",
                     "lambda F y1 free", "lambda F y2 free", "lambda F y3 free", "lambda F y4 free",
                     "metric unitvariance F",
                     "covariate x", "gamma F x free", "kappa y4 x free", "rescov y2 y1 free"))
    map  = dwlsmv_statmap_build(J(4, 1, 3), 1)
    par  = dwls_identify(spec, map)
    npar = par.npar
    k    = selectindex(par.ptype :== 10)
    nf   = nf + tmr_chk(rows(k) == 1, "6: the table has no single ptype 10 row")
    if (rows(k) != 1) {
        return(nf)
    }
    jr    = par.fidx[k]
    tau   = selectindex(map.stat_type :== 1)
    slope = selectindex(map.stat_type :== 3)
    nf    = nf + tmr_chk(rows(slope) == 4 & rows(tau) == map.T, "6: the map is not conditional, " + strofreal(rows(slope)) + " slope rows")
    pr    = tmr_pairrow(map, par.row[k], par.col[k])
    nf    = nf + tmr_chk(pr > 0, "6: no correlation row for the rescov pair")

    // starts, then a small deterministic move of every free value so that no entry is at a knife edge
    th = J(npar, 1, .)
    for (i = 1; i <= par.nall; i++) {
        if (par.free[i] == 1) {
            th[par.fidx[i]] = par.value[i]
        }
    }
    th = th + 0.01 * (1::npar)

    Dm = dwls_delta(th, par, map)
    nf = nf + tmr_chk(rows(Dm) == map.D & cols(Dm) == npar, "6: Delta has the wrong shape")
    if (pr > 0 & cols(Dm) == npar) {
        cc = Dm[., jr]
        e  = J(map.D, 1, 0)
        e[pr] = 1
        nf = nf + tmr_chk(all(cc[tau] :== 0), "6: the rescov column is not exactly 0 on the threshold rows")
        nf = nf + tmr_chk(all(cc[slope] :== 0), "6: the rescov column is not exactly 0 on the slope rows")
        r  = dwlsmv_gapratio(cc, e, 1e-8, 1e-8)
        nf = nf + tmr_chk(r <= 1, "6: the rescov column is not the unit vector at its pair, ratio " + strofreal(r))
        printf("{txt}  6. RC7 conditional column  : worst ratio %8.2e of the 1e-8 + 1e-8 budget; threshold and slope rows exactly 0\n", r)

        // sigma: only the pair's entry moves, by the shift
        thx     = th
        thx[jr] = thx[jr] + 0.1
        sg      = dwls_model(th, par, map)
        sx      = dwls_model(thx, par, map)
        others  = selectindex((1::map.D) :!= pr)
        nf = nf + tmr_chk(all(sx[others] :== sg[others]), "6: shifting the rescov moves a sigma entry other than its pair")
        r  = dwlsmv_gapratio(sx[pr] - sg[pr], 0.1, 1e-12, 0)
        nf = nf + tmr_chk(r <= 1, "6: the pair's entry does not move by the shift, ratio " + strofreal(r))
        printf("{txt}  6. RC7 conditional sigma   : pair shift ratio %8.2e of the 1e-12 budget; every other entry (slopes included) bitwise equal\n", r)
    }
    return(nf)
}

// ---------------------------------------------------------------------------
// Check 5: G > 1 refusals, and the controls without a rescov row.
// ---------------------------------------------------------------------------
string scalar tmr_spec(string rowvector extra)
{
    string rowvector base

    base = ("factor F", "ind y1 y2 y3 y4",
            "lambda F y1 free", "lambda F y2 free", "lambda F y3 free", "lambda F y4 free",
            "metric unitvariance F")
    if (cols(extra) == 0) {
        return(tmr_join(base))
    }
    return(tmr_join((base, extra)))
}

void tmr_ref(string scalar id)
{
    struct dwlsmv_statmap scalar map
    struct dwlsmv_statmap vector maps
    struct dwlsmv_parmap scalar par
    real colvector th, sg
    real matrix Dm
    string scalar spec
    real scalar i

    map = dwlsmv_statmap_build(J(4, 1, 3))
    if (id == "RMc" | id == "RDc") {
        spec = tmr_spec(J(1, 0, ""))
    }
    else {
        spec = tmr_spec(("rescov y2 y1 free"))
    }
    par = dwls_identify(spec, map)
    th  = J(par.npar, 1, 0)
    for (i = 1; i <= par.nall; i++) {
        if (par.free[i] == 1) {
            th[par.fidx[i]] = par.value[i]
        }
    }
    maps    = dwlsmv_statmap(2)
    maps[1] = map
    maps[2] = map

    // a valid group key: group 2 holds one row (the rescov row for RM2/RD2, else the first
    // threshold), group 1 holds the rest, so only the rescov refusal can fire
    if (id == "RM2" | id == "RD2") {
        par.grp[par.nall] = 2
    }
    else {
        par.grp[1] = 2
    }
    if (substr(id, 1, 2) == "RM") {
        sg = dwls_model(th, par, maps)
    }
    else {
        Dm = dwls_delta(th, par, maps)
    }
}

real scalar tmr_main()
{
    real scalar nf

    nf = 0
    nf = nf + tmr_cell("P4")
    nf = nf + tmr_cell("P6")
    nf = nf + tmr_cell("P8")
    nf = nf + tmr_c6()
    return(nf)
}

end

local nfail 0
capture noisily mata: st_local("nc", strofreal(tmr_main()))
if _rc {
    display as error "checks 1-4 and 6: aborted, rc " _rc
    local ++nfail
}
else {
    display "checks 1-4 and 6: `nc' failure(s)"
    local nfail = `nfail' + `nc'
}

* ---- check 5: refusals at G > 1, rc exactly 3498 and the refusal's own text ----------------
foreach c in RM1 RD1 RM2 RD2 {
    tempfile lg
    quietly log using "`lg'", text replace name(tmr)
    capture noisily mata: tmr_ref("`c'")
    local rc = _rc
    quietly log close tmr
    mata: st_local("has", strofreal(tmr_has(st_local("lg"), "rescov needs one group")))
    display "5. `c': rc `rc', refusal text found `has' (want rc 3498, text found 1)"
    if `rc' != 3498 | `has' != 1 {
        display as error "5. `c': rc `rc' refusal text found `has'"
        local ++nfail
    }
}

* ---- negative control: no rescov row, the refusal text must be absent (rc not asserted) ------
foreach c in RMc RDc {
    tempfile lg
    quietly log using "`lg'", text replace name(tmr)
    capture noisily mata: tmr_ref("`c'")
    local rc = _rc
    quietly log close tmr
    mata: st_local("has", strofreal(tmr_has(st_local("lg"), "rescov needs one group")))
    display "5. `c' (control): rc `rc', refusal text found `has' (want text found 0)"
    if `has' != 0 {
        display as error "5. `c' (control): the rescov refusal text appeared without a rescov row"
        local ++nfail
    }
}

if `nfail' {
    display as error _n "test_model_rescov: `nfail' failure(s)"
    exit 9
}

display as result "test_model_rescov: sigma and Delta with residual covariances match the tier-1 fixtures on P4, P6 and P8, a free rescov column is the unit vector at its pair, a fixed one adds its value to its pair only, no other column depends on a rescov value, the conditional column is zero on the slope rows, and G > 1 is refused with rc 3498"
exit 0
