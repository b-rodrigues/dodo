*! Executed under StataMP 18 on 2026-12-07 (release C, session 13, R4): S = 50, all six cases, both
*! metrics, nothing broke. Log and per-start CSV: E-122.
*!
*! tools/esem_multistart.do -- a DIAGNOSTIC, not a test: it decides nothing and has no pass/fail.
*! Release C, R4's computational evidence (E-122 section 4 R4;
*! Gate C D1). For each of the six C4 fixtures (cases i ii iii iv sh rc), and each metric in
*! the metrics local, fit the UNROTATED echelon model by DWLS from the production start and from
*! S perturbed starts, and record the distinct minima.
*!
*! Run from the repository root, like the tests:
*!     StataMP-64.exe /e do tools/esem_multistart.do      (Git Bash: //e)
*! and read the log. The per-start rows are also written to the CSV named in the csv local.
*!
*! Design, fixed before any run (2026-12-07; see the NOTES in E-122):
*!   start 0    the production path: dwls_fit(st, par), i.e. ULS from the table's starts (par.value
*!              after dwls_identify's rank check, which is theta(2) where theta(0) was deficient),
*!              then DWLS from the ULS point, with the retry.
*!   start 1..S dwlsmv_fit_from(st, par, start): DWLS only, no ULS run, from theta(2) + u on every
*!              free row of ptype 1, 2, 3 and 10 (thresholds not perturbed), u ~ U(-0.5, 0.5).
*!              An inadmissible start (dwlsmv_admissible() flags any row) is recorded and still
*!              fitted; it is not redrawn.
*!   seed       set rng mt64; set seed 20261207 once at the top. Draws are runiform(npar, 1) - 0.5,
*!              one vector per perturbed start, in the order: case (i ii iii iv sh rc as listed in
*!              the cases local), metric (as listed in the metrics local), start 1..S. An entry is used only where
*!              the theta index is perturbed, but every index draws, so the stream depends on npar.
*!              The first start's draw does not depend on S.
*!   classes    among converged starts with a finite F, sorted by F ascending (ties by start
*!              number); the smallest unclassified F opens a class; every later unclassified start
*!              with |F - F_rep| <= 1e-8 * max(F, F_rep) joins it (spec 7.2's objective tier).
*!   within a class, each member against the class representative (its lowest F):
*!              sigma-hat max abs diff <= 1e-6 (same fitted sigma), and the block rotated with
*!              dwlsmv_geomin (Mplus eps rule, 30 starts, as dwlsmv_m11_efa_rotate does) compared
*!              on Lambda and Phi at max abs diff <= 1e-4. A member over either tolerance is printed
*!              as EQUAL FIT, DIFFERENT SOLUTION. Comparison against the representative only, not all
*!              pairs, so a reported max diff is at most the all-pairs max and at least half of it.
*!   distinct F  classes are an optimization finding: printed with the F gap and the start count.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

* ---- settings the main session may change (after timing one start: set S 1 and cases "i") ---------
local S 50
local cases "i ii iii iv sh rc"
local metrics "marker unitvariance"
local tmp : environment TEMP
if "`tmp'" == "" {
    local tmp "`c(tmpdir)'"
}
local csv = subinstr("`tmp'", "\", "/", .) + "/dwlsmv-multistart.csv"

* ---- the library, as tests/unit/test_esem_canon.do loads it --------------------------------------
quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index

set rng mt64
set seed 20261207

* ---- the six C4 cases: sem-syntax models exactly as test_esem_canon.do check 4 --------------------
local K_i   4
local blk_i "F1 F2"
local mod_i "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)"
local opt_i ""
local K_ii   4
local blk_ii "F1 F2 F3"
local mod_ii "(F1 F2 F3 -> y1-y9) (G1 -> y10-y12) (G2 -> y13-y15) (G1 <- F1 F2 F3) (G2 <- F1 F2 F3 G1)"
local opt_ii ""
local K_iii   4
local blk_iii "F1 F2"
local mod_iii "(F1 F2 -> y1-y6) (G -> y7-y9)"
local opt_iii ""
local K_iv   2
local blk_iv "F1 F2"
local mod_iv "(F1 F2 -> y1-y6) (G -> y7-y9) (G <- F1 F2)"
local opt_iv ""
local K_sh   4
local blk_sh "F1 F2"
local mod_sh "(F1 F2 -> y1-y6) (G -> y7 y8 y9 y4) (G <- F1 F2)"
local opt_sh ""
local K_rc   4
local blk_rc "F1 F2"
local mod_rc "(F1 F2 -> y1-y6) (G -> y7-y9)"
local opt_rc "cov(e.y2*e.y5 e.y3*e.y8)"

* ---- Mata ----------------------------------------------------------------------------------------
mata:

// largest absolute difference, missing if either argument has a missing entry (max() skips missing)
real scalar ms_mad(real matrix a, real matrix b)
{
    if (missing(a) | missing(b)) {
        return(.)
    }
    return(max(abs(a - b)))
}

void ms_csvhead(string scalar path)
{
    real scalar fh

    if (fileexists(path)) {
        unlink(path)
    }
    fh = fopen(path, "w")
    fput(fh, "case,metric,start,start_inadm,start_rows,converged,iterations,F,maxgrad,sol_inadm,seconds,fclass,relF_to_rep,sigma_diff,rotLambda_diff,rotPhi_diff,eq_fit_diff_solution")
    fclose(fh)
}

// one (case, metric) group: start 0 (production) and starts 1..ns, classification, summary
void ms_group(struct dwlsmv_stage1 scalar st, struct dwlsmv_parmap scalar par,
              string scalar c, string scalar mt, string rowvector fac,
              string rowvector efal, real scalar ns, string scalar path)
{
    struct dwlsmv_fit scalar f
    struct dwlsmv_statmap scalar map
    real colvector sv, w, start0, start, pm, u, th, vals, bi, cls, okidx, ord, reprow
    real colvector F, gm, conv, its, secs, sadm, stadm, sd, rdl, rdp, isd
    real matrix SG, RL, RP, Ad, Lam, Psi, B, A, Pb, L, Phi, H
    real rowvector bf, g, info, tv
    real vector kv
    real scalar bestF
    string colvector rows_s, srow
    string scalar flagst, flagso, line
    real scalar np, nall, i, j, k, p, m, nb, nfac, eps, v, c1, nrot, nnonid, nok, nc
    real scalar a, b, ia, ib, r, neq, neqd, nbest, msd, mrl, mrp, nrna, ngap, relg, fg
    real scalar nstadm, nstadm_conv, nconv, nfin, ncl, prodcls

    map  = st.map
    sv   = st.s
    w    = dwlsmv_fit_w(st)
    np   = par.npar
    nall = par.nall
    p    = map.p
    nfac = cols(fac)
    m    = cols(efal)

    if (dwlsmv_nfac(par) != nfac) {
        errprintf("esem_multistart: the table has %f factors, the factor line %f\n", dwlsmv_nfac(par), nfac)
        _error("esem_multistart: factor count mismatch")
    }

    // the production start (par.value of the free rows) and which theta indices are perturbed
    start0 = J(np, 1, .)
    pm     = J(np, 1, 0)
    for (i = 1; i <= nall; i++) {
        if (par.free[i]) {
            start0[par.fidx[i]] = par.value[i]
            if (par.ptype[i] == 1 | par.ptype[i] == 2 | par.ptype[i] == 3 | par.ptype[i] == 10) {
                pm[par.fidx[i]] = 1
            }
        }
    }
    if (missing(start0)) {
        _error("esem_multistart: fidx does not number the free rows 1..npar")
    }

    // block geometry: positions of the block factors and the block items (rows with a lambda row
    // on the first block factor, free or fixed 0), in the order of the indicator line
    bf = J(1, m, .)
    for (j = 1; j <= m; j++) {
        kv = selectindex(fac :== efal[j])
        if (length(kv) != 1) {
            _error("esem_multistart: a block factor is not on the factor line")
        }
        bf[j] = kv
    }
    bi = J(0, 1, .)
    for (i = 1; i <= nall; i++) {
        if (par.ptype[i] == 1) {
            if (par.col[i] == bf[1]) {
                bi = bi \ par.row[i]
            }
        }
    }
    bi = sort(bi, 1)
    nb = rows(bi)
    if (m == 2) {
        eps = 1e-4
    }
    else if (m == 3) {
        eps = 1e-3
    }
    else {
        eps = 1e-2
    }

    F     = J(ns + 1, 1, .)
    gm    = J(ns + 1, 1, .)
    conv  = J(ns + 1, 1, 0)
    its   = J(ns + 1, 1, .)
    secs  = J(ns + 1, 1, .)
    sadm  = J(ns + 1, 1, .)
    stadm = J(ns + 1, 1, .)
    srow  = J(ns + 1, 1, "")
    SG    = J(map.D, ns + 1, .)
    RL    = J(nb * m, ns + 1, .)
    RP    = J(m * m, ns + 1, .)
    nnonid = 0

    printf("{txt}GROUP case %s metric %s: p %g, npar %g, block m %g on %g items, geomin eps %g, starts 0..%g\n",
           c, mt, p, np, m, nb, eps, ns)

    for (k = 0; k <= ns; k++) {
        c1 = k + 1
        if (k == 0) {
            start = start0
        }
        else {
            u     = runiform(np, 1) :- 0.5
            start = start0 + u :* pm
        }
        // admissibility of the start, recorded; the fit is attempted regardless
        Ad = dwlsmv_admissible(start, par, map)
        flagst = ""
        for (r = 1; r <= rows(Ad); r++) {
            if (Ad[r, 1] == 1) {
                flagst = flagst + "r" + strofreal(r)
            }
        }
        srow[c1]  = flagst
        stadm[c1] = (flagst != "")

        timer_clear(1)
        timer_on(1)
        if (k == 0) {
            f = dwls_fit(st, par)
        }
        else {
            f = dwlsmv_fit_from(st, par, start)
        }
        timer_off(1)
        tv = timer_value(1)
        secs[c1] = tv[1]

        th       = f.theta
        conv[c1] = f.converged
        its[c1]  = f.iterations
        F[c1]    = f.fmin
        dwlsmv_fdwls(1, th', sv, w, par, map, v, g, H)
        if (missing(g)) {
            gm[c1] = .
        }
        else {
            gm[c1] = max(abs(g))
        }
        SG[., c1] = dwls_model(th, par, map)
        Ad = dwlsmv_admissible(th, par, map)
        flagso = ""
        for (r = 1; r <= rows(Ad); r++) {
            if (Ad[r, 1] == 1) {
                flagso = flagso + "r" + strofreal(r)
            }
        }
        sadm[c1] = (flagso != "")

        // the rotated block of a converged solution
        if (conv[c1] == 1) {
            vals = dwlsmv_parvals(th, par)
            dwlsmv_matrices(vals, par, p, nfac, Lam, Psi, B)
            A  = Lam[bi, bf]
            Pb = Psi[bf, bf]
            if (missing(A) | missing(Pb)) {
                nnonid++
            }
            else if (max(abs(Pb - I(m))) > 1e-8) {
                nnonid++
            }
            else {
                L = dwlsmv_geomin(A, eps, 30, Phi, info)
                RL[., c1] = colshape(L, 1)
                RP[., c1] = colshape(Phi, 1)
            }
        }

        printf("{txt}  START %s %s s=%3.0f start_inadm=%s conv=%g it=%3.0f F=%15.10e maxgrad=%9.2e sol_inadm=%g t=%7.2fs\n",
               c, mt, k, (flagst == "" ? "none" : flagst), conv[c1], its[c1], F[c1], gm[c1], sadm[c1], secs[c1])
        if (k == 1) {
            printf("{res}TIMING case %s metric %s: npar %g; production dwls_fit (ULS then DWLS, retry path) %7.2f s; one perturbed start (DWLS only) %7.2f s; estimated total for this group at S = %g: %7.0f s\n",
                   c, mt, np, secs[1], secs[2], ns, secs[1] + ns * secs[2])
        }
    }

    // ---- classification of the converged starts ----
    cls    = J(ns + 1, 1, 0)
    reprow = J(0, 1, .)
    nc     = 0
    okidx  = selectindex((conv :== 1) :& (F :< .))
    nok    = length(okidx)
    nconv  = sum(conv :== 1)
    if (nok > 0) {
        ord = okidx[order((F[okidx], okidx), (1, 2))]
        for (a = 1; a <= nok; a++) {
            ia = ord[a]
            if (cls[ia] == 0) {
                nc++
                cls[ia] = nc
                reprow  = reprow \ ia
                for (b = a + 1; b <= nok; b++) {
                    ib = ord[b]
                    if (cls[ib] == 0) {
                        if (abs(F[ib] - F[ia]) <= 1e-8 * max((F[ia], F[ib]))) {
                            cls[ib] = nc
                        }
                    }
                }
            }
        }
    }

    // ---- within-class comparison against the representative ----
    sd  = J(ns + 1, 1, .)
    rdl = J(ns + 1, 1, .)
    rdp = J(ns + 1, 1, .)
    isd = J(ns + 1, 1, 0)
    nrna = 0
    for (j = 1; j <= ns + 1; j++) {
        if (cls[j] > 0) {
            r = reprow[cls[j]]
            if (j != r) {
                sd[j]  = ms_mad(SG[., j], SG[., r])
                rdl[j] = ms_mad(RL[., j], RL[., r])
                rdp[j] = ms_mad(RP[., j], RP[., r])
                neq = 0
                if (!missing(sd[j])) {
                    if (sd[j] > 1e-6) {
                        neq = 1
                    }
                }
                if (!missing(rdl[j])) {
                    if (rdl[j] > 1e-4) {
                        neq = 1
                    }
                }
                if (!missing(rdp[j])) {
                    if (rdp[j] > 1e-4) {
                        neq = 1
                    }
                }
                if (missing(rdl[j]) | missing(rdp[j])) {
                    nrna++
                }
                isd[j] = neq
                if (neq) {
                    printf("{err}EQUAL FIT, DIFFERENT SOLUTION: case %s metric %s start %g vs class representative start %g (class %g): |dF|/F %9.2e, sigma-hat diff %9.2e, rotated Lambda diff %9.2e, rotated Phi diff %9.2e\n",
                           c, mt, j - 1, r - 1, cls[j], abs(F[j] - F[r]) / max((F[j], F[r], 1e-300)), sd[j], rdl[j], rdp[j])
                }
            }
        }
    }
    neqd = sum(isd)

    // ---- summary ----
    printf("{txt}  F-classes among %g converged starts with finite F: %g\n", nok, nc)
    for (j = 1; j <= nc; j++) {
        ia  = reprow[j]
        ncl = sum(cls :== j)
        fg  = F[ia] - F[reprow[1]]
        relg = 0
        if (max((F[ia], F[reprow[1]])) > 0) {
            relg = fg / max((F[ia], F[reprow[1]]))
        }
        printf("{txt}    class %g: F %15.10e, gap to best %10.3e (rel %9.2e), %g start(s), representative start %g\n",
               j, F[ia], fg, relg, ncl, ia - 1)
    }

    msd = 0
    mrl = 0
    mrp = 0
    nbest = 0
    ngap = 0
    for (j = 1; j <= ns + 1; j++) {
        if (cls[j] == 1) {
            nbest++
            if (j != reprow[1]) {
                if (!missing(sd[j])) {
                    msd = max((msd, sd[j]))
                }
                else {
                    ngap++
                }
                if (!missing(rdl[j])) {
                    mrl = max((mrl, rdl[j]))
                }
                if (!missing(rdp[j])) {
                    mrp = max((mrp, rdp[j]))
                }
            }
        }
    }
    nstadm      = sum(stadm :== 1)
    nstadm_conv = sum((stadm :== 1) :& (conv :== 1))
    prodcls     = cls[1]
    bestF       = .
    if (nc > 0) {
        bestF = F[reprow[1]]
    }
    if (nc > 0) {
        fg = abs(F[1] - F[reprow[1]])
        relg = 0
        if (max((F[1], F[reprow[1]])) > 0) {
            relg = fg / max((F[1], F[reprow[1]]))
        }
    }
    else {
        relg = .
    }
    printf("{res}SUMMARY case %s metric %s: starts %g (incl. production), converged %g, F-classes %g, in best class %g, production in class %g, best F %15.10e, production F %15.10e, rel gap %9.2e, max sigma-hat diff in best class %9.2e, max rotated Lambda diff %9.2e, max rotated Phi diff %9.2e, EQUAL FIT DIFFERENT SOLUTION %g, inadmissible starts %g (converged %g), block Psi not identity or missing %g, rotated pair unavailable %g\n",
           c, mt, ns + 1, nconv, nc, nbest, prodcls, bestF, F[1], relg, msd, mrl, mrp, neqd,
           nstadm, nstadm_conv, nnonid, nrna)

    // ---- CSV rows, one per start ----
    rows_s = J(ns + 1, 1, "")
    for (j = 1; j <= ns + 1; j++) {
        line = c + "," + mt + "," + strofreal(j - 1) + "," + strofreal(stadm[j]) + ","
        line = line + (srow[j] == "" ? "none" : srow[j]) + "," + strofreal(conv[j]) + "," + strofreal(its[j]) + ","
        line = line + strtrim(strofreal(F[j], "%21.15g")) + "," + strtrim(strofreal(gm[j], "%21.15g")) + ","
        line = line + strofreal(sadm[j]) + "," + strtrim(strofreal(secs[j], "%21.6g")) + ","
        line = line + strofreal(cls[j]) + ","
        if (cls[j] > 0) {
            r = reprow[cls[j]]
            line = line + strtrim(strofreal(abs(F[j] - F[r]) / max((F[j], F[r], 1e-300)), "%21.15g")) + ","
        }
        else {
            line = line + ".,"
        }
        line = line + strtrim(strofreal(sd[j], "%21.15g")) + "," + strtrim(strofreal(rdl[j], "%21.15g")) + ","
        line = line + strtrim(strofreal(rdp[j], "%21.15g")) + "," + strofreal(isd[j])
        rows_s[j] = line
    }
    r = fopen(path, "a")
    for (j = 1; j <= ns + 1; j++) {
        fput(r, rows_s[j])
    }
    fclose(r)
}

// one fixture: Stage 1 once, then identify and ms_group for each metric in mets
void ms_fixture(string scalar c, string scalar canonM, string scalar canonU,
                string scalar efalist, string scalar vars, real scalar K,
                real scalar ns, string scalar mets, string scalar path)
{
    struct dwlsmv_stage1 scalar st
    struct dwlsmv_parmap scalar par
    string rowvector mt, lines
    string scalar out
    real matrix Y
    real rowvector tv
    real scalar i, p

    Y = st_data(., tokens(vars))
    p = cols(Y)
    timer_clear(2)
    timer_on(2)
    st = dwls_sample_stats(Y, J(p, 1, K))
    timer_off(2)
    tv = timer_value(2)
    printf("{txt}FIXTURE %s: N %g, p %g, K %g; Stage 1 took %7.2f s\n", c, st.N, p, K, tv[1])

    mt = tokens(mets)
    for (i = 1; i <= cols(mt); i++) {
        st_local("efamsg", "<unset>")
        st_local("efaout", "<unset>")
        if (mt[i] == "marker") {
            out = dwlsmv_m11_efa_canon(canonM, efalist)
        }
        else {
            out = dwlsmv_m11_efa_canon(canonU, efalist)
        }
        if (st_local("efamsg") != "") {
            printf("{err}  case %s %s: refused or efamsg not set: '%s'\n", c, mt[i], st_local("efamsg"))
            continue
        }
        lines = select(tokens(out, ";"), tokens(out, ";") :!= ";")
        par   = dwls_identify(subinstr(out, ";", char(10)), st.map)
        ms_group(st, par, c, mt[i], tokens(substr(lines[1], 8, .)), tokens(efalist), ns, path)
    }
}

end

* one case: translate under both metrics (as tc_case), then the Mata run
capture program drop ms_case
program ms_case
    args c K blk model opts S mets csv
    import delimited using "fixtures/data/esem_`c'.csv", clear varnames(1) delimiters(",")
    foreach mt in marker unitvariance {
        capture noisily _dwlsmv_translate , paths(`model') semopts(`opts') metric(`mt') efa(`blk')
        if _rc {
            display as error "  case `c' `mt': _dwlsmv_translate rc " _rc
            c_local ms_bad 1
            exit
        }
        local canon_`mt' `"`r(canon)'"'
        local ind `r(ind)'
    }
    capture noisily mata: ms_fixture("`c'", st_local("canon_marker"), st_local("canon_unitvariance"), "`blk'", "`ind'", `K', `S', "`mets'", st_local("csv"))
    if _rc {
        display as error "  case `c': the Mata run aborted, rc " _rc " (the cases after it still run)"
        c_local ms_bad 1
        exit
    }
    c_local ms_bad 0
end

display as text "esem_multistart: S = `S' perturbed starts per group, cases `cases', metrics `metrics', seed 20261207 (rng mt64)"
display as text "esem_multistart: per-start CSV at `csv'"
mata: ms_csvhead(st_local("csv"))

local nbad 0
foreach c of local cases {
    ms_case "`c'" `K_`c'' "`blk_`c''" "`mod_`c''" "`opt_`c''" `S' "`metrics'" "`csv'"
    local nbad = `nbad' + `ms_bad'
}

adopath - "`here'/src/ado"
adopath - "`here'/build"

display as text "esem_multistart: done; `nbad' case(s) aborted or not translated (a diagnostic: nothing here passes or fails)"
exit 0
