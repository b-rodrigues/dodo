*! Drafted 2026-11-27 by a read-only agent; first executed 2026-12-01 under StataMP 18
*! (green on the first run, fixture from gen_rescov_fitidx.R under R 4.6.0, lavaan 0.7.2).
*!
*! Fit indices, SRMR, e(Resid) and e(Nresid) with freed residual covariances (ptype 10)
*! against lavaan (tier 2). Coverage gap B4 of the residual-covariance step 6 review.
*! Fixture: fixtures/expected/lavaan_rescov_fitidx.csv from fixtures/generate/gen_rescov_fitidx.R
*! (cells P4 and P5 of gen_rescov.R, rescov_long.csv, plus P4one: the P4 model with the one
*! rescov y1 ~ y4, CHOSEN AFTER MEASURING: added because P4 and P5 sit at the RMSEA and CFI
*! clamps; see the generator).
*!
*! Subject: dwlsmv_fitidx*, dwlsmv_resid, dwlsmv_resid_rank, dwlsmv_m11_resid (posting).
*! Decision under test: package.md section 9, owner decision D6: freed pairs kept at their
*! computed near-zero values in e(Resid), e(Nresid) and the ranking (ranked last), SRMR
*! divisor P + p unchanged. D6 also says the lavaan convention for freed pairs is a
*! VALIDATION ITEM: it is recorded and printed here (check 4), never asserted, and never a
*! reason to change dwlsmv. The generator measured (scratch run, 2026-11-27) that the srmr
*! of lavaan equals sqrt(sum e^2 / (P + p)) over all pairs, so no difference is expected.
*!
*! Checks, per cell (each failure is named; the test exits 9 on any):
*!   1  fit indices against lavaan at spec 7.2 test-statistic tier, 1e-8 abs + 1e-5 rel
*!      (as test_fitidx.do check 5): e(T3) vs chisq.scaled, e(T3_b) vs baseline.chisq.scaled,
*!      e(rmsea_s), e(cfi_s), e(tli_s) vs the .scaled rows; e(df_T3), e(df_T3_b), e(N) exact.
*!   2  e(Resid) against the e = r - rho of lavaan at every pair, within the e_tol of the
*!      fixture (theta-hat tier on rho + correlation tier on r, the sum: header of
*!      99t_lavaan_srmr.R). e(Resid) has no missing entry and e(Nresid) is missing exactly on
*!      its diagonal (a freed pair is kept, not marked missing: D6).
*!   3  the freed pairs, first-order condition: |e(Resid)| <= e_tol at each freed pair, and
*!      |e(Nresid)| <= the z_hi bound of the fixture at it (worst-case interval of 99t_, with
*!      the near-zero e of lavaan itself). Sized from the existing tiers; nothing new.
*!   4  SRMR: within srmr_tol of the hand value on the residuals of lavaan (the dwlsmv
*!      definition); divisor: e(srmr)^2 (P + p) = sum over pairs of e(Resid)^2 to 1e-12 (as
*!      test_resid_diag.do A), with a power control that the divisor P + p - k would differ by
*!      more than 1e-3 relative. D6 record: the srmr of lavaan, the gap to it, and the
*!      conventions it matches are PRINTED; a difference is recorded and does not fail.
*!   5  the ranking: dwlsmv_resid_rank(e(Nresid), P) has P rows, and the freed pairs are its
*!      last rows (as a set), asserted where the worst-case intervals of the fixture determine
*!      it (every freed z_hi below every other pair z_lo), else printed only.
*!
*! MUTATION LIST (one-line diffs; the check that must kill each):
*!   M1  dwlsmv_resid: divisor (P + p) -> (P + p - k), k the number of ptype 10 pairs     4 (all cells)
*!   M2  dwlsmv_resid: Zo missing at a freed pair (or the rank skips it)                  2, 3, 5
*!   M3  dwlsmv_resid_rank: ascending |z| (freed pairs first)                             5 (all cells)
*!   M4  dwls_model: rho without theta_jk (rescov dropped from the polychoric rows)       2, 3
*!       (production mutation; many other tests also fail)
*!   M5  the T3 df ignores the freed column (df = 15 - 7 on P4one), or the fit-index n    1
*!       is wrong: RMSEA and CFI errors are visible ONLY on P4one (P4 and P5 are at the
*!       clamps, RMSEA 0, CFI 1)
*!   M6  e(srmr) over the non-freed pairs, divisor P + p: an EQUIVALENT mutant at the tier
*!       (freed e is about 1e-8, so the sum is unchanged to about 1e-16); only the divisor
*!       (M1) is observable. Record it so in the ledger.
*!
*! MUTATION RESULTS (2026-12-01, StataMP 18, scratch worktrees; ledger in
*! E-076). M1, M2, M3 killed at the checks listed. M4 killed
*! earlier than listed: the fit itself fails (rc 3498, rank(Delta) 19 of 22 at the
*! identification check), so checks 2 and 3 are never reached. M5 run as two mutants:
*! M5a (fit-index df + k) killed by check 1 on all cells (TLI on P4/P5; RMSEA, CFI, TLI on
*! P4one); M5b (fit-index n = N, not N - G) killed by check 1 on P4one only (RMSEA). M6
*! survives, as predicted: equivalent.
*!
*! Tolerances (all existing tiers; none new): fit indices 1e-8 + 1e-5 rel (test_fitidx.do 5);
*! e within e_tol and srmr within srmr_tol (99t_lavaan_srmr.R, as test_resid_diag.do B);
*! divisor identity 1e-12 (test_resid_diag.do A). The 1e-3 divisor power control is not a
*! tolerance: it only requires the wrong divisor to be distinguishable (8 percent on these
*! data, measured in the scratch run of the generator).
*!
*! Return codes: 0 pass, 8 skip (fixture absent), 9 failure.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

capture confirm file "fixtures/expected/lavaan_rescov_fitidx.csv"
if _rc {
    display as text "test_fitidx_rescov: fixtures/expected/lavaan_rescov_fitidx.csv absent (run gen_rescov_fitidx.R); skipped"
    exit 8
}

quietly do tools/build_mlib.do
local here `c(pwd)'
adopath ++ "`here'/build"
adopath ++ "`here'/src/ado"
mata: mata mlib index
capture noisily do "tests/dwlsmv_assert.mata"
if _rc {
    display as error "test_fitidx_rescov: tests/dwlsmv_assert.mata failed to load"
    exit 9
}

local nfail 0

* ---- fixture: stringcols(_all), delimiters(","), strtoreal() ----------------------------------
import delimited using "fixtures/expected/lavaan_rescov_fitidx.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: TF_C = st_sdata(., "cell")
mata: TF_Q = st_sdata(., "quantity")
mata: TF_I = strtoreal(st_sdata(., "i"))
mata: TF_J = strtoreal(st_sdata(., "j"))
mata: TF_V = strtoreal(st_sdata(., "value"))
mata: TF_FAIL = J(0, 1, "")

mata:

void tf_fail(string scalar msg)
{
    external string colvector TF_FAIL

    TF_FAIL = TF_FAIL \ msg
}

void tf_check(real scalar ok, string scalar msg)
{
    if (!ok) {
        tf_fail(msg)
    }
}

// the scalar quantity of a cell in the fixture, or missing if there is not exactly one row
real scalar tf_sc(string scalar cell, string scalar q)
{
    external string colvector TF_C, TF_Q
    external real colvector TF_I, TF_V
    real colvector ix

    ix = selectindex((TF_C :== cell) :& (TF_Q :== q) :& (TF_I :>= .))
    if (rows(ix) != 1) {
        return(.)
    }
    return(TF_V[ix])
}

// position of the pair (i, j), i < j, in the spec order (i outer, j inner)
real scalar tf_pk(real scalar i, real scalar j, real scalar p)
{
    return((i - 1) * p - i * (i - 1) / 2 + (j - i))
}

// the pair quantity of a cell in the fixture as a P x 1 vector in the spec order (missing if absent)
real colvector tf_pr(string scalar cell, string scalar q, real scalar p)
{
    external string colvector TF_C, TF_Q
    external real colvector TF_I, TF_J, TF_V
    real colvector out, ix
    real scalar a

    out = J(p * (p - 1) / 2, 1, .)
    ix  = selectindex((TF_C :== cell) :& (TF_Q :== q) :& (TF_I :< .))
    for (a = 1; a <= rows(ix); a++) {
        out[tf_pk(TF_I[ix[a]], TF_J[ix[a]], p)] = TF_V[ix[a]]
    }
    return(out)
}

// one cell, on the active dwlsmv e()
void tf_cell(string scalar cell, real scalar df_want, real scalar nf_want)
{
    real matrix E, Z, Rk
    real colvector ii, jj, eo, zo, e_fx, etol, se_fx, gk_fx, freed, fr, nfr, EPSG, aa, zlo, zhi
    real colvector last, lastk, sorted_fr
    real scalar p, P, N, k, a, b, nf, v, w, rg, wfi, rg_e, ok, isdet, srmr_dw, srmr_fx, srmr_lav, srmr_tol
    real scalar conv_gap, sse, alt, gk_rg
    string rowvector ename, fname
    string scalar tag

    tag = cell + ": "
    p   = tf_sc(cell, "p")
    P   = tf_sc(cell, "P")
    N   = tf_sc(cell, "N")
    if (p != 6 | P != 15) {
        tf_fail(tag + "the fixture does not hold p = 6, P = 15")
        return
    }
    e_fx     = tf_pr(cell, "e", p)
    etol     = tf_pr(cell, "e_tol", p)
    se_fx    = tf_pr(cell, "se_r", p)
    gk_fx    = tf_pr(cell, "gamma_kk", p)
    freed    = tf_pr(cell, "freed", p)
    srmr_fx  = tf_sc(cell, "srmr_hand")
    srmr_lav = tf_sc(cell, "srmr")
    srmr_tol = tf_sc(cell, "srmr_tol")
    conv_gap = tf_sc(cell, "srmr_conv_gap")
    if (missing(e_fx) + missing(etol) + missing(se_fx) + missing(gk_fx) + missing(freed) + missing(srmr_fx) + missing(srmr_lav) + missing(srmr_tol) + missing(conv_gap) + missing(N) > 0) {
        tf_fail(tag + "a fixture column or scalar is missing")
        return
    }
    fr  = selectindex(freed :== 1)
    nfr = selectindex(freed :== 0)
    nf  = rows(fr)
    tf_check(nf == nf_want, tag + "the fixture frees " + strofreal(nf) + " pairs, expected " + strofreal(nf_want))
    tf_check(tf_sc(cell, "freed_last") == 1, tag + "the own ranking of lavaan does not put the freed pairs last")

    // ---- the posted objects
    E = st_matrix("e(Resid)")
    Z = st_matrix("e(Nresid)")
    if (rows(E) != p | cols(E) != p | rows(Z) != p | cols(Z) != p) {
        tf_fail(tag + "e(Resid) or e(Nresid) is not 6 x 6")
        return
    }
    ii = J(P, 1, .)
    jj = J(P, 1, .)
    k  = 0
    for (a = 1; a < p; a++) {
        for (b = a + 1; b <= p; b++) {
            k++
            ii[k] = a
            jj[k] = b
        }
    }
    eo = J(P, 1, .)
    zo = J(P, 1, .)
    for (k = 1; k <= P; k++) {
        eo[k] = E[ii[k], jj[k]]
        zo[k] = Z[ii[k], jj[k]]
    }

    // ---- 1. fit indices
    ename = ("T3", "T3_b", "rmsea_s", "cfi_s", "tli_s")
    fname = ("chisq.scaled", "baseline.chisq.scaled", "rmsea.scaled", "cfi.scaled", "tli.scaled")
    wfi = 0
    for (a = 1; a <= cols(ename); a++) {
        v  = st_numscalar("e(" + ename[a] + ")")
        w  = tf_sc(cell, fname[a])
        rg = dwlsmv_gapratio(v, w, 1e-8, 1e-5)
        if (missing(rg)) {
            tf_fail(tag + "1 e(" + ename[a] + ") or its lavaan row is missing")
        }
        else {
            wfi = max((wfi, rg))
            tf_check(rg <= 1, tag + "1 e(" + ename[a] + ") " + strofreal(v, "%21.15g") + " vs lavaan " + fname[a] + " " + strofreal(w, "%21.15g") + ", ratio " + strofreal(rg) + " of the tier")
        }
    }
    tf_check(st_numscalar("e(df_T3)") == df_want, tag + "1 e(df_T3) is " + strofreal(st_numscalar("e(df_T3)")) + ", expected " + strofreal(df_want))
    tf_check(st_numscalar("e(df_T3)") == tf_sc(cell, "df"), tag + "1 e(df_T3) differs from the df of lavaan")
    tf_check(st_numscalar("e(df_T3_b)") == tf_sc(cell, "baseline.df"), tag + "1 e(df_T3_b) differs from the baseline.df of lavaan")
    tf_check(st_numscalar("e(N)") == tf_sc(cell, "ntotal"), tag + "1 e(N) differs from the ntotal of lavaan")
    tf_check(st_numscalar("e(N)") == N, tag + "1 e(N) differs from the N of the fixture")

    // ---- 2. e(Resid) against lavaan at every pair; no missing in e(Resid); e(Nresid) missing on the diagonal only
    tf_check(missing(E) == 0, tag + "2 e(Resid) has a missing entry")
    tf_check(missing(Z) == p, tag + "2 e(Nresid) has " + strofreal(missing(Z)) + " missing entries, expected the " + strofreal(p) + " of its diagonal (a freed pair is kept, D6)")
    tf_check(max(abs(diagonal(E))) == 0 & max(abs(E - transposeonly(E))) == 0, tag + "2 e(Resid) is not symmetric with a zero diagonal")
    rg_e = max(abs(eo :- e_fx) :/ etol)
    tf_check(rg_e <= 1, tag + "2 e(Resid) outside the e_tol of the fixture, worst ratio " + strofreal(rg_e))

    // ---- 3. the freed pairs: first-order condition at the existing tiers
    EPSG = (1e-8 :+ 1e-8 :* gk_fx) :/ gk_fx
    tf_check(all(EPSG :< 1), tag + "3 the gamma_kk interval is not below 1")
    aa  = abs(e_fx) :- etol
    zlo = (aa :* (aa :> 0)) :/ (se_fx :* sqrt(1 :+ EPSG))
    zhi = (abs(e_fx) :+ etol) :/ (se_fx :* sqrt(1 :- EPSG))
    for (a = 1; a <= nf; a++) {
        k = fr[a]
        tf_check(abs(eo[k]) <= etol[k], tag + "3 freed pair (" + strofreal(ii[k]) + "," + strofreal(jj[k]) + "): e(Resid) " + strofreal(eo[k], "%12.4e") + " exceeds e_tol " + strofreal(etol[k], "%12.4e"))
        tf_check(!missing(zo[k]), tag + "3 freed pair (" + strofreal(ii[k]) + "," + strofreal(jj[k]) + "): e(Nresid) is missing")
        if (!missing(zo[k])) {
            tf_check(abs(zo[k]) <= zhi[k], tag + "3 freed pair (" + strofreal(ii[k]) + "," + strofreal(jj[k]) + "): |e(Nresid)| " + strofreal(abs(zo[k]), "%12.4e") + " exceeds z_hi " + strofreal(zhi[k], "%12.4e"))
        }
    }

    // ---- 4. SRMR
    srmr_dw = st_numscalar("e(srmr)")
    if (missing(srmr_dw)) {
        tf_fail(tag + "4 e(srmr) is missing")
        return
    }
    tf_check(abs(srmr_dw - srmr_fx) / srmr_tol <= 1, tag + "4 e(srmr) " + strofreal(srmr_dw, "%21.15g") + " vs the hand value on the residuals of lavaan " + strofreal(srmr_fx, "%21.15g") + ", ratio " + strofreal(abs(srmr_dw - srmr_fx) / srmr_tol) + " of srmr_tol")
    sse = quadsum(eo :^ 2)
    tf_check(dwlsmv_gapratio(srmr_dw, sqrt(sse / (P + p)), 1e-12, 1e-12) <= 1, tag + "4 e(srmr) is not sqrt(sum e^2 / (P + p)) at 1e-12: the divisor changed")
    alt = sqrt(sse / (P + p - nf))
    tf_check(abs(alt / srmr_dw - 1) > 1e-3, tag + "4 power control: the divisor P + p - k would not be distinguishable")
    printf("{txt}  %-6s D6 record: lavaan srmr %12.10f, dwlsmv %12.10f, |gap| %8.2e (%5.3f of srmr_tol); lavaan convention gap to all pairs / P + p: %8.2e; to freed left out / P + p: %8.2e; to freed left out / P + p - k: %8.2e\n",
           cell, srmr_lav, srmr_dw, abs(srmr_dw - srmr_lav), abs(srmr_dw - srmr_lav) / srmr_tol, conv_gap,
           abs(srmr_lav - tf_sc(cell, "srmr_hand_nofreed_Pp")), abs(srmr_lav - tf_sc(cell, "srmr_hand_nofreed_PpK")))
    if (conv_gap > 1e-12) {
        printf("{txt}  %-6s D6 DISCREPANCY RECORDED: srmr of lavaan is not the dwlsmv definition on the residuals of lavaan; assess, do not tune (owner D6)\n", cell)
    }

    // ---- 5. the ranking
    Rk = dwlsmv_resid_rank(Z, P)
    tf_check(rows(Rk) == P & cols(Rk) == 2, tag + "5 the ranking has " + strofreal(rows(Rk)) + " rows, expected " + strofreal(P) + " (a freed pair was dropped from it)")
    isdet = (max(zhi[fr]) < min(zlo[nfr]))
    if (rows(Rk) == P) {
        last  = ((P - nf + 1)::P)
        lastk = J(nf, 1, .)
        for (a = 1; a <= nf; a++) {
            lastk[a] = tf_pk(Rk[last[a], 1], Rk[last[a], 2], p)
        }
        sorted_fr = sort(fr, 1)
        ok = all(sort(lastk, 1) :== sorted_fr)
        if (isdet) {
            tf_check(ok, tag + "5 the freed pairs are not the last " + strofreal(nf) + " rows of the ranking although the intervals determine it")
        }
        printf("{txt}  %-6s ranking: freed pairs %s last (%s); last rows %s\n", cell, (ok ? "ARE" : "are NOT"),
               (isdet ? "determined by the tier intervals, asserted" : "UNDETERMINED, printed only"), invtokens(strofreal(transposeonly(lastk))))
    }

    // diagnostic, printed: gamma_kk implied by dwlsmv (from e / z at the non-freed pairs) against the fixture
    gk_rg = 0
    for (a = 1; a <= rows(nfr); a++) {
        k = nfr[a]
        if (!missing(zo[k])) {
            if (zo[k] != 0) {
                gk_rg = max((gk_rg, dwlsmv_gapratio(N * (eo[k] / zo[k])^2, gk_fx[k], 1e-8, 1e-8)))
            }
        }
    }
    printf("{txt}  %-6s T3 %9.4f (lavaan %9.4f) df %g; rmsea %7.4f cfi %7.4f tli %7.4f; worst fit-index ratio %5.3f; worst e ratio %5.3f; freed |e| max %8.2e |z| max %8.2e; gamma_kk implied ratio %g (printed, not asserted)\n",
           cell, st_numscalar("e(T3)"), tf_sc(cell, "chisq.scaled"), st_numscalar("e(df_T3)"), st_numscalar("e(rmsea_s)"),
           st_numscalar("e(cfi_s)"), st_numscalar("e(tli_s)"), wfi, rg_e, max(abs(eo[fr])), max(abs(zo[fr])), gk_rg)
}

end

* ---- the data (rescov_long.csv, y1-y6, codes 1-3, N = 1000), as tr_load of test_translate_rescov.do ----
capture program drop tf_load
program tf_load
    import delimited using "fixtures/data/rescov_long.csv", ///
        clear varnames(1) delimiters(",") stringcols(_all)
    quietly destring y*, replace
end

* options, expected df, expected number of freed pairs, per cell
local opt_P4    "cov(e.y1*e.y4 e.y2*e.y5 e.y3*e.y6) metric(unitvariance)"
local opt_P5    "cov(e.y1*e.y4 e.y2*e.y5 e.y3*e.y6)"
local opt_P4one "cov(e.y1*e.y4) metric(unitvariance)"
local df_P4 5
local df_P5 5
local df_P4one 7
local nf_P4 3
local nf_P5 3
local nf_P4one 1

foreach cl in P4 P5 P4one {
    display as text _n "cell `cl'"
    tf_load
    capture noisily quietly dwlsmv (F1 -> y1 y2 y3) (F2 -> y4 y5 y6), `opt_`cl''
    if _rc {
        display as error "  `cl': the fit failed, rc " _rc
        local ++nfail
        continue
    }
    if e(converged) != 1 {
        display as error "  `cl': e(converged) is " e(converged)
        local ++nfail
        continue
    }
    if "`e(indicators)'" != "y1 y2 y3 y4 y5 y6" {
        display as error "  `cl': e(indicators) is `e(indicators)'"
        local ++nfail
        continue
    }
    local rn : rownames e(Resid)
    local cn : colnames e(Nresid)
    if "`rn'" != "y1 y2 y3 y4 y5 y6" | "`cn'" != "y1 y2 y3 y4 y5 y6" {
        display as error "  `cl': e(Resid) rows or e(Nresid) columns are not named y1-y6 in order: `rn' / `cn'"
        local ++nfail
        continue
    }
    mata: tf_cell("`cl'", `df_`cl'', `nf_`cl'')
}

* ---- verdict ------------------------------------------------------------------------------------
mata: st_local("nmata", strofreal(rows(TF_FAIL)))
mata: for (i = 1; i <= rows(TF_FAIL); i++) printf("{err}%s\n", TF_FAIL[i])
local nfail = `nfail' + `nmata'
adopath - "`here'/src/ado"
adopath - "`here'/build"
if `nfail' {
    display as error _n "test_fitidx_rescov: `nfail' failure(s)"
    exit 9
}
display as result "test_fitidx_rescov: with freed residual covariances the fit indices match lavaan, SRMR keeps divisor P + p, freed pairs are near zero in e(Resid) and e(Nresid) and rank last"
exit 0
