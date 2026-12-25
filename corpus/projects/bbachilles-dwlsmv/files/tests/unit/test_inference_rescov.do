*! Executed under StataMP 18 on 2026-11-24: passed at first run, worst ratio
*! 1.0e-2 of the test-statistic tier (P7a T3); controls fail it by 5e3-3e6.
*!
*! Residual covariances (ptype 10, canonical rescov) end to end: cells P2, P3,
*! P4, P5, P6, P7a, P8 of fixtures/generate/gen_rescov.R, each fitted from a
*! HAND-WRITTEN CANONICAL SPECIFICATION (Module 11 does not emit rescov yet, so
*! there is no surface syntax here) through dwls_sample_stats -> dwls_identify
*! -> dwls_fit -> dwls_inference, and compared with
*! fixtures/expected/lavaan_rescov_fit.csv (long: cell, quantity, value;
*! lavaan WLSMV, delta, scaled.shifted; std.lv TRUE except P5 = marker metric).
*! Canonical grammar: spec Section 4.8. Template: test_inference.do.
*!
*! DATA CODING. dwls_sample_stats() wants categories coded 0..K-1
*! (dwlsmv_catcounts). case_E is coded 0..2 and is read as it stands.
*! rescov_long.csv is coded 1..3, so this file subtracts 1 from every entry
*! before dwls_sample_stats(); lavaan treats the items as ordered factors, so
*! its fit is invariant to the recoding. K = 3 for every item.
*!
*! NPAR. lavaan's npar counts thresholds as well as loadings, factor
*! (co)variances, the structural coefficient and residual covariances, and so
*! does par.npar (theta orders thresholds first): P2 = 8 + 4 + 1 = 13.
*!
*! Tolerances, all set BEFORE any run and none chosen after seeing a result:
*!   Tr(M), Tr(M^2), a    1e-5 relative            spec 7.2, test-statistic tier
*!   b                    1e-6 absolute, no rel.   spec 7.2
*!   T3                   1e-6 absolute + 1e-5 rel spec 7.2
*!   df                   exact                    spec 7.2
*!   N, npar              exact                    bookkeeping, no tolerance
*!   P3 T_raw vs lavaan T 1e-6 absolute, no rel.   this is the ABSOLUTE term
*!                        of the T3 tier, not a new tolerance. Spec 7.2 has no
*!                        row of its own for T_raw; with df = 0 both values
*!                        are ~0 and T3 = T_raw, so the T3 tier is the one
*!                        that applies. (Open: whether T_raw wants a row.)
*! These are test_inference.do check 3's, used the same way through
*! dwlsmv_gapratio(). The ratio printed is |gap| / tolerance; pass is <= 1.
*!
*! The checks, per cell:
*!   1  dwls_fit() converged; otherwise the cell is recorded as a failure and
*!      the rest of the cell is skipped.
*!   2  N equals the fixture's N and par.npar equals the fixture's npar.
*!   3  T3_df equals the fixture's df exactly (1, 0, 5, 5, 4, 7, 7).
*!   4  df > 0: Tr(M), Tr(M^2), a, b and T3 at the tiers above; the worst
*!      ratio and both T3 values are printed. Tr(M) and Tr(M^2) are formed by
*!      dwlsmv_traces(Delta, Gamma) as test_inference check 3 does; dwls_inference
*!      stores a and b only.
*!   5  P3 only (df = 0): T3_df = 0, T3 = T_raw exactly, shift_a and shift_b
*!      missing (test_inference check 6), and T_raw against lavaan's T.
*!   6  P4 against P5, the same model on two metrics: |T3_P4 - T3_P5| is
*!      PRINTED, not asserted. Each is already held to lavaan by check 4.
*!   7  POWER CONTROL, every df > 0 cell: refit with the rescov line(s)
*!      removed. Its T3 must FAIL the T3 tier against lavaan's T3 (a finite
*!      ratio > 1; a missing ratio fails the control), so the T3 comparison
*!      itself, not the df check, is shown to see a missing rescov. Its T3_df
*!      must be lavaan's df plus the number of rescovs dropped. (Set before any
*!      run: the drafted version passed on df alone, which shows nothing.)
*!
*! There is no error path in this file, so no rc 3498 assertion.
*! Reference CSVs are read with stringcols(_all), strtoreal() and
*! delimiters(","), for the two import traps (float typing, '|' as delimiter).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off

foreach f in tests/dwlsmv_assert.mata               ///
             src/mata/dwlsmv_types.mata             ///
             src/mata/dwlsmv_mg_check.mata          ///
             src/mata/dwlsmv_mg_sub.mata            ///
             src/mata/dwlsmv_mg_parts.mata          ///
             src/mata/dwlsmv_mg_sigma.mata          ///
             src/mata/dwlsmv_mg_dcols.mata          ///
             src/mata/dwlsmv_id_parse.mata          ///
             src/mata/dwlsmv_id_cx.mata             ///
             src/mata/dwlsmv_id_rank.mata           ///
             src/mata/dwlsmv_id_tie.mata            ///
             src/mata/dwlsmv_id_groups.mata         ///
             src/mata/dwlsmv_id_opname.mata         ///
             src/mata/dwlsmv_statmap_build.mata     ///
             src/mata/dwlsmv_statmap_q.mata         ///
             src/mata/dwlsmv_s2_guard.mata          ///
             src/mata/dwlsmv_pos_slope.mata         ///
             src/mata/dwlsmv_cx1_check.mata         ///
             src/mata/dwlsmv_cx1_fit_check.mata     ///
             src/mata/dwlsmv_pos_tau.mata           ///
             src/mata/dwlsmv_pos_rho.mata           ///
             src/mata/dwlsmv_catcounts.mata         ///
             src/mata/dwlsmv_catdegen.mata          ///
             src/mata/dwlsmv_cumprop.mata           ///
             src/mata/dwlsmv_thresholds.mata        ///
             src/mata/dwlsmv_psi_tau_table.mata     ///
             src/mata/dwlsmv_cellprob.mata          ///
             src/mata/dwlsmv_dcellprob_rho.mata     ///
             src/mata/dwlsmv_wmat.mata              ///
             src/mata/dwlsmv_crosstab.mata          ///
             src/mata/dwlsmv_pairinfo.mata          ///
             src/mata/dwls_polychoric.mata          ///
             src/mata/dwlsmv_koff.mata              ///
             src/mata/dwlsmv_psi_tau_stack.mata     ///
             src/mata/dwlsmv_psi_rho_table.mata     ///
             src/mata/dwlsmv_psi_matrix.mata        ///
             src/mata/dwlsmv_psibar.mata            ///
             src/mata/dwls_gamma.mata               ///
             src/mata/dwlsmv_emptycell1.mata        ///
             src/mata/dwlsmv_emptycell_repair.mata  ///
             src/mata/dwlsmv_emptycell_pairs.mata   ///
             src/mata/dwls_sample_stats.mata        ///
             src/mata/dwlsmv_nfac.mata              ///
             src/mata/dwlsmv_parvals.mata           ///
             src/mata/dwlsmv_matrices.mata          ///
             src/mata/dwlsmv_rystar.mata            ///
             src/mata/dwlsmv_corrvec.mata           ///
             src/mata/dwls_model.mata               ///
             src/mata/dwlsmv_delta_cols.mata        ///
             src/mata/dwls_delta.mata               ///
             src/mata/dwlsmv_canon_lines.mata       ///
             src/mata/dwlsmv_canon_find.mata        ///
             src/mata/dwlsmv_canon_status.mata      ///
             src/mata/dwlsmv_numrank.mata           ///
             src/mata/dwls_identify.mata            ///
             src/mata/dwlsmv_fdwls.mata             ///
             src/mata/dwlsmv_minimize.mata          ///
             src/mata/dwlsmv_signcanon.mata         ///
             src/mata/dwls_fit.mata                 ///
             src/mata/dwlsmv_hof_start.mata         ///
             src/mata/dwlsmv_asym.mata              ///
             src/mata/dwlsmv_acov.mata              ///
             src/mata/dwlsmv_traces.mata            ///
             src/mata/dwlsmv_scaleshift.mata        ///
             src/mata/dwls_inference.mata {
    capture noisily do "`f'"
    if _rc {
        display as error "test_inference_rescov: `f' failed to load"
        exit 9
    }
}

* ---- tier 2: lavaan's fit quantities, long format (cell, quantity, value) ----
import delimited using "fixtures/expected/lavaan_rescov_fit.csv", ///
    clear varnames(1) delimiters(",") stringcols(_all)
mata: RFC = st_sdata(., "cell")
mata: RFQ = st_sdata(., "quantity")
mata: RFV = strtoreal(st_sdata(., "value"))

* ---- the data ----------------------------------------------------------------
import delimited using "fixtures/data/case_E.csv", clear varnames(1) delimiters(",")
mata: YE = st_data(., .)
import delimited using "fixtures/data/rescov_long.csv", clear varnames(1) delimiters(",")
* rescov_long is coded 1..3; dwls_sample_stats() wants 0..K-1.
mata: YL = st_data(., .) :- 1

mata:

// Long-format lookup; missing when absent or blank, which every caller reports.
real scalar rs_get(string colvector cellcol, string colvector keycol,
                   real colvector valcol, string scalar wcell, string scalar wkey)
{
    real scalar i

    for (i = 1; i <= rows(keycol); i++) {
        if (cellcol[i] == wcell & keycol[i] == wkey) {
            return(valcol[i])
        }
    }
    return(.)
}

string scalar rs_spec(string rowvector lines)
{
    string scalar s
    real scalar i

    s = ""
    for (i = 1; i <= cols(lines); i++) {
        s = s + lines[i] + char(10)
    }
    return(s)
}

// The residual-covariance lines of a cell, as the canonical grammar writes them.
string rowvector rs_res(string scalar cell)
{
    if (cell == "P2" | cell == "P7a") {
        return(("rescov y2 y1 free"))
    }
    if (cell == "P3") {
        return(("rescov y3 y1 free"))
    }
    if (cell == "P8") {
        return(("rescov y5 y4 free"))
    }
    // P4, P5, P6
    return(("rescov y4 y1 free", "rescov y5 y2 free", "rescov y6 y3 free"))
}

// The canonical specification of a cell; withres = 0 drops its rescov lines.
string scalar rs_canon(string scalar cell, real scalar withres)
{
    string rowvector base, res, lam6, uv

    res  = J(1, 0, "")
    if (withres) {
        res = rs_res(cell)
    }
    lam6 = ("lambda f1 y1 free", "lambda f1 y2 free", "lambda f1 y3 free",
            "lambda f2 y4 free", "lambda f2 y5 free", "lambda f2 y6 free")
    uv   = ("metric unitvariance f1", "metric unitvariance f2")

    if (cell == "P2") {
        base = ("factor f", "ind y1 y2 y3 y4",
                "lambda f y1 free", "lambda f y2 free",
                "lambda f y3 free", "lambda f y4 free",
                "metric unitvariance f")
    }
    else if (cell == "P3") {
        base = ("factor f1 f2", "ind y1 y2 y3 y4",
                "lambda f1 y1 free", "lambda f1 y2 free",
                "lambda f2 y3 free", "lambda f2 y4 free",
                "psi f2 f1 free", uv)
    }
    else if (cell == "P4") {
        base = ("factor f1 f2", "ind y1 y2 y3 y4 y5 y6", lam6,
                "psi f2 f1 free", uv)
    }
    else if (cell == "P5") {
        // marker metric: first loading of each factor fixed at 1 by "metric
        // marker", factor variances and covariance free (as test_inference's
        // cor_marker)
        base = ("factor f1 f2", "ind y1 y2 y3 y4 y5 y6",
                "lambda f1 y2 free", "lambda f1 y3 free",
                "lambda f2 y5 free", "lambda f2 y6 free",
                "psi f1 f1 free", "psi f2 f2 free", "psi f1 f2 free",
                "metric marker f1 y1", "metric marker f2 y4")
    }
    else if (cell == "P6") {
        base = ("factor f1 f2", "ind y1 y2 y3 y4 y5 y6",
                "lambda f1 y1 free", "lambda f1 y2 free",
                "lambda f1 y3 free", "lambda f1 y4 free",
                "lambda f2 y4 free", "lambda f2 y5 free", "lambda f2 y6 free",
                "psi f2 f1 free", uv)
    }
    else {
        // P7a, P8: f2 regressed on f1, both unit variance; for the endogenous
        // f2 that fixes the DISTURBANCE variance (Module 3 expands metric)
        base = ("factor f1 f2", "ind y1 y2 y3 y4 y5 y6", lam6,
                "beta f2 f1 free", uv)
    }
    return(rs_spec((base, res)))
}

// Identify, fit, and (when converged) run dwls_inference().
struct dwlsmv_fit scalar rs_infer(struct dwlsmv_stage1 scalar st, string scalar canon)
{
    struct dwlsmv_parmap scalar par
    struct dwlsmv_fit scalar fit

    par = dwls_identify(canon, st.map)
    fit = dwls_fit(st, par)
    if (fit.converged == 1) {
        dwls_inference(fit)
    }
    return(fit)
}

// The worst of several gap ratios, MISSING if any one is missing (Mata's max()
// skips missing elements; see test_inference.do ti_worst).
real scalar rs_worst(real rowvector r)
{
    if (missing(r)) {
        return(.)
    }
    return(max(r))
}

real scalar rs_checks(real matrix YE, real matrix YL,
                      string colvector RFC, string colvector RFQ, real colvector RFV)
{
    struct dwlsmv_stage1 scalar stE4, stE6, stL, st
    struct dwlsmv_fit    scalar fit, ctl
    string colvector FAIL
    string rowvector cells
    string scalar cn
    real rowvector tr
    real scalar c, N, npar, df, lT, lT3, rq, rb, r, rc, t3P4, t3P5, worst

    FAIL = J(0, 1, "")
    stE4 = dwls_sample_stats(YE[., 1..4], J(4, 1, 3))
    stE6 = dwls_sample_stats(YE, J(6, 1, 3))
    stL  = dwls_sample_stats(YL, J(6, 1, 3))
    cells = ("P2", "P3", "P4", "P5", "P6", "P7a", "P8")
    t3P4 = .
    t3P5 = .

    for (c = 1; c <= cols(cells); c++) {
        cn = cells[c]
        if (cn == "P2" | cn == "P3") {
            st = stE4
        }
        else if (cn == "P4" | cn == "P5" | cn == "P6") {
            st = stL
        }
        else {
            st = stE6
        }
        N    = rs_get(RFC, RFQ, RFV, cn, "N")
        npar = rs_get(RFC, RFQ, RFV, cn, "npar")
        df   = rs_get(RFC, RFQ, RFV, cn, "df")
        lT   = rs_get(RFC, RFQ, RFV, cn, "T")
        lT3  = rs_get(RFC, RFQ, RFV, cn, "T3")
        if (missing((N, npar, df, lT))) {
            FAIL = FAIL \ (cn + ": lavaan_rescov_fit.csv is missing N, npar, df or T")
            continue
        }
        if (df > 0) {
            if (missing((lT3, rs_get(RFC, RFQ, RFV, cn, "trM"),
                         rs_get(RFC, RFQ, RFV, cn, "trM2"),
                         rs_get(RFC, RFQ, RFV, cn, "a"),
                         rs_get(RFC, RFQ, RFV, cn, "b")))) {
                FAIL = FAIL \ (cn + ": lavaan_rescov_fit.csv is missing trM, trM2, a, b or T3")
                continue
            }
        }

        // ---- 1. converged ---------------------------------------------------
        fit = rs_infer(st, rs_canon(cn, 1))
        if (fit.converged != 1) {
            FAIL = FAIL \ (cn + ": dwls_fit() did not converge; nothing below is meaningful")
            continue
        }

        // ---- 2. N and npar --------------------------------------------------
        printf("{txt}  2. %-4s N %g vs %g ; npar %g vs %g\n",
               cn, fit.stage1[1].N, N, fit.par.npar, npar)
        if (fit.stage1[1].N != N) {
            FAIL = FAIL \ (cn + ": N is not lavaan's")
        }
        if (fit.par.npar != npar) {
            FAIL = FAIL \ (cn + ": npar " + strofreal(fit.par.npar) + " is not lavaan's " + strofreal(npar))
        }

        // ---- 3. df, exactly -------------------------------------------------
        printf("{txt}  3. %-4s T3_df %g vs lavaan df %g\n", cn, fit.T3_df, df)
        if (fit.T3_df != df) {
            FAIL = FAIL \ (cn + ": T3_df " + strofreal(fit.T3_df) + " is not lavaan's df " + strofreal(df))
        }

        if (df > 0) {
            // ---- 4. the test-statistic tier ---------------------------------
            tr = dwlsmv_traces(fit.Delta, fit.stage1[1].Gamma)
            rq = rs_worst((dwlsmv_gapratio(tr[1], rs_get(RFC, RFQ, RFV, cn, "trM"),  0, 1e-5),
                           dwlsmv_gapratio(tr[2], rs_get(RFC, RFQ, RFV, cn, "trM2"), 0, 1e-5),
                           dwlsmv_gapratio(fit.shift_a, rs_get(RFC, RFQ, RFV, cn, "a"), 0, 1e-5)))
            rb = dwlsmv_gapratio(fit.shift_b, rs_get(RFC, RFQ, RFV, cn, "b"), 1e-6, 0)
            r  = dwlsmv_gapratio(fit.T3, lT3, 1e-6, 1e-5)
            worst = rs_worst((rq, rb, r))
            printf("{txt}  4. %-4s traces/a ratio %8.2e ; b %8.2e ; T3 %8.2e (ours %16.12f, lavaan %16.12f) ; worst %8.2e\n",
                   cn, rq, rb, r, fit.T3, lT3, worst)
            if (!(rq <= 1) | !(rb <= 1) | !(r <= 1)) {
                FAIL = FAIL \ (cn + ": outside the test-statistic tier: traces/a " + strofreal(rq) +
                               ", b " + strofreal(rb) + ", T3 " + strofreal(r))
            }
            if (cn == "P4") {
                t3P4 = fit.T3
            }
            if (cn == "P5") {
                t3P5 = fit.T3
            }

            // ---- 7. power control: the same cell without its rescov lines ---
            ctl = rs_infer(st, rs_canon(cn, 0))
            if (ctl.converged != 1) {
                FAIL = FAIL \ (cn + " control: the fit without rescov did not converge")
            }
            else {
                rc = dwlsmv_gapratio(ctl.T3, lT3, 1e-6, 1e-5)
                printf("{txt}  7. %-4s control without rescov: T3_df %g (lavaan %g), T3 %16.12f, T3 ratio %8.2e\n",
                       cn, ctl.T3_df, df, ctl.T3, rc)
                // The T3 tier alone must reject the control. A missing ratio is a
                // failure of the CONTROL, not a rejection (. > 1 is true in Mata).
                if (missing(rc) | !(rc > 1)) {
                    FAIL = FAIL \ (cn + " control: T3 without the rescov is missing or within the tier -- the T3 comparison has no power")
                }
                if (ctl.T3_df != df + cols(rs_res(cn))) {
                    FAIL = FAIL \ (cn + " control: T3_df is not lavaan's df plus the number of rescovs dropped")
                }
            }
        }
        else {
            // ---- 5. df = 0 (P3) ---------------------------------------------
            r = dwlsmv_gapratio(fit.T_raw, lT, 1e-6, 0)
            printf("{txt}  5. %-4s df 0: T3_df %g, T3 %g, T_raw %g, shift_a %g, shift_b %g ; T_raw vs lavaan T %g: ratio %8.2e (1e-6 abs)\n",
                   cn, fit.T3_df, fit.T3, fit.T_raw, fit.shift_a, fit.shift_b, lT, r)
            if (fit.T3_df != 0 | missing(fit.T3) | fit.T3 != fit.T_raw |
                !missing(fit.shift_a) | !missing(fit.shift_b)) {
                FAIL = FAIL \ (cn + ": with df = 0, T3 is not T_raw, or T3_df is not 0, or a/b are not missing")
            }
            if (!(r <= 1)) {
                FAIL = FAIL \ (cn + ": T_raw is outside 1e-6 absolute of lavaan's T")
            }
        }
    }

    // ---- 6. P4 against P5, diagnostic only -------------------------------------
    printf("{txt}  6. P4 vs P5 (same model, two metrics): T3 %16.12f, %16.12f, |difference| %8.2e (diagnostic, not asserted)\n",
           t3P4, t3P5, abs(t3P4 - t3P5))

    printf("{txt}test_inference_rescov: %f failure(s)\n", rows(FAIL))
    for (c = 1; c <= rows(FAIL); c++) {
        printf("{err}    FAIL: %s\n", FAIL[c])
    }
    return(rows(FAIL))
}

end

mata: st_local("nfail", strofreal(rs_checks(YE, YL, RFC, RFQ, RFV)))

if `nfail' {
    display as error _n "test_inference_rescov: `nfail' failure(s)"
    exit 9
}

display as result "test_inference_rescov: P2 P3 P4 P5 P6 P7a P8 verified -- converged, N, npar, df exact, Tr(M)/Tr(M^2)/a/b/T3 at the spec 7.2 test-statistic tier, df 0 case, rescov-removed controls detected"
exit 0
