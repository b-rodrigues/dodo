*! Executed under StataMP 18 on 2026-12-01 and it passes, first run (drafted by
*! a read-only agent, reviewed and run by the main session).
*!
*! dwlsmv_pairtabs() (src/mata/dwlsmv_crosstab.mata): every pair's raw table
*! as a block of cross(D, D), D the N x sum(K) 0/1 indicator matrix, equals
*! the scalar count dwlsmv_crosstab() exactly, and the consumers of a counted
*! table keep their guards.
*!
*!   1. Mixed K = (2, 3, 5, 4, 2), p = 5, P = 10, N = 2000, rseed data with
*!      every category of every variable verified present. For every pair
*!      k: *tabs[k] equals dwlsmv_crosstab(Y[.,vi], Y[.,vj], K[vi], K[vj])
*!      element for element (exact, no tolerance), is K[vi] x K[vj] (rows
*!      are var_i's categories), and sums to rows(Y). Also P pointers.
*!   2. The same at N = 200000, p = 20, K alternating 5 and 3, so that
*!      cross() takes its threaded BLAS path. All 190 tables are checked
*!      for shape and total; the exact comparison with the scalar count is
*!      made on a fixed subset of 20 pairs spread across the map, the first
*!      and the last included (pair k = round(1 + (0..19) * 189 / 19)),
*!      because the scalar loop over all 190 pairs at this N is slow.
*!   3. dwls_polychoric(yi, yj, tau_i, tau_j) equals dwlsmv_polychoric_tab()
*!      on dwlsmv_crosstab() of the same data, field by field and exactly
*!      (i, j, rho, u, I_rr, I_ra, I_rb, status, converged, iterations), on
*!      two pairs of check 1's data whose K differ (variables 2,3 and 4,1).
*!   4. Error paths, each at rc 3498 exactly: (a) polychoric_tab with a table
*!      whose rows disagree with rows(tau_i)+1; (b) its columns; (c)
*!      dwlsmv_psibar() with tabs one pointer short (a positive control with
*!      the full tabs must pass, rc 0); (d) dwlsmv_pairtabs() with
*!      cols(Y) != map.p; (e) dwlsmv_pairtabs() on an unvalidated Y with an
*!      out-of-range code and (f) with a missing value: no table may pass short
*!      (pairwise N); every table must sum to rows(Y) or the build aborts.
*!
*! A comparison of a table with itself cannot fail, so check 1 and 2's
*! comparator is the independent scalar count, not a second pairtabs call.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

foreach f in src/mata/dwlsmv_types.mata             ///
             src/mata/dwlsmv_statmap_build.mata     ///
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
             src/mata/dwlsmv_emptycell1.mata      ///
             src/mata/dwlsmv_emptycell_repair.mata ///
             src/mata/dwlsmv_emptycell_pairs.mata ///
             src/mata/dwls_sample_stats.mata {
    capture noisily do "`f'"
    if _rc {
        display as error "test_pairtabs: `f' failed to load"
        exit 9
    }
}

mata:

// 1 if a and b have the same shape and every element is identical (missing
// equals missing), else 0. Exact: no tolerance.
real scalar dwlsmv_t_pt_same(real matrix a, real matrix b)
{
    if (rows(a) != rows(b) | cols(a) != cols(b)) {
        return(0)
    }
    return(!any(a :!= b))
}

// Simulated Y, N x rows(K), column j uniform on 0..K[j]-1. Whether every
// category occurs is checked separately, by dwlsmv_t_pt_absent().
real matrix dwlsmv_t_pt_sim(real scalar N, real colvector K)
{
    return(floor(runiform(N, rows(K)) :* K'))
}

real scalar dwlsmv_t_pt_absent(real matrix Y, real colvector K)
{
    real scalar j, c, nabs

    nabs = 0
    for (j = 1; j <= rows(K); j++) {
        for (c = 0; c < K[j]; c++) {
            if (!any(Y[., j] :== c)) {
                nabs = nabs + 1
            }
        }
    }
    return(nabs)
}

// Shape and total for every pair; exact scalar-count comparison for the pairs
// in ks. Returns failures as a string column.
string colvector dwlsmv_t_pt_tabs(real matrix Y, real colvector K,
                                  real colvector ks, string scalar tag)
{
    struct dwlsmv_statmap scalar map
    pointer(real matrix) colvector tabs
    string colvector F
    real matrix ref
    real scalar k, i, pos, vi, vj, isin

    F   = J(0, 1, "")
    map = dwlsmv_statmap_build(K)
    tabs = dwlsmv_pairtabs(Y, map)
    if (rows(tabs) != map.P | cols(tabs) != 1) {
        F = F \ (tag + ": pairtabs did not return P x 1 pointers")
        return(F)
    }
    for (k = 1; k <= map.P; k++) {
        pos = map.T + k
        vi  = map.var_i[pos]
        vj  = map.var_j[pos]
        if (rows(*tabs[k]) != K[vi] | cols(*tabs[k]) != K[vj]) {
            F = F \ (tag + ": pair " + strofreal(k) + " has shape " +
                     strofreal(rows(*tabs[k])) + "x" + strofreal(cols(*tabs[k])) +
                     ", not " + strofreal(K[vi]) + "x" + strofreal(K[vj]))
            continue
        }
        if (sum(*tabs[k]) != rows(Y)) {
            F = F \ (tag + ": pair " + strofreal(k) + " sums to " +
                     strofreal(sum(*tabs[k])) + ", not " + strofreal(rows(Y)))
        }
        isin = 0
        for (i = 1; i <= rows(ks); i++) {
            if (ks[i] == k) {
                isin = 1
            }
        }
        if (isin) {
            ref = dwlsmv_crosstab(Y[., vi], Y[., vj], K[vi], K[vj])
            if (!dwlsmv_t_pt_same(*tabs[k], ref)) {
                F = F \ (tag + ": pair " + strofreal(k) + " (" + map.label[pos] +
                         ") differs from the scalar count")
            }
        }
    }
    return(F)
}

// Field-by-field equality of two pair fits; returns failure strings.
string colvector dwlsmv_t_pt_pf(struct dwlsmv_pairfit scalar a,
                                struct dwlsmv_pairfit scalar b, string scalar tag)
{
    string colvector F

    F = J(0, 1, "")
    if (a.i != b.i)             F = F \ (tag + ": i differs")
    if (a.j != b.j)             F = F \ (tag + ": j differs")
    if (a.rho != b.rho)         F = F \ (tag + ": rho differs")
    if (!dwlsmv_t_pt_same(a.u, b.u))       F = F \ (tag + ": u differs")
    if (a.I_rr != b.I_rr)       F = F \ (tag + ": I_rr differs")
    if (!dwlsmv_t_pt_same(a.I_ra, b.I_ra)) F = F \ (tag + ": I_ra differs")
    if (!dwlsmv_t_pt_same(a.I_rb, b.I_rb)) F = F \ (tag + ": I_rb differs")
    if (a.status != b.status)   F = F \ (tag + ": status differs")
    if (a.converged != b.converged) F = F \ (tag + ": converged differs")
    if (a.iterations != b.iterations) F = F \ (tag + ": iterations differs")
    return(F)
}

string colvector dwlsmv_t_pt_poly(real matrix Y, real colvector K,
                                  real scalar vi, real scalar vj)
{
    struct dwlsmv_pairfit scalar a, b
    real colvector ti, tj
    string scalar tag

    tag = "3: pair " + strofreal(vi) + "," + strofreal(vj)
    ti  = dwlsmv_thresholds(Y[., vi], K[vi])
    tj  = dwlsmv_thresholds(Y[., vj], K[vj])
    a   = dwls_polychoric(Y[., vi], Y[., vj], ti, tj)
    b   = dwlsmv_polychoric_tab(dwlsmv_crosstab(Y[., vi], Y[., vj], K[vi], K[vj]),
                                ti, tj)
    return(dwlsmv_t_pt_pf(a, b, tag))
}

real scalar dwlsmv_t_pt_main()
{
    real matrix Y1, Y2
    real colvector K1, K2, ks
    string colvector FAIL
    real scalar i, j, p2

    FAIL = J(0, 1, "")
    rseed(20261201)

    // ---- 1: mixed K, small N, every pair exact --------------------------
    K1 = (2 \ 3 \ 5 \ 4 \ 2)
    Y1 = dwlsmv_t_pt_sim(2000, K1)
    if (dwlsmv_t_pt_absent(Y1, K1)) {
        FAIL = FAIL \ "1: the simulated data lack a category; the check is void"
    }
    FAIL = FAIL \ dwlsmv_t_pt_tabs(Y1, K1, (1::10), "1")

    // ---- 2: large shape, threaded BLAS ---------------------------------
    p2 = 20
    K2 = J(p2, 1, 3)
    for (j = 1; j <= p2; j = j + 2) {
        K2[j] = 5
    }
    Y2 = dwlsmv_t_pt_sim(200000, K2)
    if (dwlsmv_t_pt_absent(Y2, K2)) {
        FAIL = FAIL \ "2: the simulated data lack a category; the check is void"
    }
    ks = round(1 :+ (0::19) :* (189 / 19))
    if (ks[1] != 1 | ks[20] != 190 | rows(uniqrows(ks)) != 20) {
        FAIL = FAIL \ "2: the pair subset is not 20 distinct pairs from 1 to 190"
    }
    FAIL = FAIL \ dwlsmv_t_pt_tabs(Y2, K2, ks, "2")
    Y2 = J(0, 0, .)

    // ---- 3: dwls_polychoric is the counted-table core ------------------
    FAIL = FAIL \ dwlsmv_t_pt_poly(Y1, K1, 2, 3)
    FAIL = FAIL \ dwlsmv_t_pt_poly(Y1, K1, 4, 1)

    // data for the Stata-level error-path calls of check 4
    st_matrix("PT_Y", Y1)
    st_matrix("PT_K", K1)

    // one line per failure: printf() takes a scalar
    for (i = 1; i <= rows(FAIL); i++) {
        printf("{err}%s\n", FAIL[i])
    }
    return(rows(FAIL))
}

// ---- 4: error-path helpers, called under capture ------------------------

// (a) rows of the table disagree with rows(tau_i) + 1
void dwlsmv_t_pt_err_a()
{
    struct dwlsmv_pairfit scalar f
    f = dwlsmv_polychoric_tab(J(4, 3, 5), (-0.5 \ 0.5), (-0.5 \ 0.5))
}

// (b) columns of the table disagree with rows(tau_j) + 1
void dwlsmv_t_pt_err_b()
{
    struct dwlsmv_pairfit scalar f
    f = dwlsmv_polychoric_tab(J(3, 4, 5), (-0.5 \ 0.5), (-0.5 \ 0.5))
}

// (c) psibar with tabs of length P (full = 1, a positive control) or P - 1
void dwlsmv_t_pt_err_c(real scalar full)
{
    struct dwlsmv_statmap scalar map
    struct dwlsmv_pairfit vector pairs
    struct dwlsmv_pairfit scalar f
    pointer(real matrix) colvector tabs
    real matrix Y, psi_tau
    real colvector K, bar, ti, tj
    real scalar k, pos, vi, vj

    Y       = st_matrix("PT_Y")
    K       = st_matrix("PT_K")
    map     = dwlsmv_statmap_build(K)
    psi_tau = dwlsmv_psi_tau_stack(Y, map)
    tabs    = dwlsmv_pairtabs(Y, map)
    pairs   = dwlsmv_pairfit(map.P, 1)
    for (k = 1; k <= map.P; k++) {
        pos = map.T + k
        vi  = map.var_i[pos]
        vj  = map.var_j[pos]
        ti  = dwlsmv_thresholds(Y[., vi], K[vi])
        tj  = dwlsmv_thresholds(Y[., vj], K[vj])
        f   = dwlsmv_polychoric_tab(*tabs[k], ti, tj)
        f.i = vi
        f.j = vj
        pairs[k] = f
    }
    if (full) {
        bar = dwlsmv_psibar(Y, map, pairs, psi_tau, tabs)
    }
    else {
        bar = dwlsmv_psibar(Y, map, pairs, psi_tau, tabs[|1 \ map.P - 1|])
    }
}

// (d) pairtabs with one column too few for the map
void dwlsmv_t_pt_err_d()
{
    struct dwlsmv_statmap scalar map
    pointer(real matrix) colvector tabs
    real matrix Y

    Y    = st_matrix("PT_Y")
    map  = dwlsmv_statmap_build(st_matrix("PT_K"))
    tabs = dwlsmv_pairtabs(Y[., (1..4)], map)
}

// (e) an out-of-range code, (f) a missing value, handed straight to pairtabs
// (Stage 1 refuses both earlier; this is the guard for any other caller).
void dwlsmv_t_pt_err_ef(real scalar miss)
{
    struct dwlsmv_statmap scalar map
    pointer(real matrix) colvector tabs
    real matrix Y

    Y    = st_matrix("PT_Y")
    map  = dwlsmv_statmap_build(st_matrix("PT_K"))
    if (miss) {
        Y[7, 3] = .
    }
    else {
        Y[7, 3] = 9
    }
    tabs = dwlsmv_pairtabs(Y, map)
}

end

mata: st_local("nfail", strofreal(dwlsmv_t_pt_main()))

local nerr 0

capture mata: dwlsmv_t_pt_err_c(1)
if _rc {
    display as error "test_pairtabs: psibar positive control (full tabs) gave rc " _rc ", not 0"
    local nerr = `nerr' + 1
}
capture mata: dwlsmv_t_pt_err_a()
if _rc != 3498 {
    display as error "test_pairtabs: 4a row mismatch gave rc " _rc ", not 3498"
    local nerr = `nerr' + 1
}
capture mata: dwlsmv_t_pt_err_b()
if _rc != 3498 {
    display as error "test_pairtabs: 4b column mismatch gave rc " _rc ", not 3498"
    local nerr = `nerr' + 1
}
capture mata: dwlsmv_t_pt_err_c(0)
if _rc != 3498 {
    display as error "test_pairtabs: 4c short tabs gave rc " _rc ", not 3498"
    local nerr = `nerr' + 1
}
capture mata: dwlsmv_t_pt_err_d()
if _rc != 3498 {
    display as error "test_pairtabs: 4d cols(Y) != map.p gave rc " _rc ", not 3498"
    local nerr = `nerr' + 1
}
foreach m in 0 1 {
    capture mata: dwlsmv_t_pt_err_ef(`m')
    if _rc != 3498 {
        display as error "test_pairtabs: 4e/4f unvalidated Y (missing = `m') gave rc " _rc ", not 3498"
        local nerr = `nerr' + 1
    }
}

if `nfail' | `nerr' {
    display as error _n "test_pairtabs: `nfail' value failure(s), `nerr' error-path failure(s)"
    exit 9
}

display as result "test_pairtabs: pairtabs equals the scalar count (K mixed, N = 2000 and 200000), polychoric wrapper equals its core, guards at rc 3498"
exit 0
