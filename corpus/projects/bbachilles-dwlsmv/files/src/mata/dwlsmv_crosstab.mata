*! dwlsmv -- observed contingency table for a pair (Module 2)
*!
*! Executed under StataMP 18 on 2026-09-19, on all six case_D pairs and on a
*! hand-built table in tests/unit/test_loading.do.
*!
*! Returns K1 x K2 counts, row r holding category r-1 of the first variable.
*! The declared K1, K2 govern the shape, exactly as the index map is keyed on
*! declared C and does not shrink for an unobserved category (spec 4.2). A
*! table that resized itself would make this pair's cell grid disagree with
*! every other object built from the same K.
*!
*! An empty CELL is fine and is not an error: it contributes nothing to the
*! log-likelihood, and the model probability of that cell is still positive.
*! An empty CATEGORY is a different thing entirely -- that is the Section 4.5.6
*! degeneracy, and dwlsmv_thresholds() has already refused it upstream, since
*! a variable with an empty category has no finite threshold to pass in here.
*!
*! Validation is delegated to dwlsmv_catcounts() rather than repeated. Running
*! it on each column costs one extra pass and means the coding rules -- integer,
*! in 0..K-1, no missings -- are defined in exactly one place.
*!
*! Two internal helpers live here with it (spec 5.1, internal functions):
*!
*! dwlsmv_crosstab_unchecked() is the count without the validation. Its caller
*! guarantees the coding rules already hold; an out-of-range code there is a
*! subscript abort, not a message. Only dwlsmv_crosstab() calls it.
*!
*! dwlsmv_pairtabs() builds every pair's RAW table once, for Stage 1, as
*! blocks of one cross() of a 0/1 indicator matrix (exact; see the function).
*! Stage 1 validates each variable before any pair (dwlsmv_thresholds(),
*! dwlsmv_psi_tau_stack()), so counting each pair again with validation, once
*! for the polychoric and once for the centring diagnostic, was repeated work
*! with no refusal of its own to give. (The binary pairs are still counted
*! once more, validated, by dwlsmv_emptycell_pairs()'s empty-cell screen.) The
*! tables are raw: the one-empty-cell repair is a local copy taken by the
*! caller, never written back here.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

real matrix dwlsmv_crosstab_unchecked(real colvector yi, real colvector yj,
                                      real scalar K1, real scalar K2)
{
    real matrix n
    real scalar N, i

    N = rows(yi)
    n = J(K1, K2, 0)
    for (i = 1; i <= N; i++) {
        n[yi[i] + 1, yj[i] + 1] = n[yi[i] + 1, yj[i] + 1] + 1
    }

    return(n)
}

real matrix dwlsmv_crosstab(real colvector yi, real colvector yj,
                            real scalar K1, real scalar K2)
{
    if (rows(yi) != rows(yj)) {
        _error("dwlsmv_crosstab: the two variables have different lengths")
    }

    // Validates coding and aborts on anything out of range or missing.
    (void) dwlsmv_catcounts(yi, K1)
    (void) dwlsmv_catcounts(yj, K2)

    return(dwlsmv_crosstab_unchecked(yi, yj, K1, K2))
}

// P x 1 pointers to each pair's raw K_i x K_j table, in the map's pair order.
// Y must already be validated against map.K (see the header).
//
// Vectorised: Dm is the N x sum(K) 0/1 indicator matrix, one column per
// (variable, category), and every pair table is a block of cross(Dm, Dm).
// Plain cross() is exact HERE, unlike for Gamma: every product is 0 or 1 and
// every sum is an integer count no larger than N < 2^53, so any reduction
// order, any processor count and any BLAS give the same bits
// (E-123, 2026-12-01). Dm needs N x sum(K) doubles and is freed on
// return, before Gamma's N x D influence matrix exists; sum(K) <= D for p >= 3.
// NO MISSING-VALUE HANDLING, BY DESIGN. Stage 1 refuses missing values per
// variable (dwlsmv_catcounts(), before any pair) and requires listwise
// deletion first: zero indicator rows on missing would be pairwise deletion,
// a different N for every pair. A code outside 0..K-1, or a missing, matches
// no column; rather than let that pass as a short table, every table must sum
// to rows(Y), or this aborts (rc 3498). On Stage 1's path it never fires.
pointer(real matrix) colvector dwlsmv_pairtabs(real matrix Y,
                                              struct dwlsmv_statmap scalar map)
{
    pointer(real matrix) colvector tabs
    real matrix Dm, Cn
    real colvector off
    real scalar j, c, k, pos, vi, vj

    if (cols(Y) != map.p) {
        _error("dwlsmv_pairtabs: Y and the map disagree on the number of variables")
    }

    // off[j]: columns of Dm before variable j's categories.
    off = J(map.p, 1, 0)
    for (j = 2; j <= map.p; j++) {
        off[j] = off[j - 1] + map.K[j - 1]
    }

    Dm = J(rows(Y), off[map.p] + map.K[map.p], 0)
    for (j = 1; j <= map.p; j++) {
        for (c = 0; c < map.K[j]; c++) {
            Dm[., off[j] + c + 1] = (Y[., j] :== c)
        }
    }
    Cn = cross(Dm, Dm)

    tabs = J(map.P, 1, NULL)
    for (k = 1; k <= map.P; k++) {
        pos     = map.T + k
        vi      = map.var_i[pos]
        vj      = map.var_j[pos]
        tabs[k] = &(Cn[|off[vi] + 1, off[vj] + 1 \
                        off[vi] + map.K[vi], off[vj] + map.K[vj]|])
        if (sum(*tabs[k]) != rows(Y)) {
            errprintf("dwlsmv_pairtabs: pair %s counts %s of %s rows. Y must be validated\n",
                      strofreal(k), strofreal(sum(*tabs[k])), strofreal(rows(Y)))
            errprintf("  (codes 0..K-1, no missing values) before its tables are built.\n")
            _error("dwlsmv_pairtabs: a pair table does not sum to N; Y is not validated")
        }
    }

    return(tabs)
}

end
