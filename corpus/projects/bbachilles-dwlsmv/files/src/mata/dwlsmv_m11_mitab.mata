*! dwlsmv -- Module 11: the modification-index table (dwlsmv_m11_mitab)
*!
*! Executed under StataMP 18 on 2026-12-02 through the command: tests/unit/test_mi_post.do. Not run on 16.1.
*!
*!     void dwlsmv_m11_mitab(real scalar minchi, real scalar ls)
*!
*! Prints e(MI) (spec Module 12, Modification indices, Display): one section per class, rows with
*! RS >= minchi by RS descending, ties in e(MI) order; columns RS, p, EPC, sEPC. minchi missing
*! means the default, invchi2tail(1, .05). From e(MI), e(df_T3), e(Nresid) and nothing else, so a replay
*! shows what the fit showed; they and r() are not touched. A row whose RS is missing is never shown,
*! whatever minchi; the lines under the table count or name those rows, each only when it applies.
*! With df = 0 one line replaces the table.
*!
*! A pair with one empty cell or kept at the bound is an off-diagonal missing of e(Nresid), which
*! dwlsmv_resid() leaves missing for no other reason; a fit with a covariate posts no e(Nresid) and has
*! no such pair. Whenever there is one (df > 0), a line says that the other indices also use it, under
*! the names of the pairs (owner, 2026-12-02, step 6: also where the table has no .b row).
*!
*! Row labels: "y4 <- F1" and "F2 <- F1" for a loading and a path; the name without its "/" for a
*! covariance. Requires dwlsmv_ct_cut and dwlsmv_ct_f (dwlsmv_m11_ctab.mata).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

void dwlsmv_m11_mitab(real scalar minchi, real scalar ls)
{
    real matrix M, K, Z
    real colvector sel, o
    real rowvector cls
    real scalar lo, df, n, k, j, c, w, nl, longest, nr, nd, nb, nshow, i
    string matrix stp, zs
    string colvector lab, pairs, rest
    string rowvector head
    string scalar pad, line, rule

    M   = st_matrix("e(MI)")
    stp = st_matrixrowstripe("e(MI)")
    df  = st_numscalar("e(df_T3)")
    n   = rows(M)
    lo  = (minchi < . ? minchi : invchi2tail(1, .05))

    if (df == 0) {
        printf("\n{txt}Modification indices: none, because with df = 0 no parameter can be added.\n")
        return
    }
    printf("\n{txt}Modification indices (robust score test of one added parameter at a time)\n")

    lab = J(n, 1, "")
    for (k = 1; k <= n; k++) {
        lab[k] = (stp[k, 1] == "/" ? stp[k, 2] : stp[k, 1] + " <- " + stp[k, 2])
    }

    nshow = sum((M[., 4] :>= lo) :& (M[., 4] :< .))
    if (nshow == 0) {
        printf("{txt}No index is at least %s (%g candidates).\n", strtrim(sprintf("%12.4g", lo)), n)
    }
    else {
        longest = 0
        for (k = 1; k <= n; k++) {
            if (M[k, 4] >= lo & M[k, 4] < .) {
                longest = max((longest, strlen(lab[k]) + 2))
            }
        }
        w    = min((max((24, longest + 2)), max((ls - 44, 24))))
        nl   = w - 1
        pad  = "%-" + strofreal(nl) + "s"
        rule = "{txt}{hline " + strofreal(w) + "}{c +}{hline 43}\n"
        printf("{txt}" + pad + " {c |}%11s%10s%11s%11s\n", "", "RS", "p", "EPC", "sEPC")

        cls  = (1, 3, 2, 10)
        head = ("Loadings", "Paths", "Factor covariances", "Residual covariances")
        for (c = 1; c <= 4; c++) {
            sel = selectindex((M[., 1] :== cls[c]) :& (M[., 4] :>= lo) :& (M[., 4] :< .))
            if (length(sel) == 0) {
                continue
            }
            printf(rule)
            printf("{txt}" + pad + " {c |}\n", head[c])
            // descending RS; the row number makes the order total
            K = M[sel, 4], sel
            o = order(K, (-1, 2))
            for (j = 1; j <= rows(o); j++) {
                k    = sel[o[j]]
                line = dwlsmv_ct_f(M[k, 4], 11, 3) + dwlsmv_ct_f(M[k, 5], 10, 4) +
                       dwlsmv_ct_f(M[k, 6], 11, 4) + dwlsmv_ct_f((M[k, 7] < . ? M[k, 7] : .), 11, 4)
                printf("{txt}" + pad + " {c |}{res}%s\n", dwlsmv_ct_cut("  " + lab[k], nl), line)
            }
        }
        printf("{txt}{hline " + strofreal(w + 44) + "}\n")
        printf("{txt}Shown: RS at least %s, %g of %g candidates; see option minchi2().\n",
               strtrim(sprintf("%12.4g", lo)), nshow, n)
    }

    // ---- under the table -----------------------------------------------------
    nr = sum(M[., 4] :== .r)
    nd = sum(M[., 4] :== .d)
    nb = sum(M[., 4] :== .b)
    if (nr > 0) {
        printf("{txt}Not identified if added to this model, so no index: %g of %g candidates.\n", nr, n)
    }
    if (nd > 0) {
        printf("{txt}No usable denominator, so no RS: %g of %g candidates.\n", nd, n)
    }
    if (nb > 0) {
        printf("{txt}No RS for the residual covariance of a pair with one empty cell or a pair\n")
        printf("{txt}kept at the bound:\n")
        pairs = select(lab, M[., 4] :== .b)
        for (i = 1; i <= rows(pairs); i++) {
            printf("{txt}    %s\n", pairs[i])
        }
    }
    // pairs of the same kind without a .b row: their residual covariance is free, fixed, or .r or .d
    Z    = st_matrix("e(Nresid)")
    zs   = st_matrixrowstripe("e(Nresid)")
    rest = J(0, 1, "")
    for (i = 1; i <= rows(Z); i++) {
        for (j = i + 1; j <= cols(Z); j++) {
            if (Z[i, j] >= .) {
                // e(MI) has the later indicator in row
                if (sum((M[., 1] :== 10) :& (M[., 2] :== j) :& (M[., 3] :== i) :& (M[., 4] :== .b)) == 0) {
                    rest = rest \ ("cov(e." + zs[i, 2] + ",e." + zs[j, 2] + ")")
                }
            }
        }
    }
    if (rows(rest) > 0) {
        printf("{txt}A pair with one empty cell or kept at the bound, with no index of its own:\n")
        for (i = 1; i <= rows(rest); i++) {
            printf("{txt}    %s\n", rest[i])
        }
    }
    if (nb + rows(rest) > 0) {
        printf("{txt}The other indices also use such a pair's correlation and its entries of Gamma.\n")
    }
    if (df == 1) {
        if (missing(M[., 4]) < n) {
            printf("{txt}With df = 1 every index equals the test statistic T3.\n")
        }
    }
}

end
