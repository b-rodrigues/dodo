*! dwlsmv -- Module 11: an equality constraint on an efa() block's parameters
*! (release C, unit C5, 2026-12-07)
*!
*! Executed under StataMP 18 on 2026-12-07: tests/unit/test_esem_canon.do.
*!
*!     void dwlsmv_tr_efatie(string scalar efalist)
*!
*! Called by _dwlsmv_translate.ado right after sem's first pass when efa() is
*! given, before dwlsmv_translate() refuses every tie with its general message.
*! Reads e(b)'s stripe and e(Cns). A constraint row with more than one nonzero
*! coefficient ties parameters; if one of them involves a block factor (a
*! loading on it, a path from or into it, its variance, a covariance with it)
*! the model is refused at rc 198 with Gate C B2's text for pattern (h) (owner,
*! 2026-12-04), naming the first such parameter in stripe order. A tie among
*! outside parameters only is left to the general refusal.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

void dwlsmv_tr_efatie(string scalar efalist)
{
    string matrix st
    string rowvector efa, ind
    string scalar eq, co, t, a, z, nm
    real matrix C
    real scalar r, j, nz

    efa = tokens(efalist)
    ind = tokens(st_global("e(oyvars)"))
    st  = st_matrixcolstripe("e(b)")
    C   = st_matrix("e(Cns)")
    for (r = 1; r <= rows(C); r++) {
        nz = 0
        for (j = 1; j < cols(C); j++) {
            nz = nz + (C[r, j] != 0)
        }
        if (nz < 2) {
            continue
        }
        for (j = 1; j < cols(C); j++) {
            if (C[r, j] == 0) {
                continue
            }
            eq = st[j, 1]
            co = st[j, 2]
            nm = ""
            if (eq != "/") {
                if (anyof(efa, co) | anyof(efa, eq)) {
                    if (anyof(ind, eq)) {
                        nm = "the loading of " + eq + " on " + co
                    }
                    else {
                        nm = "the path " + eq + " <- " + co
                    }
                }
            }
            else if (substr(co, 1, 4) == "var(") {
                t = subinstr(substr(co, 5, strlen(co) - 5), "e.", "")
                if (anyof(efa, t)) {
                    nm = "the variance of " + t
                }
            }
            else if (substr(co, 1, 4) == "cov(") {
                t = substr(co, 5, strlen(co) - 5)
                a = subinstr(substr(t, 1, strpos(t, ",") - 1), "e.", "")
                z = subinstr(substr(t, strpos(t, ",") + 1, .), "e.", "")
                if (anyof(efa, a)) {
                    nm = "the covariance of " + a + " and " + z
                }
                else if (anyof(efa, z)) {
                    nm = "the covariance of " + z + " and " + a
                }
            }
            if (nm != "") {
                errprintf("efa(): %s is constrained. The rotation sets the block's parameters, so a path, " +
                          "covariance or loading involving the block can be free or fixed at 0, never " +
                          "constrained or fixed elsewhere. No model was fitted.\n", nm)
                exit(198)
            }
        }
    }
}

end
