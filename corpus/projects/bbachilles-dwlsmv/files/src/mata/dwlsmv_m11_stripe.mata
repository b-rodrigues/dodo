*! dwlsmv -- Module 11: the D6 parameter names of a parameter table (dwlsmv_m11_stripe)
*!
*! Executed under StataMP 18 on 2026-12-02 through the command: tests/unit/test_mi_post.do. Not run on 16.1.
*!
*!     string matrix dwlsmv_m11_stripe(struct dwlsmv_parmap  scalar par,
*!                                     struct dwlsmv_statmap scalar map,
*!                                     string rowvector ind, string rowvector fac,
*!                                     real colvector endo, string scalar cvn)
*!
*! par.nall x 2, (equation, name), one row per table row (spec D6). Moved out of
*! dwlsmv_m11_fit() unchanged on 2026-12-02, so that e(b) and the rows of e(MI)
*! (dwlsmv_m11_mi(), on the candidate copy) take their names from one rule.
*!
*! endo (factors x 1) is the FITTED model's reading of which factors are endogenous, from
*! dwlsmv_m11_fit(). It is passed in and not derived here: the candidate copy holds paths at 0
*! that would make every factor endogenous. cvn is the covariate's name, "" without one.
*!
*! ind is e(indicators)' order and fac the canonical text's factor order, which are the
*! table's row and column numbers.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

string matrix dwlsmv_m11_stripe(struct dwlsmv_parmap  scalar par,
                                struct dwlsmv_statmap scalar map,
                                string rowvector ind, string rowvector fac,
                                real colvector endo, string scalar cvn)
{
    string matrix stp
    string scalar a, z
    real scalar i, t

    // stripe = (equation, name); the full name as colfullnames shows
    // it: y1:F1, F2:F1, /var(F1), /cov(F1,F2), /y1:cut1
    stp = J(par.nall, 2, "")
    t   = 0
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == 4) {
            t++
            stp[i, .] = ("/" + ind[map.var_i[t]], "cut" + strofreal(map.thr_k[t]))
        }
        else if (par.ptype[i] == 1) {
            stp[i, .] = (ind[par.row[i]], fac[par.col[i]])
        }
        else if (par.ptype[i] == 3) {
            stp[i, .] = (fac[par.row[i]], fac[par.col[i]])
        }
        else if (par.ptype[i] == 8) {
            stp[i, .] = (fac[par.row[i]], cvn)
        }
        else if (par.ptype[i] == 9) {
            stp[i, .] = (ind[par.row[i]], cvn)
        }
        else if (par.ptype[i] == 10) {
            // a residual covariance: row > col over 'ind', which is e(oyvars)'s
            // order, and sem names the earlier indicator first (D6, D9;
            // tools/probe_d9_rescov_stripe.do), so column first, as psi
            stp[i, .] = ("/", "cov(e." + ind[par.col[i]] + ",e." + ind[par.row[i]] + ")")
        }
        else {
            a = (endo[par.col[i]] ? "e." : "") + fac[par.col[i]]
            z = (endo[par.row[i]] ? "e." : "") + fac[par.row[i]]
            stp[i, .] = ("/", (par.row[i] == par.col[i] ? "var(" + z + ")" : "cov(" + a + "," + z + ")"))
        }
    }
    return(stp)
}

end
