*! dwlsmv -- Module 11: D2's injection with an efa() block (release C, unit C5)
*!
*! Executed under StataMP 18 on 2026-12-07: tests/unit/test_esem_canon.do.
*!
*!     string scalar dwlsmv_inject_efa(string colvector P, string scalar efalist,
*!                                     real scalar uv)
*!
*! Called by _dwlsmv_translate.ado on the forcenoanchor pass's canonical text P
*! when efa() is given. Gate C B3 (owner, 2026-12-04): the block is at unit
*! variance whatever metric() says; metric() applies to outside factors only.
*!
*! A block factor gets var(F@1) (var(e.F@1) if sem reads it as endogenous; a
*! path into the block is then refused by dwlsmv_m11_efa_canon) unless the
*! user fixed its variance: a 'metric unitvariance F' line or a fixed 'psi F F'
*! line (a non-unit value is D3's refusal on the final pass). Unlike
*! dwlsmv_inject, a fixed loading does not count as the user's scale here: a
*! loading fixed at 0 is part of an item's block row (ES2), and a loading fixed
*! at 1 is a marker on a block factor, which dwlsmv_m11_efa_canon refuses by
*! name once the variance is fixed beside it.
*! An outside factor gets what dwlsmv_inject gives it under metric(unitvariance)
*! (uv = 1). Under metric(marker) (uv = 0) sem's own anchor on the final pass is
*! the marker, except for a factor with no observed indicator and a path out
*! of it, which gets var(G@1) as under release B's B3.2, so that dwlsmv.ado's
*! second-order refusal with efa() is reached (test_translate_second_order 4h).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

string scalar dwlsmv_inject_efa(string colvector P, string scalar efalist, real scalar uv)
{
    string rowvector fac, efa, endo, t, all, sofac
    string scalar inj, nm
    real scalar i, k, norm

    fac  = tokens(substr(P[1], 8, .))
    efa  = tokens(efalist)
    endo = tokens(st_global("e(lyvars)"))
    inj  = ""
    for (k = 1; k <= cols(fac); k++) {
        if (!anyof(efa, fac[k])) {
            continue
        }
        norm = 0
        for (i = 3; i <= rows(P); i++) {
            // nested, not &: a metric line has three tokens
            t = tokens(P[i])
            if (t[1] == "metric") {
                if (t[2] == "unitvariance" & t[3] == fac[k]) {
                    norm = 1
                }
            }
            else if (t[1] == "psi") {
                if (t[2] == fac[k] & t[3] == fac[k] & t[4] == "fixed") {
                    norm = 1
                }
            }
        }
        if (!norm) {
            inj = inj + (anyof(endo, fac[k]) ? " var(e." : " var(") + fac[k] + "@1)"
        }
    }
    // the outside factors' share of D2's injection: every one under unit variance;
    // under marker only a factor with no observed indicator and a path out of it
    // (release B, B3.2), so that dwlsmv.ado's own second-order refusal is what
    // the user sees with efa(), not the translation's refusal of the path sem
    // would otherwise anchor at 1
    sofac = dwlsmv_tr_sofac(P)
    all   = tokens(dwlsmv_inject(P))
    for (k = 1; k <= cols(all); k++) {
        nm = subinstr(subinstr(subinstr(all[k], "var(e.", ""), "var(", ""), "@1)", "")
        if (!anyof(efa, nm) & (uv | anyof(sofac, nm))) {
            inj = inj + " " + all[k]
        }
    }
    return(strtrim(inj))
}

end
