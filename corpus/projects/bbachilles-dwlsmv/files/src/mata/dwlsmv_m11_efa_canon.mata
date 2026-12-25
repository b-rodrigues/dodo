*! dwlsmv -- Module 11: the echelon canonical text of an efa() block, alone or
*! inside a structural model (0.3.0, Unit 6; release C, unit C5, 2026-12-07)
*!
*! Executed under StataMP 18 on 2026-12-07 in its release C form: tests/unit/test_esem_canon.do,
*! test_efa_surface.do. The 0.3.0 form was
*! executed under StataMP 18 on 2026-10-29: tests/unit/test_efa_surface.do.
*!
*!     string scalar dwlsmv_m11_efa_canon(string scalar canon,
*!                                        string scalar efalist)
*!
*! canon is _dwlsmv_translate's text for the user's paths, lines separated by
*! ';' (block factors scaled by 'metric unitvariance', dwlsmv_inject_efa);
*! efalist is efa()'s namelist, the block E (m factors). Spec Module 12, ESEM,
*! *Release C, Gate B accepted class* and *Gate C conventions* (owner,
*! 2026-12-04): one exogenous block, with outside factors, outside items,
*! shared items and 'rescov's.
*!
*! Returns the echelon text dwls_identify() fits. Block items are the items with
*! a free loading on the block, in the ind line's order, shared items included
*! (derivation ES4.4(a): a shared anchor has the same block-row structure). The
*! k-th block factor (factor line's order) is fixed at 0 on the first k-1 block
*! items; every covariance between two block factors is fixed at 0, so the
*! block's Psi is I. Every other line is copied. Rows are fixed, never dropped,
*! so every name in sem's stripe is still built (D6).
*!
*! Refusals (Gate C B2's texts; dwlsmv.ado prints efamsg, then "No model was
*! fitted.", and exits 198), the first that applies, in this order:
*!   1  a name in efa() that is not a latent variable, or listed twice;
*!   2  a path into a block factor (the block as an outcome, deferred to 1.0.0);
*!   3  in line order: a block parameter fixed at a nonzero value -- a loading,
*!      a marker on a block factor, a path out of the block, a covariance with
*!      an outside factor -- or a block variance line (pattern (h)); a fixed
*!      covariance between two block factors (release A's text); a directive
*!      this function does not know;
*!   4  an item loading on some block factors only (g), items in ind order;
*!   5  per outside factor, in factor order: predicted by some block factors
*!      only (b); covarying with some only (d); both predicted by and covarying
*!      with the block (e). sem refuses (e) itself at rc 498 (probed 2026-12-07:
*!      cov(F1*G) and cov(F1*e.G) beside G <- F1 F2), so its text is reached only
*!      from a canonical text written by hand;
*!   6  a covariance between two block factors missing (sem frees them all by
*!      default, so a missing row is a user constraint);
*!   7  df < 0, df = p(p-1)/2 - (free lines of the echelon text): thresholds
*!      are saturated.
*! A fixed-0 line and an absent line are the same restriction (ES2: whole-row
*! zeros are closed); sem drops a fixed-0 path or covariance from its stripe.
*! Equalities never reach here: dwlsmv_tr_efatie refuses one that touches the
*! block, the translation every other.
*!
*! Also sets the local efaout: "1" when the model has a factor outside the
*! block or a 'rescov' line, "0" for a pure block (release A's model).
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

string scalar dwlsmv_m11_efa_canon(string scalar canon, string scalar efalist)
{
    string rowvector lines, w, fac, ind, efa, blk, bitems
    string scalar out, hmsg, g, other
    real matrix lam
    real rowvector isb, pb, cb
    real scalar i, j, k, f, y, p, m, df, nl, npsi, nfree, a, z, nb, outside, hasres

    st_local("efamsg", "")
    st_local("efaout", "0")
    lines = select(tokens(canon, ";"), tokens(canon, ";") :!= ";")
    nl    = cols(lines)
    fac   = tokens(substr(lines[1], 8, .))
    ind   = tokens(substr(lines[2], 5, .))
    efa   = tokens(efalist)
    p     = cols(ind)
    m     = cols(efa)
    hmsg  = " is constrained. The rotation sets the block's parameters, so a path, covariance" +
            " or loading involving the block can be free or fixed at 0, never constrained or fixed elsewhere."

    // 1  the names in efa()
    for (k = 1; k <= m; k++) {
        if (!anyof(fac, efa[k])) {
            st_local("efamsg", "efa(): " + efa[k] + " is not a latent variable of the model.")
            return("")
        }
        if (sum(efa :== efa[k]) > 1) {
            st_local("efamsg", "efa(): " + efa[k] + " is listed twice.")
            return("")
        }
    }
    // the block in the factor line's order (release A's column order)
    isb = J(1, cols(fac), 0)
    for (f = 1; f <= cols(fac); f++) {
        isb[f] = anyof(efa, fac[f])
    }
    blk = select(fac, isb)

    // 2  a path into a block factor, whatever its status
    for (i = 3; i <= nl; i++) {
        w = tokens(lines[i])
        if (w[1] == "beta") {
            if (anyof(blk, w[2])) {
                st_local("efamsg", "efa(): " + w[2] + " is predicted by " + w[3] +
                         ". A block factor cannot be predicted in this version.")
                return("")
            }
        }
    }

    // 3  line by line: pattern (h), a fixed block covariance, an unknown directive.
    //    lam[k, y] = 1: block factor k has a free loading on item y
    lam    = J(m, p, 0)
    npsi   = 0
    hasres = 0
    for (i = 3; i <= nl; i++) {
        w = tokens(lines[i])
        if (w[1] == "lambda") {
            if (anyof(blk, w[2])) {
                if (w[4] == "free") {
                    lam[selectindex(blk :== w[2]), selectindex(ind :== w[3])] = 1
                }
                else if (strtoreal(w[5]) != 0) {
                    st_local("efamsg", "efa(): the loading of " + w[3] + " on " + w[2] + hmsg)
                    return("")
                }
            }
        }
        else if (w[1] == "metric") {
            if (w[2] == "marker") {
                if (anyof(blk, w[3])) {
                    st_local("efamsg", "efa(): the loading of " + w[4] + " on " + w[3] + hmsg)
                    return("")
                }
            }
        }
        else if (w[1] == "beta") {
            // paths into the block are refused above, so w[2] is an outside factor
            if (anyof(blk, w[3]) & w[4] == "fixed") {
                if (strtoreal(w[5]) != 0) {
                    st_local("efamsg", "efa(): the path " + w[2] + " <- " + w[3] + hmsg)
                    return("")
                }
            }
        }
        else if (w[1] == "psi") {
            a = anyof(blk, w[2])
            z = anyof(blk, w[3])
            if (a & z) {
                if (w[2] == w[3]) {
                    st_local("efamsg", "efa(): the variance of " + w[2] + hmsg)
                    return("")
                }
                if (w[4] != "free") {
                    st_local("efamsg", "efa(): constraints on the factor covariances are not available with efa();" +
                             " the rotation sets the factor correlations.")
                    return("")
                }
                npsi++
            }
            else if (a | z) {
                if (w[4] == "fixed") {
                    if (strtoreal(w[5]) != 0) {
                        st_local("efamsg", "efa(): the covariance of " + (a ? w[2] : w[3]) + " and " +
                                 (a ? w[3] : w[2]) + hmsg)
                        return("")
                    }
                }
            }
        }
        else if (w[1] == "rescov") {
            hasres = 1
        }
        else {
            st_local("efamsg", "efa(): '" + lines[i] + "' is not available with efa() in this version.")
            return("")
        }
    }

    // 4  pattern (g): an item loads on every block factor or on none
    for (y = 1; y <= p; y++) {
        nb = sum(lam[., y])
        if (nb > 0 & nb < m) {
            st_local("efamsg", "efa(): " + ind[y] + " loads on " + blk[selectindex(lam[., y])[1]] +
                     " but not on " + blk[selectindex(!lam[., y])[1]] +
                     ". An item loads on every factor of the block or on none.")
            return("")
        }
    }

    // 5  per outside factor: patterns (b), (d), (e)
    outside = 0
    for (f = 1; f <= cols(fac); f++) {
        if (isb[f]) {
            continue
        }
        outside = 1
        g  = fac[f]
        pb = J(1, m, 0)
        cb = J(1, m, 0)
        for (i = 3; i <= nl; i++) {
            w = tokens(lines[i])
            if (w[1] == "beta") {
                if (w[2] == g & anyof(blk, w[3]) & w[4] == "free") {
                    pb[selectindex(blk :== w[3])] = 1
                }
            }
            else if (w[1] == "psi") {
                if (w[4] == "free") {
                    other = (w[2] == g ? w[3] : (w[3] == g ? w[2] : ""))
                    if (other != "") {
                        if (anyof(blk, other)) {
                            cb[selectindex(blk :== other)] = 1
                        }
                    }
                }
            }
        }
        if (sum(pb) > 0 & sum(pb) < m) {
            st_local("efamsg", "efa(): " + g + " is predicted by " + blk[selectindex(pb)[1]] +
                     " but not by " + blk[selectindex(!pb)[1]] +
                     ". An outside factor is predicted by every factor of the block or by none.")
            return("")
        }
        if (sum(cb) > 0 & sum(cb) < m) {
            st_local("efamsg", "efa(): " + g + " covaries with " + blk[selectindex(cb)[1]] +
                     " but not with " + blk[selectindex(!cb)[1]] +
                     ". An outside factor covaries with every factor of the block or with none.")
            return("")
        }
        if (sum(pb) == m & sum(cb) == m) {
            st_local("efamsg", "efa(): " + g + " has both a path from the block and a covariance with it." +
                     " With both, the model is not identified after rotation. Declare either the paths or the covariances.")
            return("")
        }
    }

    // 6  sem frees every covariance among exogenous factors by default, so a
    //    missing row between two block factors is a user constraint
    //    (cov(F1*F2@0) leaves no row at all)
    if (npsi != m * (m - 1) / 2) {
        st_local("efamsg", "efa(): constraints on the factor covariances are not available with efa();" +
                 " the rotation sets the factor correlations.")
        return("")
    }

    // the echelon text: anchors among the block items, in ind order
    bitems = select(ind, colsum(lam) :> 0)
    out    = lines[1] + ";" + lines[2]
    nfree  = 0
    for (i = 3; i <= nl; i++) {
        w = tokens(lines[i])
        // nested, not &: Mata's & does not short-circuit, and a metric line
        // has three tokens
        if (w[1] == "lambda") {
            if (anyof(blk, w[2]) & w[4] == "free") {
                k = selectindex(blk :== w[2])
                j = selectindex(bitems :== w[3])
                out = out + ";lambda " + w[2] + " " + w[3] + (j < k ? " fixed 0" : " free")
                nfree = nfree + (j >= k)
                continue
            }
        }
        if (w[1] == "psi") {
            if (anyof(blk, w[2]) & anyof(blk, w[3])) {
                out = out + ";psi " + w[2] + " " + w[3] + " fixed 0"
                continue
            }
        }
        out = out + ";" + lines[i]
        if (w[1] != "metric") {
            nfree = nfree + (w[4] == "free")
        }
    }
    outside = outside | hasres

    // 7  df: thresholds are saturated
    df = p * (p - 1) / 2 - nfree
    if (df < 0) {
        if (outside) {
            st_local("efamsg", "efa(): the model leaves df = " + strofreal(df) + "; it is not identified.")
        }
        else {
            st_local("efamsg", "efa(): " + strofreal(m) + " factors on " + strofreal(p) +
                     " indicators leave df = " + strofreal(df) + "; the model is not identified.")
        }
        return("")
    }
    st_local("efaout", strofreal(outside))
    return(out)
}

end
