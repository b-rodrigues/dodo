*! dwlsmv -- the candidate table for modification indices (Module 12)
*!
*! Executed under StataMP 18 on 2026-12-02. tests/unit/test_mi_table.do. Not run on 16.1. Called by dwlsmv_m11_mi().
*!
*!     struct dwlsmv_parmap scalar dwlsmv_mi_table(struct dwlsmv_parmap scalar par, | real colvector sem)
*!
*! sem (factors x 1; optional) is 1 for a factor that sem reads as endogenous in the fitted model. A path written
*! @0 on the surface is no row of the table, yet sem counts it. dwlsmv_m11_mi() always passes it.
*!
*! Returns a copy of the fitted parameter table in which every candidate is a free
*! row at 0 (spec Module 12, Modification indices; derivation @sec-mi-ext, MI13).
*! The candidates are the rows with fidx > par.npar, so
*!     dwls_delta(theta \ J(out.npar - par.npar, 1, 0), out, maps)
*! returns [Delta_theta, one column per candidate]. par itself is not changed.
*!
*! WHICH ROWS. A pair that is absent, or written as a row fixed at 0, of these classes:
*!     ptype  1  loading              indicator x factor
*!     ptype  3  path                 ordered pair of different factors
*!     ptype  2  factor covariance    unordered pair of factors, row > col
*!     ptype 10  residual covariance  unordered pair of indicators, row > col
*! An absent pair is APPENDED after the fitted rows; a written fixed-0 row is FLIPPED
*! to free in place and is not repeated. Either way fidx runs npar + 1, npar + 2, ... in
*! the class order above, then by (row, col), which is the order of e(MI)'s rows.
*! A row fixed at another value, a psi diagonal, a metric row, a threshold and ptypes
*! 5 to 9 are never candidates.
*!
*! WHAT IS LEFT OUT. "Active" below means free, or fixed at a nonzero value.
*!   - A path g <- f that closes a cycle with the active paths. Two candidates may
*!     still be JOINTLY cyclic; that is expected (MI13, Cycles).
*!   - THE SURFACE RULE (owner, 2026-12-02, points 16 and 17): a path or factor
*!     covariance is kept only if the table with that row alone freed has no active psi
*!     between an exogenous and an endogenous factor; sem refuses such a model. A factor
*!     is endogenous if sem reads it so (the argument sem; owner, 2026-12-02, step 6), or if
*!     it has an active beta row or an active gamma row, the candidate's included. gamma counts because sem counts it (owner, 2026-12-02;
*!     probed on StataMP 18: with (F2 <- x) alone, cov(F1*F2) is rc 498).
*! Nothing here is a rank decision. Admission is per candidate, on its own
*! [Delta_theta Delta_omega], and belongs to dwlsmv_mi.
*!
*! NEVER PASS THE RESULT TO dwls_identify() or re-expand a metric on it: it is generally
*! rank deficient and may be jointly cyclic.
*!
*! p is the largest indicator with a threshold row: every indicator has one. An appended
*! row's name is positional ("lambda[3,2]"); the row names of e(MI) are Module 11's.
*!
*! CONTRACT (rc 3498): one group; no nu, omega or alpha row (ptypes 5 to 7); at least one
*! threshold row; npar equal to the number of free rows; sem, if given, one value per factor.
*!
*! Load order: dwlsmv_types, dwlsmv_nfac.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16

mata:

struct dwlsmv_parmap scalar dwlsmv_mi_table(struct dwlsmv_parmap scalar par, | real colvector sem)
{
    struct dwlsmv_parmap scalar out
    real matrix Lp, Bp, Sp, Rp, B, S, reach, X, cand, add
    real colvector gam
    real scalar i, r, c, p, nf, act, n, t, pos

    // ---- contract ------------------------------------------------------------
    if (max(par.grp) > 1) {
        _error("dwlsmv_mi_table: modification indices need one group")
    }
    if (sum((par.ptype :>= 5) :& (par.ptype :<= 7)) > 0) {
        _error("dwlsmv_mi_table: nu, omega or alpha row in the table")
    }
    if (sum(par.ptype :== 4) == 0) {
        _error("dwlsmv_mi_table: the table has no threshold row")
    }
    if (sum(par.free) != par.npar) {
        errprintf("dwlsmv_mi_table: npar is %f but %f rows are free.\n", par.npar, sum(par.free))
        _error("dwlsmv_mi_table: npar is not the number of free rows")
    }

    p  = max(select(par.row, par.ptype :== 4))
    nf = dwlsmv_nfac(par)

    // ---- where each written row is (0 = absent), and which are active --------
    Lp  = J(p,  nf, 0)
    Bp  = J(nf, nf, 0)
    Sp  = J(nf, nf, 0)
    Rp  = J(p,  p,  0)
    B   = J(nf, nf, 0)      // active beta, B[to, from]
    S   = J(nf, nf, 0)      // active off-diagonal psi, symmetric
    gam = J(nf, 1, 0)       // active gamma, or endogenous in sem's reading
    if (args() == 2) {
        if (rows(sem) != nf) {
            _error("dwlsmv_mi_table: sem needs one value per factor")
        }
        gam = (sem :!= 0)
    }
    for (i = 1; i <= par.nall; i++) {
        r   = par.row[i]
        c   = par.col[i]
        act = (par.free[i] != 0 | par.value[i] != 0)
        if (par.ptype[i] == 1) {
            Lp[r, c] = i
        }
        else if (par.ptype[i] == 2) {
            Sp[r, c] = i
            Sp[c, r] = i
            if (r != c) {
                S[r, c] = act
                S[c, r] = act
            }
        }
        else if (par.ptype[i] == 3) {
            Bp[r, c] = i
            B[r, c]  = act
        }
        else if (par.ptype[i] == 8) {
            gam[r] = max((gam[r], act))
        }
        else if (par.ptype[i] == 10) {
            Rp[r, c] = i
            Rp[c, r] = i
        }
    }

    // reach[f, g] = 1 if a chain of active paths leads from g to f
    reach = B
    for (i = 1; i < nf; i++) {
        reach = ((reach + reach * B) :> 0)
    }

    // ---- the candidates: (ptype, row, col, table row or 0) -------------------
    cand = J(0, 4, 0)

    for (r = 1; r <= p; r++) {
        for (c = 1; c <= nf; c++) {
            if (dwlsmv_mi_open(par, Lp[r, c])) {
                cand = cand \ (1, r, c, Lp[r, c])
            }
        }
    }

    for (r = 1; r <= nf; r++) {
        for (c = 1; c <= nf; c++) {
            if (r == c) {
                continue
            }
            if (reach[c, r]) {
                continue                    // r leads to c: r <- c closes a cycle
            }
            if (dwlsmv_mi_open(par, Bp[r, c])) {
                X       = B
                X[r, c] = 1
                if (dwlsmv_mi_surface(X, gam, S)) {
                    cand = cand \ (3, r, c, Bp[r, c])
                }
            }
        }
    }

    for (r = 2; r <= nf; r++) {
        for (c = 1; c < r; c++) {
            if (dwlsmv_mi_open(par, Sp[r, c])) {
                X       = S
                X[r, c] = 1
                X[c, r] = 1
                if (dwlsmv_mi_surface(B, gam, X)) {
                    cand = cand \ (2, r, c, Sp[r, c])
                }
            }
        }
    }

    for (r = 2; r <= p; r++) {
        for (c = 1; c < r; c++) {
            if (dwlsmv_mi_open(par, Rp[r, c])) {
                cand = cand \ (10, r, c, Rp[r, c])
            }
        }
    }

    // ---- the copy: flip written rows, append the absent ones -----------------
    out = par
    n   = rows(cand)
    add = J(0, 4, 0)                        // (ptype, row, col, fidx)
    for (t = 1; t <= n; t++) {
        pos = cand[t, 4]
        if (pos > 0) {
            out.free[pos]  = 1
            out.value[pos] = 0
            out.fidx[pos]  = par.npar + t
        }
        else {
            add = add \ (cand[|t, 1 \ t, 3|], par.npar + t)
        }
    }
    out.npar = par.npar + n
    n        = rows(add)
    out.nall = par.nall + n
    if (n > 0) {
        out.ptype = par.ptype \ add[., 1]
        out.row   = par.row   \ add[., 2]
        out.col   = par.col   \ add[., 3]
        out.free  = out.free  \ J(n, 1, 1)
        out.value = out.value \ J(n, 1, 0)
        out.fidx  = out.fidx  \ add[., 4]
        out.grp   = par.grp   \ J(n, 1, 1)
        for (t = 1; t <= n; t++) {
            out.name = out.name \ dwlsmv_mi_name(add[t, 1], add[t, 2], add[t, 3])
        }
    }

    return(out)
}

// 1 if table row i is open as a candidate: absent (0), or written and fixed at 0.
real scalar dwlsmv_mi_open(struct dwlsmv_parmap scalar par, real scalar i)
{
    if (i == 0) {
        return(1)
    }
    return(par.free[i] == 0 & par.value[i] == 0)
}

// The surface rule: 1 if no active psi joins an exogenous and an endogenous factor.
real scalar dwlsmv_mi_surface(real matrix B, real colvector gam, real matrix S)
{
    real colvector endo

    endo = ((rowsum(B) + gam) :> 0)
    return(endo' * S * (1 :- endo) == 0)
}

string scalar dwlsmv_mi_name(real scalar pt, real scalar r, real scalar c)
{
    string scalar s

    if (pt == 1) {
        s = "lambda"
    }
    else if (pt == 3) {
        s = "beta"
    }
    else if (pt == 2) {
        s = "psi"
    }
    else {
        s = "rescov"
    }
    return(s + "[" + strofreal(r) + "," + strofreal(c) + "]")
}

end
