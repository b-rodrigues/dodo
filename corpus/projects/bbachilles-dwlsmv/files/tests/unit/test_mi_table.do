*! test_mi_table.do -- the candidate table for modification indices (dwlsmv_mi_table)
*! Executed under StataMP 18 on 2026-12-02 (drafted by a read-only agent, reviewed and run by the main session). Not run on 16.1.
*!
*! This is the "prerequisite extended-copy test" of E-121
*! section 8, step 4: it asserts both what dwlsmv_mi_table() returns (the set of candidates and
*! their order) and that dwls_delta() on the returned copy gives one single-candidate column
*! per candidate (derivation @sec-mi-ext, MI13).
*!
*! Tables are built by dwls_identify() from text wherever the model is identified; the
*! hand-built ones (T6, T10, and the gamma rows fixed by hand in T5 c and d) use mt_par().
*! Expected candidates are written out by hand as (ptype, row, col) lists, or as the closed
*! complement "all indicator x factor pairs but these literal ones" (loadings) and "all
*! indicator pairs but these" (rescov). Nothing here uses the cycle or surface logic.
*!
*!   T1  CFA, 2 factors x 3 items, unit variance, psi21 free: 6 cross loadings, no path, no psi,
*!       15 rescov.
*!   T2  design C, 4 factors x 3 items, F2 <- F1, F3 <- F1, F4 free-standing: 36 loadings, paths
*!       (1,4)(2,3)(2,4)(3,2)(3,4)(4,1)(4,2)(4,3), psi (3,2)(4,1), 66 rescov. (2,3) and (3,2)
*!       are jointly cyclic.
*!   T3  written fixed-0 rows (psi21, a cross loading, a rescov, beta21) are flipped in place
*!       and appear once.
*!   T4  nonzero fixed rows are never candidates and block as the surface rule says; an
*!       indirect cycle in a 3-factor chain.
*!   T5  conditional (one covariate): gamma makes a factor endogenous for the surface rule
*!       (owner, 2026-12-02); no ptype 8 or 9 candidate.
*!   T6  a table with no candidates comes back equal in every field.
*!   T7  par is unchanged by the call; fitted rows other than the flipped ones are unchanged
*!       (done inside mt_run(), so every design above carries it).
*!   T8  the extended copy through dwls_delta(): first npar columns equal the fitted Delta;
*!       each candidate column equals (i) the last column of dwls_delta() on a table built here
*!       with that candidate alone, (ii) a central difference of dwls_model() on that table,
*!       (iii) the MI13 closed form of the correlation block, and, with a covariate, the
*!       closed form of the slope rows. Designs T2, T3, T5a, T5b.
*!   T9  negative control on T2: omega = 0.2 on (2,3) moves the column of (3,2); a rescov
*!       column does not move; the extended Delta is rank deficient and dwls_delta() did not
*!       refuse the table.
*!   T10 each refusal is rc 3498 exactly: two groups, a ptype 5 / 6 / 7 row, no threshold row,
*!       npar not the number of free rows.
*!
*! TOLERANCES (set before running; none to be widened to make a failure pass):
*!   T8 first npar columns against the fitted Delta   1e-10, the same rounding budget as (i).
*!      CHANGED AFTER THE FIRST RUN, from the draft's 1e-12 (T2 measured 5.55e-12). 1e-12 is below
*!      one ulp / (2h) = 5.55e-12 of a central difference. Cause, measured: dwlsmv_corrvec()
*!      reads R's upper triangle, but a rescov row copies the lower one over it, and
*!      Lambda Phi Lambda' is symmetric only to rounding (14 pairs in T2, the same 14 that move).
*!   T8 (i)   single-candidate table, last column     1e-10 (brief; central-difference rounding
*!                                                          eps/h ~ 2e-11; expected gap 0)
*!   T8 (ii)  central difference of dwls_model(), h = 1e-4, all rows of s: 1e-7 (brief;
*!                                                          truncation ~ h^2 f'''/6 ~ 2e-9)
*!   T8 (iii) MI13 closed form, correlation block     1e-8  (brief)
*!   T8 slope rows, analytic against analytic         1e-12 (rounding only; chosen here, same
*!                                                          reasoning as test_condx_model_delta)
*!   T9 a rescov column does not move                 1e-9  (rounding of (rp - rm)/(2h) at
*!                                                          h = 1e-5 is ~2e-11; chosen here)
*! GUARDS AGAINST VACUITY (sizes, chosen without measuring, labelled as such): a candidate
*! class that is present has a column with max |entry| above 1e-2; a conditional design has
*! a loading candidate and a path candidate whose slope entries exceed 1e-2; T9's move exceeds
*! 0.01 (brief).
*!
*! Return codes: 0 pass, 9 fail.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

* Load every source, types first (as test_condx_model_delta.do does).
local srcs : dir "src/mata" files "*.mata"
local srcs : list clean srcs
local types dwlsmv_types.mata
local srcs : list srcs - types
local load src/mata/dwlsmv_types.mata
foreach f of local srcs {
    local load `load' src/mata/`f'
}
foreach f of local load {
    capture noisily do "`f'"
    if _rc {
        display as error "test_mi_table: `f' failed to load"
        exit 9
    }
}


mata:

// ---- reporting -------------------------------------------------------------------

// one line per check; returns 1 for a failure
real scalar mt_chk(string scalar what, real scalar ok)
{
    if (ok == 1) {
        printf("test_mi_table: ok   %s\n", what)
        return(0)
    }
    printf("{err}test_mi_table: FAIL %s\n", what)
    return(1)
}

// ---- building inputs ---------------------------------------------------------------

string scalar mt_join(string rowvector a)
{
    string scalar s
    real scalar i

    s = ""
    for (i = 1; i <= cols(a); i++) {
        s = s + a[i] + char(10)
    }
    return(s)
}

// nf factors F1.. with nit indicators each, own loadings free, unit variance on every factor,
// then the extra lines
string scalar mt_cfa(real scalar nf, real scalar nit, string rowvector extra)
{
    string rowvector a
    string scalar fl, il
    real scalar f, j, p

    p  = nf * nit
    fl = "factor"
    for (f = 1; f <= nf; f++) {
        fl = fl + " F" + strofreal(f)
    }
    il = "ind"
    for (j = 1; j <= p; j++) {
        il = il + " y" + strofreal(j)
    }
    a = (fl, il)
    for (f = 1; f <= nf; f++) {
        for (j = (f - 1) * nit + 1; j <= f * nit; j++) {
            a = a, ("lambda F" + strofreal(f) + " y" + strofreal(j) + " free")
        }
        a = a, ("metric unitvariance F" + strofreal(f))
    }
    if (cols(extra) > 0) {
        a = a, extra
    }
    return(mt_join(a))
}

// every variable has 3 categories (2 thresholds); q = 0 or 1 covariate
struct dwlsmv_statmap vector mt_maps(real scalar nv, real scalar q)
{
    struct dwlsmv_statmap vector mv

    mv = dwlsmv_statmap(1, 1)
    mv[1] = dwlsmv_statmap_build(J(nv, 1, 3), q)
    return(mv)
}

// a hand-built parameter table, rows in the order given; fidx numbers the free rows
struct dwlsmv_parmap scalar mt_par(real colvector pt, real colvector rw, real colvector cl,
                                   real colvector fr, real colvector vl)
{
    struct dwlsmv_parmap scalar par
    real scalar i, n, k

    n = rows(pt)
    par.nall  = n
    par.npar  = sum(fr)
    par.name  = J(n, 1, "")
    for (i = 1; i <= n; i++) {
        par.name[i] = "row" + strofreal(i)
    }
    par.ptype = pt
    par.row   = rw
    par.col   = cl
    par.free  = fr
    par.value = vl
    par.fidx  = J(n, 1, 0)
    k = 0
    for (i = 1; i <= n; i++) {
        if (fr[i] != 0) {
            k = k + 1
            par.fidx[i] = k
        }
    }
    par.grp = J(n, 1, 1)
    return(par)
}

// T6 table: 2 items (3 categories), one factor, both loadings, psi11 fixed 1, rescov(2,1) free
struct dwlsmv_parmap scalar mt_par6()
{
    return(mt_par((4 \ 4 \ 4 \ 4 \ 1 \ 1 \ 2 \ 10),
                  (1 \ 1 \ 2 \ 2 \ 1 \ 2 \ 1 \ 2),
                  (1 \ 2 \ 1 \ 2 \ 1 \ 1 \ 1 \ 1),
                  (1 \ 1 \ 1 \ 1 \ 1 \ 1 \ 0 \ 1),
                  (-0.5 \ 0.5 \ -0.5 \ 0.5 \ 0.7 \ 0.7 \ 1 \ 0)))
}

// the name mi_table gives an appended row (its header: positional)
string scalar mt_name(real scalar pt, real scalar r, real scalar c)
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

// table row with this key, 0 if none. ptypes 2 and 10 are symmetric: the key is (max, min).
real scalar mt_findkey(struct dwlsmv_parmap scalar par, real scalar pt, real scalar r, real scalar c)
{
    real scalar i, hit, a, b

    hit = 0
    a   = r
    b   = c
    if (pt == 2 | pt == 10) {
        a = max((r, c))
        b = min((r, c))
    }
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == pt) {
            if (par.row[i] == a & par.col[i] == b) {
                hit = i
            }
            else if (pt == 2 | pt == 10) {
                if (par.row[i] == b & par.col[i] == a) {
                    hit = i
                }
            }
        }
    }
    return(hit)
}

// how many table rows carry this key (symmetric ptypes counted as unordered)
real scalar mt_count(struct dwlsmv_parmap scalar par, real scalar pt, real scalar r, real scalar c)
{
    real scalar i, n, a, b

    n = 0
    a = r
    b = c
    if (pt == 2 | pt == 10) {
        a = max((r, c))
        b = min((r, c))
    }
    for (i = 1; i <= par.nall; i++) {
        if (par.ptype[i] == pt) {
            if (pt == 2 | pt == 10) {
                if (max((par.row[i], par.col[i])) == a & min((par.row[i], par.col[i])) == b) {
                    n = n + 1
                }
            }
            else {
                if (par.row[i] == a & par.col[i] == b) {
                    n = n + 1
                }
            }
        }
    }
    return(n)
}

// fix one row at value v (free = 0) and renumber fidx and npar over the free rows
struct dwlsmv_parmap scalar mt_fixrow(struct dwlsmv_parmap scalar par, real scalar pt,
                                      real scalar r, real scalar c, real scalar v)
{
    struct dwlsmv_parmap scalar q
    real scalar pos, i, k

    q   = par
    pos = mt_findkey(par, pt, r, c)
    q.free[pos]  = 0
    q.value[pos] = v
    k = 0
    for (i = 1; i <= q.nall; i++) {
        q.fidx[i] = 0
        if (q.free[i] != 0) {
            k = k + 1
            q.fidx[i] = k
        }
    }
    q.npar = k
    return(q)
}

// ---- expected lists ----------------------------------------------------------------

// every (indicator, factor) pair except the rows of excl, as (1, row, col), by (row, col)
real matrix mt_comp_load(real scalar p, real scalar nf, real matrix excl)
{
    real matrix C
    real scalar r, c, i, skip

    C = J(0, 3, 0)
    for (r = 1; r <= p; r++) {
        for (c = 1; c <= nf; c++) {
            skip = 0
            for (i = 1; i <= rows(excl); i++) {
                if (excl[i, 1] == r & excl[i, 2] == c) {
                    skip = 1
                }
            }
            if (skip == 0) {
                C = C \ (1, r, c)
            }
        }
    }
    return(C)
}

// every indicator pair r > c except the rows of excl, as (10, r, c), by (row, col)
real matrix mt_comp_resc(real scalar p, real matrix excl)
{
    real matrix C
    real scalar r, c, i, skip

    C = J(0, 3, 0)
    for (r = 2; r <= p; r++) {
        for (c = 1; c < r; c++) {
            skip = 0
            for (i = 1; i <= rows(excl); i++) {
                if (excl[i, 1] == r & excl[i, 2] == c) {
                    skip = 1
                }
            }
            if (skip == 0) {
                C = C \ (10, r, c)
            }
        }
    }
    return(C)
}

// ---- comparing tables --------------------------------------------------------------

real scalar mt_dims(struct dwlsmv_parmap scalar par)
{
    real scalar n

    n = par.nall
    return(rows(par.name) == n & rows(par.ptype) == n & rows(par.row) == n &
           rows(par.col) == n & rows(par.free) == n & rows(par.value) == n &
           rows(par.fidx) == n & rows(par.grp) == n)
}

// 1 if every field of the two tables is equal
real scalar mt_same(struct dwlsmv_parmap scalar a, struct dwlsmv_parmap scalar b)
{
    if (a.nall != b.nall) {
        return(0)
    }
    if (a.npar != b.npar) {
        return(0)
    }
    if (mt_dims(a) == 0) {
        return(0)
    }
    if (mt_dims(b) == 0) {
        return(0)
    }
    if (sum(a.name :!= b.name) > 0) {
        return(0)
    }
    if (sum(a.ptype :!= b.ptype) > 0) {
        return(0)
    }
    if (sum(a.row :!= b.row) > 0) {
        return(0)
    }
    if (sum(a.col :!= b.col) > 0) {
        return(0)
    }
    if (sum(a.free :!= b.free) > 0) {
        return(0)
    }
    if (sum(a.value :!= b.value) > 0) {
        return(0)
    }
    if (sum(a.fidx :!= b.fidx) > 0) {
        return(0)
    }
    if (sum(a.grp :!= b.grp) > 0) {
        return(0)
    }
    return(1)
}

// 1 if row i of a and row j of b agree in name, ptype, row, col, value, free, fidx and grp
real scalar mt_rowsame(struct dwlsmv_parmap scalar a, real scalar i,
                       struct dwlsmv_parmap scalar b, real scalar j)
{
    if (a.name[i] != b.name[j]) {
        return(0)
    }
    if (a.ptype[i] != b.ptype[j] | a.row[i] != b.row[j] | a.col[i] != b.col[j]) {
        return(0)
    }
    if (a.value[i] != b.value[j] | a.free[i] != b.free[j]) {
        return(0)
    }
    if (a.fidx[i] != b.fidx[j] | a.grp[i] != b.grp[j]) {
        return(0)
    }
    return(1)
}

// 1 if no two rows share a (ptype, row, col) key; psi and rescov counted unordered
real scalar mt_nodup(struct dwlsmv_parmap scalar par)
{
    real matrix K
    real scalar i, j

    K = J(par.nall, 3, .)
    for (i = 1; i <= par.nall; i++) {
        K[i, 1] = par.ptype[i]
        if (par.ptype[i] == 2 | par.ptype[i] == 10) {
            K[i, 2] = max((par.row[i], par.col[i]))
            K[i, 3] = min((par.row[i], par.col[i]))
        }
        else {
            K[i, 2] = par.row[i]
            K[i, 3] = par.col[i]
        }
    }
    for (i = 2; i <= par.nall; i++) {
        for (j = 1; j < i; j++) {
            if (K[i, 1] == K[j, 1] & K[i, 2] == K[j, 2] & K[i, 3] == K[j, 3]) {
                return(0)
            }
        }
    }
    return(1)
}

// the candidates of out as (ptype, row, col), in fidx order npar + 1, npar + 2, ...
real matrix mt_cands(struct dwlsmv_parmap scalar out, real scalar np)
{
    real matrix C
    real scalar i, t

    C = J(max((0, out.npar - np)), 3, .)
    for (i = 1; i <= out.nall; i++) {
        if (out.free[i] != 0) {
            if (out.fidx[i] > np) {
                t = out.fidx[i] - np
                if (t >= 1) {
                    if (t <= rows(C)) {
                        C[t, .] = (out.ptype[i], out.row[i], out.col[i])
                    }
                }
            }
        }
    }
    return(C)
}

// position of (pt, r, c) in the candidate list, 0 if absent
real scalar mt_candpos(real matrix C, real scalar pt, real scalar r, real scalar c)
{
    real scalar t

    for (t = 1; t <= rows(C); t++) {
        if (C[t, 1] == pt & C[t, 2] == r & C[t, 3] == c) {
            return(t)
        }
    }
    return(0)
}

// ---- the candidate table itself (T1 to T7 share this) ------------------------------
// E: expected candidates (ptype, row, col) in order. F: those among them that are written
// rows fixed at 0 in par (flipped in place); every other expected candidate is appended.

real scalar mt_run(string scalar lbl, struct dwlsmv_parmap scalar par, real matrix E, real matrix F)
{
    struct dwlsmv_parmap scalar out, par0
    real matrix C
    real colvector hit, flippos, f2
    real scalar nfail, n, t, i, k, pos, na, nn, ok1, ok2, ok3, ok4, ok5

    nfail = 0
    par0  = par
    out   = dwlsmv_mi_table(par)
    n     = rows(E)

    // T7: the argument is not changed
    nfail = nfail + mt_chk(lbl + " par is unchanged by the call (every field)", mt_same(par0, par))

    ok1 = (mt_dims(out) == 1)
    if (ok1 == 1) {
        ok1 = (out.nall >= par.nall)
    }
    nfail = nfail + mt_chk(lbl + " the copy is a table: every column has nall rows, nall not smaller", ok1)
    if (ok1 == 0) {
        return(nfail)
    }

    nfail = nfail + mt_chk(lbl + " npar grows by the number of candidates and counts the free rows",
                           out.npar == par.npar + n & sum(out.free) == out.npar)

    // fidx numbers the free rows 1..npar, the fixed ones 0
    f2  = sort(select(out.fidx, out.free :!= 0), 1)
    ok1 = (rows(f2) == out.npar)
    if (ok1 == 1) {
        if (out.npar > 0) {
            ok1 = (sum(f2 :!= (1::out.npar)) == 0)
        }
    }
    ok2 = (sum(select(out.fidx, out.free :== 0) :!= 0) == 0)
    nfail = nfail + mt_chk(lbl + " fidx is 1..npar on the free rows and 0 on the fixed ones", ok1 == 1 & ok2 == 1)

    // the complete set and the order: fidx npar + 1, npar + 2, ...
    C   = mt_cands(out, par.npar)
    ok3 = (rows(C) == n)
    if (ok3 == 1) {
        if (n > 0) {
            ok3 = (sum(C :!= E) == 0)
        }
    }
    nfail = nfail + mt_chk(lbl + " candidates are exactly the expected " + strofreal(n) +
                           ", in class order 1, 3, 2, 10 then (row, col)", ok3)

    // flipped in place or appended, and where
    nn      = out.nall
    ok4     = 1
    flippos = J(0, 1, 0)
    na      = 0
    for (t = 1; t <= n; t++) {
        pos = mt_findkey(par, E[t, 1], E[t, 2], E[t, 3])
        hit = select((1::nn), (out.fidx :== par.npar + t) :& (out.free :!= 0))
        if (rows(hit) != 1) {
            ok4 = 0
            continue
        }
        if (pos > 0) {
            flippos = flippos \ pos
            if (hit[1] != pos) {
                ok4 = 0
            }
            if (par.free[pos] != 0 | par.value[pos] != 0) {
                ok4 = 0
            }
        }
        else {
            na = na + 1
            if (hit[1] != par.nall + na) {
                ok4 = 0
            }
        }
    }
    nfail = nfail + mt_chk(lbl + " a written fixed-0 row keeps its row number, an absent one is appended in order", ok4)

    ok5 = (rows(flippos) == rows(F))
    for (k = 1; k <= rows(F); k++) {
        pos = mt_findkey(par, F[k, 1], F[k, 2], F[k, 3])
        if (pos == 0) {
            ok5 = 0
        }
        else {
            if (anyof(flippos, pos) == 0) {
                ok5 = 0
            }
        }
    }
    nfail = nfail + mt_chk(lbl + " the flipped rows are the " + strofreal(rows(F)) + " written ones expected", ok5)

    nfail = nfail + mt_chk(lbl + " nall is the fitted rows plus the appended candidates",
                           out.nall == par.nall + n - rows(flippos))

    // appended rows: free at 0, group 1, positional name
    ok1 = 1
    for (i = par.nall + 1; i <= out.nall; i++) {
        if (out.free[i] != 1 | out.value[i] != 0 | out.grp[i] != 1) {
            ok1 = 0
        }
        if (out.name[i] != mt_name(out.ptype[i], out.row[i], out.col[i])) {
            ok1 = 0
        }
    }
    nfail = nfail + mt_chk(lbl + " appended rows are free at 0, group 1, with positional names", ok1)

    // T7: fitted rows other than the flipped ones are unchanged; a flipped one only free and value
    ok2 = 1
    for (i = 1; i <= par.nall; i++) {
        if (anyof(flippos, i) == 1) {
            if (out.name[i] != par.name[i] | out.ptype[i] != par.ptype[i] |
                out.row[i] != par.row[i] | out.col[i] != par.col[i] | out.grp[i] != par.grp[i]) {
                ok2 = 0
            }
            if (out.free[i] != 1 | out.value[i] != 0) {
                ok2 = 0
            }
        }
        else {
            if (mt_rowsame(par, i, out, i) == 0) {
                ok2 = 0
            }
        }
    }
    nfail = nfail + mt_chk(lbl + " fitted rows other than the flipped ones are unchanged in every field", ok2)

    nfail = nfail + mt_chk(lbl + " no (ptype, row, col) key occurs twice (psi and rescov unordered)", mt_nodup(out))

    // no threshold, nu, omega, alpha, gamma or kappa row is a candidate; ptypes 8 and 9 unchanged
    ok1 = 1
    for (t = 1; t <= rows(C); t++) {
        if (C[t, 1] != 1 & C[t, 1] != 2 & C[t, 1] != 3 & C[t, 1] != 10) {
            ok1 = 0
        }
    }
    ok2 = (sum(out.ptype :== 8) == sum(par.ptype :== 8) & sum(out.ptype :== 9) == sum(par.ptype :== 9) &
           sum(out.ptype :== 4) == sum(par.ptype :== 4))
    nfail = nfail + mt_chk(lbl + " only classes 1, 2, 3, 10 are candidates; no ptype 4, 8 or 9 row added", ok1 == 1 & ok2 == 1)

    return(nfail)
}

// build from text and run
real scalar mt_do(string scalar lbl, string scalar txt, real scalar nv, real scalar q,
                  real matrix E, real matrix F)
{
    struct dwlsmv_parmap  scalar par
    struct dwlsmv_statmap vector mv

    mv  = mt_maps(nv, q)
    par = dwls_identify(txt, mv)
    return(mt_run(lbl, par, E, F))
}

// ---- T8: the extended copy through dwls_delta() -------------------------------------

// a deterministic point that is not the start: thresholds increasing within a variable,
// every other free row at its start + 0.05 * (-1)^k, k counting the free non-threshold rows
real colvector mt_theta(struct dwlsmv_parmap scalar par)
{
    real colvector th
    real scalar i, k, sgn

    th = J(par.npar, 1, .)
    k  = 0
    for (i = 1; i <= par.nall; i++) {
        if (par.free[i] != 0) {
            if (par.ptype[i] == 4) {
                th[par.fidx[i]] = -0.6 + (par.col[i] - 1) + 0.05 * mod(par.row[i], 4)
            }
            else {
                k   = k + 1
                sgn = -1
                if (mod(k, 2) == 0) {
                    sgn = 1
                }
                th[par.fidx[i]] = par.value[i] + 0.05 * sgn
            }
        }
    }
    return(th)
}

// Lambda, B, Psi and Gamma at theta, read from the table rows here (not dwlsmv_matrices)
void mt_mats(real colvector th, struct dwlsmv_parmap scalar par, real scalar p, real scalar nf,
             real matrix Lam, real matrix B, real matrix Psi, real colvector Gam)
{
    real scalar i, v

    Lam = J(p, nf, 0)
    B   = J(nf, nf, 0)
    Psi = J(nf, nf, 0)
    Gam = J(nf, 1, 0)
    for (i = 1; i <= par.nall; i++) {
        v = par.value[i]
        if (par.free[i] != 0) {
            v = th[par.fidx[i]]
        }
        if (par.ptype[i] == 1) {
            Lam[par.row[i], par.col[i]] = v
        }
        else if (par.ptype[i] == 3) {
            B[par.row[i], par.col[i]] = v
        }
        else if (par.ptype[i] == 2) {
            Psi[par.row[i], par.col[i]] = v
            Psi[par.col[i], par.row[i]] = v
        }
        else if (par.ptype[i] == 8) {
            Gam[par.row[i]] = v
        }
    }
}

// the off-diagonal pairs i < j of a square matrix, i outer, j inner (the order of s)
real colvector mt_vo(real matrix M)
{
    real colvector v
    real scalar i, j, p

    p = rows(M)
    v = J(0, 1, .)
    for (i = 1; i < p; i++) {
        for (j = i + 1; j <= p; j++) {
            v = v \ M[i, j]
        }
    }
    return(v)
}

// MI13 closed form of one candidate's correlation block. LA = Lambda A, LP = Lambda Phi.
//   loading (j, f): e_j g_f' + g_f e_j'          g_f = LP[., f]
//   path (g, f):    l_g g_f' + g_f l_g'          l_g = LA[., g]
//   psi (g, k):     l_g l_k' + l_k l_g'
//   rescov (r, c):  unit vector at the pair
real colvector mt_cf(real scalar pt, real scalar r, real scalar c, real matrix LA, real matrix LP,
                     real scalar p)
{
    real matrix M
    real colvector u, w

    M = J(p, p, 0)
    if (pt == 1) {
        u    = J(p, 1, 0)
        u[r] = 1
        w    = LP[., c]
        M    = u * w' + w * u'
    }
    else if (pt == 3) {
        u = LA[., r]
        w = LP[., c]
        M = u * w' + w * u'
    }
    else if (pt == 2) {
        u = LA[., r]
        w = LA[., c]
        M = u * w' + w * u'
    }
    else {
        M[r, c] = 1
        M[c, r] = 1
    }
    return(mt_vo(M))
}

// slope rows of one candidate's column, b = Lambda A Gamma + kappa; AG = A Gamma
//   loading (j, f): row j gets AG[f];  path (g, f): LA[., g] * AG[f];  psi, rescov: zero
real colvector mt_slope(real scalar pt, real scalar r, real scalar c, real matrix LA,
                        real colvector AG, real scalar p)
{
    real colvector ds

    ds = J(p, 1, 0)
    if (pt == 1) {
        ds[r] = AG[c]
    }
    else if (pt == 3) {
        ds = LA[., r] * AG[c]
    }
    return(ds)
}

// the fitted table with ONE candidate added at 0 (flipped if written, appended if absent),
// built here and not by mi_table; its fidx is npar + 1
struct dwlsmv_parmap scalar mt_single(struct dwlsmv_parmap scalar par, real scalar pt,
                                      real scalar r, real scalar c)
{
    struct dwlsmv_parmap scalar one
    real scalar pos

    one = par
    pos = mt_findkey(par, pt, r, c)
    if (pos > 0) {
        one.free[pos]  = 1
        one.value[pos] = 0
        one.fidx[pos]  = par.npar + 1
    }
    else {
        one.ptype = one.ptype \ pt
        one.row   = one.row   \ r
        one.col   = one.col   \ c
        one.free  = one.free  \ 1
        one.value = one.value \ 0
        one.fidx  = one.fidx  \ (par.npar + 1)
        one.grp   = one.grp   \ 1
        one.name  = one.name  \ mt_name(pt, r, c)
        one.nall  = par.nall + 1
    }
    one.npar = par.npar + 1
    return(one)
}

real scalar mt_t8(string scalar lbl, struct dwlsmv_parmap scalar par,
                  struct dwlsmv_statmap vector mv)
{
    struct dwlsmv_parmap  scalar ext, one
    struct dwlsmv_statmap scalar m
    real matrix Dfit, Dext, D1, Lam, B, Psi, A, LA, LP
    real rowvector mxc, cnt
    real colvector theta, th1, thp, thm, cf, col0, cn, ds, Gam, AG, sel
    real scalar nfail, np, nc, nv, nth, npp, nd, nfac, t, i, j, n, k, pt, rr, cc, hh
    real scalar iscond, gA, gI, gII, gIII, gT, gS, nmiss, okord, nzl, nzp, okvac, mxs

    nfail = 0
    m     = mv[1]
    nv    = m.p
    nth   = m.T
    npp   = m.P
    nd    = m.D
    iscond = (nd - nth - npp > 0)
    theta = mt_theta(par)
    ext   = dwlsmv_mi_table(par)
    np    = par.npar
    nc    = ext.npar - np

    nfail = nfail + mt_chk(lbl + " (T8) the copy has candidates", nc > 0)
    if (nc < 1) {
        return(nfail)
    }

    Dfit = dwls_delta(theta, par, mv)
    Dext = dwls_delta(theta \ J(nc, 1, 0), ext, mv)
    nfail = nfail + mt_chk(lbl + " (T8) extended Delta is D x (npar + candidates), " + strofreal(nc) +
                           " candidate columns, no missing value",
                           rows(Dext) == nd & cols(Dext) == np + nc & missing(Dext) == 0 & missing(Dfit) == 0)
    if (rows(Dext) != nd | cols(Dext) != np + nc | missing(Dext) > 0 | missing(Dfit) > 0) {
        return(nfail)
    }

    // the correlation block of s runs over pairs i < j, i outer (what mt_vo assumes)
    okord = (nd - nth - npp >= 0)
    n     = 0
    for (i = 1; i < nv; i++) {
        for (j = i + 1; j <= nv; j++) {
            n = n + 1
            if (m.stat_type[nd - npp + n] != 2 | m.var_i[nd - npp + n] != i | m.var_j[nd - npp + n] != j) {
                okord = 0
            }
        }
    }
    nfail = nfail + mt_chk(lbl + " (T8) the correlation rows of s are the pairs i < j, i outer", okord == 1 & n == npp)

    gA = max(abs(Dext[., 1::np] - Dfit))
    nfail = nfail + mt_chk(lbl + " (T8) first npar columns equal the fitted Delta, max gap " +
                           strofreal(gA, "%9.2e"), gA <= 1e-10)

    nfac = max(select(par.col, par.ptype :== 1))
    mt_mats(theta, par, nv, nfac, Lam, B, Psi, Gam)
    A  = luinv(I(nfac) - B)
    LA = Lam * A
    LP = LA * Psi * A'
    AG = A * Gam

    sel = J(ext.npar, 1, 0)
    for (i = 1; i <= ext.nall; i++) {
        if (ext.free[i] != 0) {
            sel[ext.fidx[i]] = i
        }
    }

    gI = 0
    gII = 0
    gIII = 0
    gT = 0
    gS = 0
    nmiss = 0
    nzl = 0
    nzp = 0
    cnt = J(1, 4, 0)
    mxc = J(1, 4, 0)
    hh  = 1e-4

    for (t = 1; t <= nc; t++) {
        i  = sel[np + t]
        pt = ext.ptype[i]
        rr = ext.row[i]
        cc = ext.col[i]
        col0 = Dext[., np + t]

        // (i) the last column of dwls_delta() on a table with this candidate alone
        one = mt_single(par, pt, rr, cc)
        th1 = theta \ 0
        D1  = dwls_delta(th1, one, mv)
        nmiss = nmiss + missing(D1)
        gI = max((gI, max(abs(D1[., np + 1] - col0))))

        // (ii) a central difference of dwls_model() on that table, all rows of s
        thp = th1
        thp[np + 1] = hh
        thm = th1
        thm[np + 1] = -hh
        cn = (dwls_model(thp, one, mv) - dwls_model(thm, one, mv)) / (2 * hh)
        nmiss = nmiss + missing(cn)
        gII = max((gII, max(abs(cn - col0))))

        // (iii) the closed form of the correlation block; threshold rows exactly 0
        cf = mt_cf(pt, rr, cc, LA, LP, nv)
        nmiss = nmiss + missing(cf)
        gIII = max((gIII, max(abs(cf - col0[(nd - npp + 1)::nd]))))
        gT = max((gT, max(abs(col0[1::nth]))))

        k = 4
        if (pt == 1) {
            k = 1
        }
        else if (pt == 2) {
            k = 2
        }
        else if (pt == 3) {
            k = 3
        }
        cnt[k] = cnt[k] + 1
        mxc[k] = max((mxc[k], max(abs(cf))))

        // slope rows with a covariate: closed form, and the sizes the vacuity guard needs
        if (iscond == 1) {
            ds = mt_slope(pt, rr, cc, LA, AG, nv)
            gS = max((gS, max(abs(ds - col0[(nth + 1)::(nth + nv)]))))
            mxs = max(abs(ds))
            if (mxs > 1e-2) {
                if (pt == 1) {
                    nzl = nzl + 1
                }
                if (pt == 3) {
                    nzp = nzp + 1
                }
            }
        }
    }

    nfail = nfail + mt_chk(lbl + " (T8) no missing value in any single-candidate Delta, difference or closed form",
                           nmiss == 0)
    nfail = nfail + mt_chk(lbl + " (T8) (i) each candidate column equals the last column of dwls_delta() on its " +
                           "single-candidate table, max gap " + strofreal(gI, "%9.2e"), gI <= 1e-10)
    nfail = nfail + mt_chk(lbl + " (T8) (ii) each candidate column equals a central difference of dwls_model() " +
                           "(h = 1e-4, all rows of s), max gap " + strofreal(gII, "%9.2e"), gII <= 1e-7)
    nfail = nfail + mt_chk(lbl + " (T8) (iii) each candidate column equals the MI13 closed form in the correlation " +
                           "block, max gap " + strofreal(gIII, "%9.2e"), gIII <= 1e-8)
    nfail = nfail + mt_chk(lbl + " (T8) candidate columns have exactly 0 in every threshold row", gT == 0)

    okvac = 1
    for (k = 1; k <= 4; k++) {
        if (cnt[k] > 0) {
            if (mxc[k] <= 1e-2) {
                okvac = 0
            }
        }
    }
    nfail = nfail + mt_chk(lbl + " (T8) vacuity: classes loading/psi/path/rescov have " + strofreal(cnt[1]) + "/" +
                           strofreal(cnt[2]) + "/" + strofreal(cnt[3]) + "/" + strofreal(cnt[4]) +
                           " candidates, each present class has a column above 1e-2", okvac)

    if (iscond == 1) {
        nfail = nfail + mt_chk(lbl + " (T8) slope rows of every candidate column equal the closed form " +
                               "(Lambda A Gamma), max gap " + strofreal(gS, "%9.2e"), gS <= 1e-12)
        nfail = nfail + mt_chk(lbl + " (T8) vacuity: " + strofreal(nzl) + " loading and " + strofreal(nzp) +
                               " path candidates have slope entries above 1e-2",
                               nzl >= 1 & nzp >= 1)
    }

    return(nfail)
}

// ---- T9: negative control on T2 -----------------------------------------------------

// rank of M by dwlsmv_numrank(), on the transpose when M has more columns than rows;
// ratio is sigma_min / sigma_max over min(rows, cols) singular values
real scalar mt_rank(real matrix M, real scalar ratio)
{
    real matrix X, V
    real colvector sv
    real scalar rk

    if (cols(M) > rows(M)) {
        X = M'
    }
    else {
        X = M
    }
    rk    = dwlsmv_numrank(X, sv, V)
    ratio = sv[rows(sv)] / sv[1]
    return(rk)
}

real scalar mt_t9()
{
    struct dwlsmv_parmap  scalar par, ext
    struct dwlsmv_statmap vector mv
    real matrix C, Dext, Dalt, Dsub
    real colvector theta, th2, keep
    real scalar nfail, np, nc, tA, tB, g1, g2, g3, rk, rkfull, rksub, ratio, ratiofull, ratiosub

    nfail = 0
    mv    = mt_maps(12, 0)
    par   = dwls_identify(mt_cfa(4, 3, ("beta F2 F1 free", "beta F3 F1 free")), mv)
    theta = mt_theta(par)
    ext   = dwlsmv_mi_table(par)
    np    = par.npar
    nc    = ext.npar - np
    C     = mt_cands(ext, np)
    tA    = mt_candpos(C, 3, 2, 3)
    tB    = mt_candpos(C, 3, 3, 2)
    nfail = nfail + mt_chk("T9 both (2,3) and (3,2) are candidates (the jointly cyclic pair)", tA > 0 & tB > 0)
    if (tA == 0 | tB == 0) {
        return(nfail)
    }

    // dwls_delta() accepts the jointly cyclic table: it returns, with no missing value
    th2 = theta \ J(nc, 1, 0)
    Dext = dwls_delta(th2, ext, mv)
    nfail = nfail + mt_chk("T9 dwls_delta() on the extended T2 table returns a full matrix with no missing value",
                           rows(Dext) == 90 & cols(Dext) == np + nc & missing(Dext) == 0)
    if (missing(Dext) > 0) {
        return(nfail)
    }

    // omega (2,3) = 0.2 moves the column of (3,2), and the other way round
    th2[np + tA] = 0.2
    Dalt = dwls_delta(th2, ext, mv)
    g1 = max(abs(Dalt[., np + tB] - Dext[., np + tB]))
    nfail = nfail + mt_chk("T9 negative control: omega(2,3) = 0.2 moves the column of (3,2), max move " +
                           strofreal(g1, "%9.2e"), missing(Dalt) == 0 & g1 > 0.01)
    th2 = theta \ J(nc, 1, 0)
    th2[np + tB] = 0.2
    Dalt = dwls_delta(th2, ext, mv)
    g2 = max(abs(Dalt[., np + tA] - Dext[., np + tA]))
    nfail = nfail + mt_chk("T9 negative control: omega(3,2) = 0.2 moves the column of (2,3), max move " +
                           strofreal(g2, "%9.2e"), missing(Dalt) == 0 & g2 > 0.01)

    // a rescov column never moves (the last candidate is a rescov)
    th2 = theta \ J(nc, 1, 0)
    th2[np + tA] = 0.2
    Dalt = dwls_delta(th2, ext, mv)
    g3 = max(abs(Dalt[., np + nc] - Dext[., np + nc]))
    nfail = nfail + mt_chk("T9 a rescov column does not move when omega(2,3) = 0.2, max move " +
                           strofreal(g3, "%9.2e"), C[nc, 1] == 10 & missing(Dalt) == 0 & g3 <= 1e-9)

    // the full extended Delta has more columns than rows: rank below the column count.
    // sigma_min / sigma_max over the 90 singular values is NOT small here (66 rescov columns
    // are unit vectors on the correlation rows), so only the rank is asserted for it.
    rkfull = mt_rank(Dext, ratiofull)
    printf("test_mi_table: info T9 full extended Delta is %f x %f, numerical rank %f, sigma_min/sigma_max over %f values %g\n",
           rows(Dext), cols(Dext), rkfull, min((rows(Dext), cols(Dext))), ratiofull)
    nfail = nfail + mt_chk("T9 the full extended Delta is rank deficient: numerical rank " + strofreal(rkfull) +
                           " below " + strofreal(cols(Dext)) + " columns", rkfull < cols(Dext))

    // without the rescov columns it has fewer columns than rows, so the ratio is meaningful
    keep = (1::np) \ (np :+ select(1::nc, C[., 1] :!= 10))
    Dsub = Dext[., keep]
    rksub = mt_rank(Dsub, ratiosub)
    printf("test_mi_table: info T9 without the rescov columns: %f x %f, numerical rank %f, sigma_min/sigma_max %g\n",
           rows(Dsub), cols(Dsub), rksub, ratiosub)
    nfail = nfail + mt_chk("T9 the loading, path and psi candidates alone: " + strofreal(cols(Dsub)) +
                           " columns in " + strofreal(rows(Dsub)) + " rows",
                           cols(Dsub) <= rows(Dsub))
    nfail = nfail + mt_chk("T9 that Delta is rank deficient: numerical rank " + strofreal(rksub) + " below " +
                           strofreal(cols(Dsub)) + " columns and sigma_min/sigma_max " +
                           strofreal(ratiosub, "%9.2e") + " below 1e-8",
                           rksub < cols(Dsub) & ratiosub < 1e-8)
    return(nfail)
}

// ---- T1 to T6 ------------------------------------------------------------------------

real scalar mt_t1()
{
    real matrix E
    real scalar nf

    nf = 0
    E = (1,1,2 \ 1,2,2 \ 1,3,2 \ 1,4,1 \ 1,5,1 \ 1,6,1) \ mt_comp_resc(6, J(0, 2, 0))
    nf = nf + mt_chk("T1 the expected list has 6 loadings, no path, no psi, 15 rescov",
                     sum(E[., 1] :== 1) == 6 & sum(E[., 1] :== 3) == 0 & sum(E[., 1] :== 2) == 0 &
                     sum(E[., 1] :== 10) == 15 & rows(E) == 21)
    nf = nf + mt_do("T1", mt_cfa(2, 3, "psi F2 F1 free"), 6, 0, E, J(0, 3, 0))
    return(nf)
}

real scalar mt_t2()
{
    struct dwlsmv_parmap  scalar par
    struct dwlsmv_statmap vector mv
    real matrix E, own
    real scalar nf

    nf  = 0
    mv  = mt_maps(12, 0)
    par = dwls_identify(mt_cfa(4, 3, ("beta F2 F1 free", "beta F3 F1 free")), mv)
    own = (1,1 \ 2,1 \ 3,1 \ 4,2 \ 5,2 \ 6,2 \ 7,3 \ 8,3 \ 9,3 \ 10,4 \ 11,4 \ 12,4)
    E   = mt_comp_load(12, 4, own)
    E   = E \ (3,1,4 \ 3,2,3 \ 3,2,4 \ 3,3,2 \ 3,3,4 \ 3,4,1 \ 3,4,2 \ 3,4,3)
    E   = E \ (2,3,2 \ 2,4,1)
    E   = E \ mt_comp_resc(12, J(0, 2, 0))
    nf = nf + mt_chk("T2 the expected list has 36 loadings, 8 paths, 2 psi, 66 rescov",
                     sum(E[., 1] :== 1) == 36 & sum(E[., 1] :== 3) == 8 & sum(E[., 1] :== 2) == 2 &
                     sum(E[., 1] :== 10) == 66 & rows(E) == 112)
    nf = nf + mt_run("T2", par, E, J(0, 3, 0))
    nf = nf + mt_t8("T2", par, mv)
    return(nf)
}

real scalar mt_t3()
{
    struct dwlsmv_parmap  scalar par, out
    struct dwlsmv_statmap vector mv
    real matrix E, F, own, C
    real scalar nf, k, ok

    nf  = 0
    mv  = mt_maps(8, 0)
    par = dwls_identify(mt_cfa(2, 4, ("psi F2 F1 fixed 0", "lambda F2 y1 fixed 0",
                                      "rescov y4 y2 fixed 0", "beta F2 F1 fixed 0")), mv)
    own = (1,1 \ 2,1 \ 3,1 \ 4,1 \ 5,2 \ 6,2 \ 7,2 \ 8,2)
    E   = mt_comp_load(8, 2, own) \ (3,1,2 \ 3,2,1) \ (2,2,1) \ mt_comp_resc(8, J(0, 2, 0))
    F   = (1,1,2 \ 3,2,1 \ 2,2,1 \ 10,4,2)
    nf  = nf + mt_run("T3", par, E, F)

    out = dwlsmv_mi_table(par)
    C   = mt_cands(out, par.npar)
    nf  = nf + mt_chk("T3 beta12, beta21 and psi21 are all candidates",
                      mt_candpos(C, 3, 1, 2) > 0 & mt_candpos(C, 3, 2, 1) > 0 & mt_candpos(C, 2, 2, 1) > 0)
    ok = 1
    for (k = 1; k <= rows(F); k++) {
        if (mt_count(out, F[k, 1], F[k, 2], F[k, 3]) != 1) {
            ok = 0
        }
    }
    nf = nf + mt_chk("T3 each flipped row appears exactly once in the copy (symmetric ptypes unordered)", ok)
    nf = nf + mt_t8("T3", par, mv)
    return(nf)
}

real scalar mt_t4()
{
    real matrix E, own6, own9
    real scalar nf

    nf   = 0
    own6 = (1,1 \ 2,1 \ 3,1 \ 4,2 \ 5,2 \ 6,2)
    own9 = (1,1 \ 2,1 \ 3,1 \ 4,2 \ 5,2 \ 6,2 \ 7,3 \ 8,3 \ 9,3)

    // (a) a cross loading fixed at .5 is not a candidate; nothing else changes
    E = mt_comp_load(6, 2, (own6 \ (1,2))) \ (3,1,2 \ 3,2,1) \ (2,2,1) \ mt_comp_resc(6, J(0, 2, 0))
    nf = nf + mt_chk("T4a the expected list has 5 loadings (not lambda 1,2), 2 paths, 1 psi, 15 rescov",
                     sum(E[., 1] :== 1) == 5 & sum(E[., 1] :== 3) == 2 & sum(E[., 1] :== 2) == 1 &
                     sum(E[., 1] :== 10) == 15)
    nf = nf + mt_do("T4a", mt_cfa(2, 3, "lambda F2 y1 fixed .5"), 6, 0, E, J(0, 3, 0))

    // (b) psi21 fixed at .3 is not a candidate and blocks both paths (surface rule)
    E = mt_comp_load(6, 2, own6) \ mt_comp_resc(6, J(0, 2, 0))
    nf = nf + mt_do("T4b", mt_cfa(2, 3, "psi F2 F1 fixed .3"), 6, 0, E, J(0, 3, 0))

    // (c) beta21 fixed at .4: beta12 would close a cycle, beta21 is fixed nonzero, psi21 is
    //     blocked by the surface rule (F2 endogenous, F1 not)
    nf = nf + mt_do("T4c", mt_cfa(2, 3, "beta F2 F1 fixed .4"), 6, 0, E, J(0, 3, 0))

    // (d) a chain F2 <- F1, F3 <- F2: (1,3) closes an INDIRECT cycle, so the only path left is
    //     (3,1), and the only psi is (3,2), between the two endogenous factors
    E = mt_comp_load(9, 3, own9) \ (3,3,1) \ (2,3,2) \ mt_comp_resc(9, J(0, 2, 0))
    nf = nf + mt_chk("T4d the expected list has 18 loadings, path (3,1) only, psi (3,2) only, 36 rescov",
                     sum(E[., 1] :== 1) == 18 & sum(E[., 1] :== 3) == 1 & sum(E[., 1] :== 2) == 1 &
                     sum(E[., 1] :== 10) == 36)
    nf = nf + mt_do("T4d", mt_cfa(3, 3, ("beta F2 F1 free", "beta F3 F2 free")), 9, 0, E, J(0, 3, 0))
    return(nf)
}

real scalar mt_t5()
{
    struct dwlsmv_parmap  scalar par, par2, par3, out
    struct dwlsmv_statmap vector mv
    real matrix E, E2, own6, own9, C
    real scalar nf

    nf   = 0
    own6 = (1,1 \ 2,1 \ 3,1 \ 4,2 \ 5,2 \ 6,2)
    own9 = (1,1 \ 2,1 \ 3,1 \ 4,2 \ 5,2 \ 6,2 \ 7,3 \ 8,3 \ 9,3)

    // (a) gamma on F2 only: F2 is endogenous, F1 not, so psi21 is out; both paths are in
    mv  = mt_maps(6, 1)
    par = dwls_identify(mt_cfa(2, 3, ("covariate x", "gamma F2 x free")), mv)
    E   = mt_comp_load(6, 2, own6) \ (3,1,2 \ 3,2,1) \ mt_comp_resc(6, J(0, 2, 0))
    nf  = nf + mt_run("T5a", par, E, J(0, 3, 0))
    out = dwlsmv_mi_table(par)
    C   = mt_cands(out, par.npar)
    nf  = nf + mt_chk("T5a psi21 is not a candidate; beta12 and beta21 are",
                      mt_candpos(C, 2, 2, 1) == 0 & mt_candpos(C, 3, 1, 2) > 0 & mt_candpos(C, 3, 2, 1) > 0)
    nf  = nf + mt_t8("T5a", par, mv)

    // (c) the same with gamma on F2 fixed at 0 by hand: no endogenous factor, psi21 is a candidate
    par2 = mt_fixrow(par, 8, 2, 1, 0)
    E2   = mt_comp_load(6, 2, own6) \ (3,1,2 \ 3,2,1) \ (2,2,1) \ mt_comp_resc(6, J(0, 2, 0))
    nf   = nf + mt_run("T5c", par2, E2, J(0, 3, 0))
    out  = dwlsmv_mi_table(par2)
    C    = mt_cands(out, par2.npar)
    nf   = nf + mt_chk("T5c gamma fixed at 0: psi21 is a candidate", mt_candpos(C, 2, 2, 1) > 0)

    // (d) gamma on F2 fixed at .3 by hand: an active gamma row, so psi21 is out again
    par3 = mt_fixrow(par, 8, 2, 1, 0.3)
    nf   = nf + mt_run("T5d", par3, E, J(0, 3, 0))
    out  = dwlsmv_mi_table(par3)
    C    = mt_cands(out, par3.npar)
    nf   = nf + mt_chk("T5d gamma fixed at .3: psi21 is not a candidate", mt_candpos(C, 2, 2, 1) == 0)

    // (b) three factors, gamma on all, psi31 free: every factor is endogenous, so all six
    //     paths and psi21 and psi32 are candidates
    mv  = mt_maps(9, 1)
    par = dwls_identify(mt_cfa(3, 3, ("covariate x", "gamma F1 x free", "gamma F2 x free",
                                      "gamma F3 x free", "psi F3 F1 free")), mv)
    E   = mt_comp_load(9, 3, own9)
    E   = E \ (3,1,2 \ 3,1,3 \ 3,2,1 \ 3,2,3 \ 3,3,1 \ 3,3,2)
    E   = E \ (2,2,1 \ 2,3,2)
    E   = E \ mt_comp_resc(9, J(0, 2, 0))
    nf  = nf + mt_run("T5b", par, E, J(0, 3, 0))
    out = dwlsmv_mi_table(par)
    C   = mt_cands(out, par.npar)
    nf  = nf + mt_chk("T5b all six paths and psi21, psi32 are candidates; psi31 (written) is not",
                      mt_candpos(C, 3, 1, 2) > 0 & mt_candpos(C, 3, 1, 3) > 0 & mt_candpos(C, 3, 2, 1) > 0 &
                      mt_candpos(C, 3, 2, 3) > 0 & mt_candpos(C, 3, 3, 1) > 0 & mt_candpos(C, 3, 3, 2) > 0 &
                      mt_candpos(C, 2, 2, 1) > 0 & mt_candpos(C, 2, 3, 2) > 0 & mt_candpos(C, 2, 3, 1) == 0)
    nf  = nf + mt_t8("T5b", par, mv)
    return(nf)
}

// T6: no candidates; the result equals the input in every field
real scalar mt_t6()
{
    struct dwlsmv_parmap scalar par, out
    real scalar nf

    nf  = 0
    par = mt_par6()
    nf  = nf + mt_run("T6", par, J(0, 3, 0), J(0, 3, 0))
    out = dwlsmv_mi_table(par)
    nf  = nf + mt_chk("T6 with no candidate the result equals the input in every field", mt_same(out, par))
    return(nf)
}


// ---- T11 (step-6 review, MI-R1/R2/R3): a negative fixed value is ACTIVE for the cycle and surface rules and is
// ---- never a candidate; a cycle through three active paths is found.
// a-d: 2 factors x 3 items, unit variance on both (mt_cfa). e: gamma fixed at -0.3 by hand (as T5d does at +0.3).
// f: four factors in a chain F2 <- F1, F3 <- F2, F4 <- F3.
real scalar mt_t11()
{
    struct dwlsmv_parmap  scalar par, par2
    struct dwlsmv_statmap vector mv
    real matrix E, own6, own12
    real scalar nf

    nf    = 0
    own6  = (1,1 \ 2,1 \ 3,1 \ 4,2 \ 5,2 \ 6,2)
    own12 = (1,1 \ 2,1 \ 3,1 \ 4,2 \ 5,2 \ 6,2 \ 7,3 \ 8,3 \ 9,3 \ 10,4 \ 11,4 \ 12,4)

    // (a) a cross loading fixed at -0.5 is not a candidate (MI-R2); the paths and psi21 are (no active psi, no active beta)
    E = mt_comp_load(6, 2, (own6 \ (1,2))) \ (3,1,2 \ 3,2,1) \ (2,2,1) \ mt_comp_resc(6, J(0, 2, 0))
    nf = nf + mt_chk("T11a the expected list has 5 loadings (not lambda 1,2), 2 paths, 1 psi, 15 rescov",
                     sum(E[., 1] :== 1) == 5 & sum(E[., 1] :== 3) == 2 & sum(E[., 1] :== 2) == 1 &
                     sum(E[., 1] :== 10) == 15)
    nf = nf + mt_do("T11a", mt_cfa(2, 3, "lambda F2 y1 fixed -0.5"), 6, 0, E, J(0, 3, 0))

    // (b) psi21 fixed at -0.3: not a candidate (MI-R2) and an ACTIVE psi, so both paths are blocked (MI-R1)
    E = mt_comp_load(6, 2, own6) \ mt_comp_resc(6, J(0, 2, 0))
    nf = nf + mt_do("T11b", mt_cfa(2, 3, "psi F2 F1 fixed -0.3"), 6, 0, E, J(0, 3, 0))

    // (c) beta21 fixed at -0.4: not a candidate (MI-R2); an ACTIVE beta, so beta12 closes a cycle and psi21 is blocked
    //     by the surface rule (MI-R1). The list is T4b's.
    nf = nf + mt_do("T11c", mt_cfa(2, 3, "beta F2 F1 fixed -0.4"), 6, 0, E, J(0, 3, 0))

    // (d) rescov y3 y2 fixed at -0.2: that pair is not a candidate (MI-R2); everything else is as in (a) without the loading
    E = mt_comp_load(6, 2, own6) \ (3,1,2 \ 3,2,1) \ (2,2,1) \ mt_comp_resc(6, (3,2))
    nf = nf + mt_chk("T11d the expected list has 6 loadings, 2 paths, 1 psi, 14 rescov (not 3,2)",
                     sum(E[., 1] :== 1) == 6 & sum(E[., 1] :== 3) == 2 & sum(E[., 1] :== 2) == 1 &
                     sum(E[., 1] :== 10) == 14)
    nf = nf + mt_do("T11d", mt_cfa(2, 3, "rescov y3 y2 fixed -0.2"), 6, 0, E, J(0, 3, 0))

    // (e) a gamma row fixed at -0.3 makes F2 endogenous (MI-R1): psi21 is not a candidate, both paths are (T5d at +0.3)
    mv   = mt_maps(6, 1)
    par  = dwls_identify(mt_cfa(2, 3, ("covariate x", "gamma F2 x free")), mv)
    par2 = mt_fixrow(par, 8, 2, 1, -0.3)
    E    = mt_comp_load(6, 2, own6) \ (3,1,2 \ 3,2,1) \ mt_comp_resc(6, J(0, 2, 0))
    nf   = nf + mt_run("T11e", par2, E, J(0, 3, 0))

    // (f) a chain of three active paths (MI-R3). 36 loadings; the paths left are the skip-level ones that close no cycle:
    //     (3,1), (4,1), (4,2); (1,2) (1,3) (1,4) (2,3) (2,4) (3,4) each close a cycle, (1,4) only through THREE paths.
    //     psi: F1 is exogenous, the others endogenous, so (3,2) (4,2) (4,3) only. 66 rescov.
    E = mt_comp_load(12, 4, own12) \ (3,3,1 \ 3,4,1 \ 3,4,2) \ (2,3,2 \ 2,4,2 \ 2,4,3) \ mt_comp_resc(12, J(0, 2, 0))
    nf = nf + mt_chk("T11f the expected list has 36 loadings, 3 paths, 3 psi, 66 rescov",
                     sum(E[., 1] :== 1) == 36 & sum(E[., 1] :== 3) == 3 & sum(E[., 1] :== 2) == 3 &
                     sum(E[., 1] :== 10) == 66 & rows(E) == 108)
    nf = nf + mt_do("T11f", mt_cfa(4, 3, ("beta F2 F1 free", "beta F3 F2 free", "beta F4 F3 free")), 12, 0, E, J(0, 3, 0))
    return(nf)
}

// ---- T10: refusals --------------------------------------------------------------------
// 1 two groups, 2 a ptype 5 row, 3 no threshold row, 4 npar wrong, 5 a ptype 7 row, 6 a ptype 6 row,
// 7 the argument sem of the wrong length (step 6)

void mt_err(real scalar which)
{
    struct dwlsmv_parmap scalar par, out

    par = mt_par6()
    if (which == 1) {
        par.grp[2] = 2
    }
    else if (which == 2) {
        par = mt_par((4 \ 4 \ 4 \ 4 \ 1 \ 1 \ 2 \ 10 \ 5),
                     (1 \ 1 \ 2 \ 2 \ 1 \ 2 \ 1 \ 2 \ 1),
                     (1 \ 2 \ 1 \ 2 \ 1 \ 1 \ 1 \ 1 \ 1),
                     (1 \ 1 \ 1 \ 1 \ 1 \ 1 \ 0 \ 1 \ 0),
                     (-0.5 \ 0.5 \ -0.5 \ 0.5 \ 0.7 \ 0.7 \ 1 \ 0 \ 0))
    }
    else if (which == 3) {
        par = mt_par((1 \ 1 \ 2 \ 10),
                     (1 \ 2 \ 1 \ 2),
                     (1 \ 1 \ 1 \ 1),
                     (1 \ 1 \ 0 \ 1),
                     (0.7 \ 0.7 \ 1 \ 0))
    }
    else if (which == 4) {
        par.npar = par.npar + 1
    }
    else if (which == 5) {
        par = mt_par((4 \ 4 \ 4 \ 4 \ 1 \ 1 \ 2 \ 10 \ 7),
                     (1 \ 1 \ 2 \ 2 \ 1 \ 2 \ 1 \ 2 \ 1),
                     (1 \ 2 \ 1 \ 2 \ 1 \ 1 \ 1 \ 1 \ 1),
                     (1 \ 1 \ 1 \ 1 \ 1 \ 1 \ 0 \ 1 \ 0),
                     (-0.5 \ 0.5 \ -0.5 \ 0.5 \ 0.7 \ 0.7 \ 1 \ 0 \ 0))
    }
    else if (which == 6) {
        par = mt_par((4 \ 4 \ 4 \ 4 \ 1 \ 1 \ 2 \ 10 \ 6),
                     (1 \ 1 \ 2 \ 2 \ 1 \ 2 \ 1 \ 2 \ 1),
                     (1 \ 2 \ 1 \ 2 \ 1 \ 1 \ 1 \ 1 \ 1),
                     (1 \ 1 \ 1 \ 1 \ 1 \ 1 \ 0 \ 1 \ 0),
                     (-0.5 \ 0.5 \ -0.5 \ 0.5 \ 0.7 \ 0.7 \ 1 \ 0 \ 1))
    }
    if (which == 7) {
        out = dwlsmv_mi_table(par, J(99, 1, 0))
        return
    }
    out = dwlsmv_mi_table(par)
}

end

* ---- run ---------------------------------------------------------------------------

local nfail 0

foreach t in t1 t2 t3 t4 t5 t6 t9 {
    local n 1
    capture noisily mata: st_local("n", strofreal(mt_`t'()))
    if _rc {
        display as error "test_mi_table: mt_`t' aborted at rc " _rc
    }
    local nfail = `nfail' + `n'
}


local n 1
capture noisily mata: st_local("n", strofreal(mt_t11()))
if _rc {
    display as error "test_mi_table: mt_t11 aborted at rc " _rc
}
local nfail = `nfail' + `n'

forvalues w = 1/7 {
    capture noisily mata: mt_err(`w')
    if _rc != 3498 {
        display as error "test_mi_table: FAIL (T10) error path `w': rc is " _rc ", wanted 3498"
        local nfail = `nfail' + 1
    }
    else {
        display as text "test_mi_table: ok   (T10) error path `w' is rc 3498"
    }
}

if `nfail' > 0 {
    display as error "test_mi_table: `nfail' failure(s)"
    exit 9
}
display as result "test_mi_table: pass -- T1 to T7 candidate sets and order, T8 extended columns (T2, T3, T5a, T5b), T9 controls, T10 seven refusals at rc 3498, T11 negative fixed values and a four-factor chain"
exit 0
