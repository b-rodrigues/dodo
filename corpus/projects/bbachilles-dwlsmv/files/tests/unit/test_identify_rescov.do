*! dwls_identify and the residual-covariance directive 'rescov <y> <y>' (ptype 10): table
*! structure (theta order, lower-triangle spelling, last block), the refusals, and the rank
*! path (P9 refused with a null direction naming the rescovs, P2 and P3 admitted).
*!
*! Executed under StataMP 18 on 2026-11-23: S1-S5, RK1-RK3, R1-R8 and R6ctl pass. S1-S5
*! moved from the rank-bypassed seam (dwlsmv_identify(..., 0), removed with Module 5) to
*! dwls_identify(); S6 and G1 went with the seam (package section 11 step 4, condition 3).
*!
*! Every case now goes through dwls_identify() and its full rank check (dwls_delta() accepts
*! ptype 10 since Module 5; dwls_identify() has no bypass). S1-S5 therefore also establish that
*! the model each one builds is admitted by the rank check. Each was checked by hand against
*! the block lemma (derivation @sec-rescov RC3.1: rank(Delta) = T + |free rescov| + rank of the
*! structural columns on the rows outside the free rescovs; RC3.2 for one factor):
*!   S1, S2  one factor, 4 binary indicators, rescov (y3,y1): the graph of the other pairs is
*!           K4 minus an edge, connected and non-bipartite, so full rank at every point.
*!   S3      one factor, 5 binary indicators, free (y4,y2) and (y3,y1), fixed (y2,y1): a fixed
*!           rescov is not in R, so its pair stays in the graph; K5 minus two disjoint edges
*!           contains a triangle and is connected, full rank. (The 4-indicator version of this
*!           case, free (y4,y2) and (y3,y1), leaves the 4-cycle y1-y2-y3-y4, which is bipartite:
*!           deficiency 1, P9's shape. It was changed to 5 indicators for that reason.)
*!   S3b     one factor, 5 binary indicators, free (y4,y1) and (y3,y2), written in that
*!           order: the block is row-major, (3,2) before (4,1) (step 6, review gap B1).
*!   S4      two factors of three indicators, psi F2 F1 free, rescov (y5,y2): P4's argument, the
*!           within-factor rows give the 6 loadings, the cross rows give psi21 at psi21 = 0.
*!   S5      conditional, 4 indicators, gamma, kappa y3, rescov (y3,y1): the correlation rows give
*!           the 4 loadings (K4 minus an edge), the slope rows give gamma and kappa.
*! The rank check may replace starts with its theta(2) point, so no case asserts the value of a
*! lambda, beta or psi row. Values asserted are thresholds, fixed rows and rescov rows, which
*! theta(2) never moves (derivation RC2.4); RK3 asserts only that a psi start moved.
*!
*! RK1 (P9, prereg-p9.md): one factor, four indicators with four categories, rescovs (y2,y1)
*! and (y4,y3) free. 18 free parameters against 18 statistics, so the count passes and the rank
*! fails by one at every point. dwls_identify() must abort with rc 3498 exactly, the message
*! must name a rescov in the null direction, and it must not carry the reference-value text
*! ("stayed at"), which is for ptypes 5-7 only.
*!
*! SPDX-License-Identifier: GPL-3.0-or-later
*! SPDX-FileCopyrightText: 2026 Erik Ruzek

version 16
clear all
set more off
set linesize 255

local srcs : dir "src/mata" files "*.mata"
local srcs : list clean srcs
local types dwlsmv_types.mata
local srcs : list srcs - types
local load src/mata/dwlsmv_types.mata
foreach f of local srcs {
    local load `load' src/mata/`f'
}
foreach f of local load {
    quietly do "`f'"
}

mata:

string scalar tr_join(string rowvector lines)
{
    string scalar s
    real scalar i

    s = ""
    for (i = 1; i <= cols(lines); i++) {
        s = s + lines[i] + char(10)
    }
    return(s)
}

string scalar tr_slurp(string scalar path)
{
    real scalar fh
    string scalar line, out

    fh  = fopen(path, "r")
    out = ""
    while ((line = fget(fh)) != J(0, 0, "")) {
        out = out + line + char(10)
    }
    fclose(fh)
    return(out)
}

// 1 if the log file at path contains pat, else 0.
real scalar tr_has(string scalar path, string scalar pat)
{
    return(strpos(tr_slurp(path), pat) > 0)
}

// One failure counted, and printed, when the condition is false.
real scalar tr_chk(real scalar ok, string scalar msg)
{
    if (!ok) {
        printf("{err}test_identify_rescov: %s\n", msg)
        return(1)
    }
    return(0)
}

string scalar tr_show(real colvector a)
{
    if (rows(a) == 0) {
        return("(empty)")
    }
    return(invtokens(strofreal(a')))
}

// Whole-vector equality; a different length is a difference, not an error.
real scalar tr_eqv(real colvector a, real colvector b)
{
    if (rows(a) != rows(b)) {
        return(0)
    }
    if (rows(a) == 0) {
        return(1)
    }
    return(all(a :== b))
}

real scalar tr_eqs(string colvector a, string colvector b)
{
    if (rows(a) != rows(b)) {
        return(0)
    }
    if (rows(a) == 0) {
        return(1)
    }
    return(all(a :== b))
}

// Whole-vector check with the two vectors printed on a difference.
real scalar tr_cmpv(real colvector got, real colvector want, string scalar lab)
{
    if (tr_eqv(got, want)) {
        return(0)
    }
    return(tr_chk(0, lab + ": got (" + tr_show(got) + "), wanted (" + tr_show(want) + ")"))
}

// The first n rows of two tables agree in every field. Values are compared only where the
// rank check cannot have moved them: thresholds, rescov rows and fixed rows (theta(2) shifts
// free lambda, beta and psi entries only).
real scalar tr_samerows(struct dwlsmv_parmap scalar a, struct dwlsmv_parmap scalar b,
                        real scalar n, string scalar lab)
{
    real scalar nf
    real colvector ix

    nf = 0
    nf = nf + tr_cmpv(a.ptype[1::n], b.ptype[1::n], lab + " ptype")
    nf = nf + tr_cmpv(a.row[1::n],   b.row[1::n],   lab + " row")
    nf = nf + tr_cmpv(a.col[1::n],   b.col[1::n],   lab + " col")
    nf = nf + tr_cmpv(a.free[1::n],  b.free[1::n],  lab + " free")
    nf = nf + tr_cmpv(a.fidx[1::n],  b.fidx[1::n],  lab + " fidx")
    nf = nf + tr_cmpv(a.grp[1::n],   b.grp[1::n],   lab + " grp")
    nf = nf + tr_chk(tr_eqs(a.name[1::n], b.name[1::n]), lab + ": names differ")
    ix = selectindex((a.ptype[1::n] :== 4) :| (a.ptype[1::n] :== 10) :| (a.free[1::n] :== 0))
    nf = nf + tr_chk(rows(ix) > 0, lab + ": no row whose value is comparable")
    if (rows(ix) > 0) {
        nf = nf + tr_cmpv(a.value[ix], b.value[ix], lab + " value (thresholds, rescov, fixed)")
    }
    return(nf)
}

// One factor, four binary indicators, unit variance; extra lines appended.
string scalar tr_spec4(string rowvector extra)
{
    string rowvector base

    base = ("factor F", "ind y1 y2 y3 y4",
            "lambda F y1 free", "lambda F y2 free", "lambda F y3 free", "lambda F y4 free",
            "metric unitvariance F")
    if (cols(extra) == 0) {
        return(tr_join(base))
    }
    return(tr_join((base, extra)))
}

// One factor, five indicators, unit variance; extra lines appended.
string scalar tr_spec5(string rowvector extra)
{
    string rowvector base

    base = ("factor F", "ind y1 y2 y3 y4 y5",
            "lambda F y1 free", "lambda F y2 free", "lambda F y3 free", "lambda F y4 free",
            "lambda F y5 free", "metric unitvariance F")
    if (cols(extra) == 0) {
        return(tr_join(base))
    }
    return(tr_join((base, extra)))
}

// One factor, three binary indicators (df 0 before any rescov).
string scalar tr_spec3(string rowvector extra)
{
    string rowvector base

    base = ("factor F", "ind y1 y2 y3",
            "lambda F y1 free", "lambda F y2 free", "lambda F y3 free",
            "metric unitvariance F")
    if (cols(extra) == 0) {
        return(tr_join(base))
    }
    return(tr_join((base, extra)))
}

// Two factors, three indicators each, unit variance on both; extra lines appended.
string scalar tr_spec6(string rowvector extra)
{
    string rowvector base

    base = ("factor F1 F2", "ind y1 y2 y3 y4 y5 y6",
            "lambda F1 y1 free", "lambda F1 y2 free", "lambda F1 y3 free",
            "lambda F2 y4 free", "lambda F2 y5 free", "lambda F2 y6 free",
            "metric unitvariance F1", "metric unitvariance F2")
    if (cols(extra) == 0) {
        return(tr_join(base))
    }
    return(tr_join((base, extra)))
}

// Two factors, two indicators each, unit variance on both (P3's base); extra lines appended.
string scalar tr_spec22(string rowvector extra)
{
    string rowvector base

    base = ("factor F1 F2", "ind y1 y2 y3 y4",
            "lambda F1 y1 free", "lambda F1 y2 free",
            "lambda F2 y3 free", "lambda F2 y4 free",
            "metric unitvariance F1", "metric unitvariance F2")
    if (cols(extra) == 0) {
        return(tr_join(base))
    }
    return(tr_join((base, extra)))
}

struct dwlsmv_statmap scalar tr_bin(real scalar p)
{
    return(dwlsmv_statmap_build(J(p, 1, 2)))
}

// ---- S1: the P2 shape; the rescov row is appended and nothing moves ------------------

real scalar tr_S1()
{
    struct dwlsmv_parmap scalar p0, p1
    real scalar nf, n

    nf = 0
    p0 = dwls_identify(tr_spec4(J(1, 0, "")), tr_bin(4))
    p1 = dwls_identify(tr_spec4(("rescov y3 y1 free")), tr_bin(4))
    n  = p1.nall

    nf = nf + tr_chk(p1.nall == p0.nall + 1, "S1: nall " + strofreal(p1.nall) +
                     ", wanted " + strofreal(p0.nall + 1))
    nf = nf + tr_chk(p1.npar == p0.npar + 1, "S1: npar " + strofreal(p1.npar) +
                     ", wanted " + strofreal(p0.npar + 1))
    nf = nf + tr_chk(p1.ptype[n] == 10, "S1: last row ptype " + strofreal(p1.ptype[n]))
    nf = nf + tr_chk(p1.row[n] == 3 & p1.col[n] == 1,
                     "S1: last row is (" + strofreal(p1.row[n]) + "," + strofreal(p1.col[n]) +
                     "), wanted (3,1)")
    nf = nf + tr_chk(p1.free[n] == 1, "S1: last row not free")
    nf = nf + tr_chk(p1.value[n] == 0, "S1: default start is " + strofreal(p1.value[n]))
    nf = nf + tr_chk(p1.name[n] == "rescov[y3,y1]", "S1: last row named " + p1.name[n])
    nf = nf + tr_chk(p1.fidx[n] == p1.npar, "S1: last row fidx " + strofreal(p1.fidx[n]) +
                     ", wanted npar " + strofreal(p1.npar))
    nf = nf + tr_chk(p1.grp[n] == 1, "S1: last row grp " + strofreal(p1.grp[n]))
    nf = nf + tr_chk(sum(p1.ptype :== 10) == 1, "S1: more than one ptype 10 row")
    nf = nf + tr_samerows(p1, p0, p0.nall, "S1 non-rescov rows")
    return(nf)
}

// ---- S2: both spellings give one table -------------------------------------------------

real scalar tr_S2()
{
    struct dwlsmv_parmap scalar pa, pb
    real scalar nf

    nf = 0
    pa = dwls_identify(tr_spec4(("rescov y3 y1 free")), tr_bin(4))
    pb = dwls_identify(tr_spec4(("rescov y1 y3 free")), tr_bin(4))
    nf = nf + tr_chk(pa.nall == pb.nall & pa.npar == pb.npar, "S2: counts differ between spellings")
    if (pa.nall == pb.nall) {
        nf = nf + tr_samerows(pa, pb, pa.nall, "S2 spellings")
    }
    return(nf)
}

// ---- S3: theta order does not follow the text order ----------------------------------
// Five indicators: with four, free (y4,y2) and (y3,y1) leave a bipartite graph and the
// rank check would (rightly) refuse the model.

real scalar tr_S3()
{
    struct dwlsmv_parmap scalar p
    real scalar nf, n
    real colvector ix

    nf = 0
    p  = dwls_identify(tr_spec5(("rescov y4 y2 free 0.2", "rescov y2 y1 fixed 0.1",
                                 "rescov y3 y1 free")), tr_bin(5))
    n  = p.nall
    ix = selectindex(p.ptype :== 10)
    nf = nf + tr_cmpv(ix, (n - 2 \ n - 1 \ n), "S3 rescov row positions (the last three)")
    if (rows(ix) == 3) {
        nf = nf + tr_cmpv(p.row[ix], (2 \ 3 \ 4), "S3 row")
        nf = nf + tr_cmpv(p.col[ix], (1 \ 1 \ 2), "S3 col")
        nf = nf + tr_cmpv(p.free[ix], (0 \ 1 \ 1), "S3 free")
        nf = nf + tr_cmpv(p.value[ix], (0.1 \ 0 \ 0.2), "S3 value")
        nf = nf + tr_cmpv(p.fidx[ix], (0 \ p.npar - 1 \ p.npar), "S3 fidx")
        nf = nf + tr_chk(tr_eqs(p.name[ix], ("rescov[y2,y1]" \ "rescov[y3,y1]" \ "rescov[y4,y2]")),
                         "S3: names " + invtokens(p.name[ix]'))
    }
    return(nf)
}

// ---- S3b: the rescov block is row-major in (row, col), not column-major ----------------
// Added at step 6 (review gap B1): in S3 and P4-P6 the two orders coincide. Pairs (4,1) and
// (3,2): row-major gives (3,2) then (4,1), column-major (4,1) then (3,2). Written in the
// column-major order, so text order cannot pass for row-major. One factor, 5 binary
// indicators, two disjoint free pairs: K5 minus two disjoint edges, full rank (as S3).

real scalar tr_S3b()
{
    struct dwlsmv_parmap scalar p
    real scalar nf, n
    real colvector ix

    nf = 0
    p  = dwls_identify(tr_spec5(("rescov y1 y4 free", "rescov y2 y3 free")), tr_bin(5))
    n  = p.nall
    ix = selectindex(p.ptype :== 10)
    nf = nf + tr_cmpv(ix, (n - 1 \ n), "S3b rescov row positions (the last two)")
    if (rows(ix) == 2) {
        nf = nf + tr_cmpv(p.row[ix], (3 \ 4), "S3b row")
        nf = nf + tr_cmpv(p.col[ix], (2 \ 1), "S3b col")
        nf = nf + tr_cmpv(p.fidx[ix], (p.npar - 1 \ p.npar), "S3b fidx")
        nf = nf + tr_chk(tr_eqs(p.name[ix], ("rescov[y3,y2]" \ "rescov[y4,y1]")),
                         "S3b: names " + invtokens(p.name[ix]'))
    }
    return(nf)
}

// ---- S4: two factors; rescov after the psi rows, and last ----------------------------

real scalar tr_S4()
{
    struct dwlsmv_parmap scalar p
    real scalar nf, n
    real colvector ix2

    nf = 0
    p  = dwls_identify(tr_spec6(("psi F2 F1 free", "rescov y5 y2 free")),
                       dwlsmv_statmap_build(J(6, 1, 3)))
    n  = p.nall
    ix2 = selectindex(p.ptype :== 2)
    nf = nf + tr_chk(rows(ix2) == 3, "S4: " + strofreal(rows(ix2)) + " psi rows, wanted 3")
    nf = nf + tr_chk(p.ptype[n] == 10, "S4: last row ptype " + strofreal(p.ptype[n]))
    nf = nf + tr_chk(p.row[n] == 5 & p.col[n] == 2, "S4: last row is (" + strofreal(p.row[n]) +
                     "," + strofreal(p.col[n]) + "), wanted (5,2)")
    nf = nf + tr_chk(p.name[n] == "rescov[y5,y2]", "S4: last row named " + p.name[n])
    nf = nf + tr_chk(p.free[n] == 1 & p.fidx[n] == p.npar, "S4: rescov is not the last free parameter")
    if (rows(ix2) > 0) {
        nf = nf + tr_chk(max(ix2) < n, "S4: a psi row sits after the rescov row")
    }
    nf = nf + tr_chk(sum(p.ptype :== 10) == 1, "S4: more than one ptype 10 row")
    return(nf)
}

// ---- S5: conditional mode; rescov after gamma, kappa and psi ---------------------------

real scalar tr_S5()
{
    struct dwlsmv_parmap scalar p
    real scalar nf, n
    real colvector ix

    nf = 0
    p  = dwls_identify(tr_spec4(("covariate x", "gamma F x free", "kappa y3 x free 0.1",
                                 "rescov y3 y1 free")),
                       dwlsmv_statmap_build((3 \ 3 \ 2 \ 2), 1))
    n  = p.nall
    nf = nf + tr_chk(p.ptype[n] == 10, "S5: last row ptype " + strofreal(p.ptype[n]))
    nf = nf + tr_chk(p.name[n] == "rescov[y3,y1]", "S5: last row named " + p.name[n])
    nf = nf + tr_chk(sum(p.ptype :== 10) == 1, "S5: more than one ptype 10 row")
    nf = nf + tr_chk(sum(p.ptype :== 8) == 1 & sum(p.ptype :== 9) == 1,
                     "S5: gamma or kappa row count is not 1")
    ix = selectindex((p.ptype :== 2) :| (p.ptype :== 8) :| (p.ptype :== 9))
    nf = nf + tr_chk(rows(ix) > 0, "S5: no psi, gamma or kappa row")
    if (rows(ix) > 0) {
        nf = nf + tr_chk(max(ix) < n, "S5: a psi, gamma or kappa row sits after the rescov row")
    }
    nf = nf + tr_chk(p.fidx[n] == p.npar, "S5: rescov is not the last free parameter")
    return(nf)
}

// ---- RK2: P2 (one factor, four indicators, one rescov) is admitted -----------------------
// Derivation RC3.3: G_N = K4 minus an edge contains a triangle; identified, df 1, passes at
// theta(0). Three categories per item as in the preregistration: 8 tau, 4 lambda, 1 rescov.

real scalar tr_RK2()
{
    struct dwlsmv_parmap scalar p
    real scalar nf, n
    real colvector fr, tau

    nf = 0
    p  = dwls_identify(tr_spec4(("rescov y2 y1 free")), dwlsmv_statmap_build(J(4, 1, 3)))
    n  = p.nall
    nf = nf + tr_chk(p.npar == 13, "RK2: npar " + strofreal(p.npar) + ", wanted 13")
    fr = selectindex(p.free)
    nf = nf + tr_cmpv(p.ptype[fr], (J(8, 1, 4) \ J(4, 1, 1) \ 10), "RK2 ptype of the free rows in theta order")
    nf = nf + tr_cmpv(p.fidx[fr], (1::13), "RK2 fidx of the free rows")
    nf = nf + tr_chk(p.ptype[n] == 10 & p.row[n] == 2 & p.col[n] == 1 & p.free[n] == 1,
                     "RK2: last row is not the free rescov (2,1)")
    nf = nf + tr_chk(p.name[n] == "rescov[y2,y1]", "RK2: last row named " + p.name[n])
    nf = nf + tr_chk(p.fidx[n] == 13, "RK2: rescov fidx " + strofreal(p.fidx[n]) + ", wanted 13")
    nf = nf + tr_chk(p.value[n] == 0, "RK2: rescov start " + strofreal(p.value[n]))
    tau = selectindex(p.ptype :== 4)
    nf = nf + tr_cmpv(p.value[tau], J(8, 1, 0), "RK2 threshold starts")
    return(nf)
}

// ---- RK3: P3 (two factors of two indicators, psi F2 F1 free, rescov y3 y1) is admitted -----
// Derivation RC3.3: rank deficient by 2 at theta(0) (psi21 = 0 removes the loadings from the
// cross rows), full rank wherever all loadings and psi21 are nonzero, so it passes at theta(2)
// only, and theta(2) then becomes the start. df 0: 8 tau, 4 lambda, psi21, rescov = 14 free
// against 8 + 6 = 14 statistics. The table is admitted; a thresholds and rescov start are
// never moved (RC2.4); the psi21 start is moved off its default 0, by at most 0.05.

real scalar tr_RK3()
{
    struct dwlsmv_parmap scalar p
    real scalar nf, n, ip
    real colvector fr, tau

    nf = 0
    p  = dwls_identify(tr_spec22(("psi F2 F1 free", "rescov y3 y1 free")),
                       dwlsmv_statmap_build(J(4, 1, 3)))
    n  = p.nall
    nf = nf + tr_chk(p.npar == 14, "RK3: npar " + strofreal(p.npar) + ", wanted 14")
    fr = selectindex(p.free)
    nf = nf + tr_cmpv(p.ptype[fr], (J(8, 1, 4) \ J(4, 1, 1) \ 2 \ 10), "RK3 ptype of the free rows in theta order")
    nf = nf + tr_cmpv(p.fidx[fr], (1::14), "RK3 fidx of the free rows")
    nf = nf + tr_chk(p.ptype[n] == 10 & p.row[n] == 3 & p.col[n] == 1 & p.free[n] == 1,
                     "RK3: last row is not the free rescov (3,1)")
    nf = nf + tr_chk(p.name[n] == "rescov[y3,y1]", "RK3: last row named " + p.name[n])
    nf = nf + tr_chk(p.value[n] == 0, "RK3: rescov start moved to " + strofreal(p.value[n]))
    tau = selectindex(p.ptype :== 4)
    nf = nf + tr_cmpv(p.value[tau], J(8, 1, 0), "RK3 threshold starts")
    ip = selectindex((p.ptype :== 2) :& (p.free :== 1))
    nf = nf + tr_chk(rows(ip) == 1, "RK3: not exactly one free psi row")
    if (rows(ip) == 1) {
        nf = nf + tr_chk(p.value[ip] != 0 & abs(p.value[ip]) <= 0.05,
                         "RK3: free psi start is " + strofreal(p.value[ip]) +
                         ", wanted nonzero (theta(2)) within 0.05")
    }
    return(nf)
}

// ---- Refusals: each id builds its text and calls dwls_identify() ----------------------

string scalar tr_groups_text(real scalar where)
{
    string rowvector g1, g2

    g1 = ("group 1", "factor F", "ind y1 y2")
    if (where == 1) {
        g1 = (g1, "rescov y2 y1 free")
    }
    g1 = (g1, "lambda F y1 fixed 0.7", "lambda F y2 fixed 0.7", "metric unitvariance F")
    g2 = ("group 2", "factor F", "ind y1 y2")
    if (where == 2) {
        g2 = (g2, "rescov y2 y1 free")
    }
    g2 = (g2, "lambda F y1 free", "lambda F y2 free", "psi F F fixed 1", "alpha F free",
          "tie tau 1 y1 1 tau 2 y1 1", "tie tau 1 y1 2 tau 2 y1 2",
          "tie tau 1 y2 1 tau 2 y2 1", "tie tau 1 y2 2 tau 2 y2 2")
    return(tr_join(("groups 2", g1, g2)))
}

void tr_ref(string scalar id)
{
    struct dwlsmv_statmap vector m
    struct dwlsmv_stage1 vector st
    struct dwlsmv_parmap scalar p
    real scalar g

    if (id == "R7" | id == "R7b") {
        m  = dwlsmv_statmap(1, 2)
        st = dwlsmv_stage1(1, 2)
        for (g = 1; g <= 2; g++) {
            m[g]      = dwlsmv_statmap_build(J(2, 1, 3))
            st[g].map = m[g]
            st[g].s   = J(m[g].D, 1, 0.3)
        }
        p = dwls_identify(tr_groups_text((id == "R7" ? 2 : 1)), m, st)
        return
    }
    if (id == "R1") {
        p = dwls_identify(tr_spec4(("rescov y2 y2 free")), tr_bin(4))
    }
    else if (id == "R2") {
        p = dwls_identify(tr_spec4(("rescov y3 y1 free", "rescov y3 y1 free")), tr_bin(4))
    }
    else if (id == "R3") {
        p = dwls_identify(tr_spec4(("rescov y3 y1 free", "rescov y1 y3 fixed 0")), tr_bin(4))
    }
    else if (id == "R4") {
        p = dwls_identify(tr_spec4(("rescov y9 y1 free")), tr_bin(4))
    }
    else if (id == "R4b") {
        p = dwls_identify(tr_spec4(("rescov F y1 free")), tr_bin(4))
    }
    else if (id == "R5") {
        p = dwls_identify(tr_spec4(("rescov y1 y2")), tr_bin(4))
    }
    else if (id == "R6") {
        p = dwls_identify(tr_spec3(("rescov y2 y1 free")), tr_bin(3))
    }
    else if (id == "R6ctl") {
        p = dwls_identify(tr_spec3(J(1, 0, "")), tr_bin(3))
    }
    else if (id == "R8") {
        p = dwls_identify(tr_spec4(("theta y1 y2 free")), tr_bin(4))
    }
    else if (id == "RK1") {
        // P9: four categories per item (prereg-p9.md), rescovs (y2,y1) and (y4,y3)
        p = dwls_identify(tr_spec4(("rescov y2 y1 free", "rescov y4 y3 free")),
                          dwlsmv_statmap_build(J(4, 1, 4)))
    }
    else {
        _error("test_identify_rescov: unknown refusal id")
    }
}
end

local nfail 0

// ---- structure cases and the admitted rank-path cases ------------------------------------
foreach c in S1 S2 S3 S3b S4 S5 RK2 RK3 {
    capture noisily mata: st_local("nc", strofreal(tr_`c'()))
    if _rc {
        display as error "`c': aborted, rc " _rc
        local ++nfail
    }
    else {
        display "`c': `nc' failure(s)"
        local nfail = `nfail' + `nc'
    }
}

// ---- refusals: rc exactly 3498 and the _error text in the log ---------------------------
local msg_R1  "names one indicator twice"
local msg_R2  "a parameter is named twice"
local msg_R3  "a parameter is named twice"
local msg_R4  "undeclared indicator in a rescov directive"
local msg_R4b "undeclared indicator in a rescov directive"
local msg_R5  "a parameter directive is incomplete"
local msg_R6  "more free parameters than sample statistics"
local msg_R7  "rescov is not supported with groups"
local msg_R7b "rescov is not supported with groups"
local msg_R8  "unrecognized directive"

foreach c in R1 R2 R3 R4 R4b R5 R6 R7 R7b R8 {
    tempfile lg
    quietly log using "`lg'", text replace name(trr)
    capture noisily mata: tr_ref("`c'")
    local rc = _rc
    quietly log close trr
    local want "`msg_`c''"
    mata: st_local("has", strofreal(tr_has(st_local("lg"), st_local("want"))))
    display "`c': rc `rc', message found `has' (want rc 3498, message found 1)"
    if `rc' != 3498 | `has' != 1 {
        display as error "`c': rc `rc' message found `has'"
        local ++nfail
    }
}

// ---- R6 negative control: the same text without the rescov line is not refused on count --
tempfile lg
quietly log using "`lg'", text replace name(trr)
capture noisily mata: tr_ref("R6ctl")
local rc = _rc
quietly log close trr
mata: st_local("has", strofreal(tr_has(st_local("lg"), "more free parameters than sample statistics")))
display "R6ctl: rc `rc', count message found `has' (want rc 0, message found 0)"
if `rc' != 0 | `has' != 0 {
    display as error "R6ctl: rc `rc' count message found `has'"
    local ++nfail
}

// ---- RK1: P9 passes the count and fails the rank --------------------------------------
// Wanted: rc 3498 exactly; the rank-deficiency message (not the count message); the printed
// null direction names both rescovs (derived null vector, theta(2) normalised: lambda
// components about 0.35, rescov components about 0.5, printed above 0.1); the applied-reader
// text for "no reference-value hint" is present; the reference-value line ("stayed at") is absent.
tempfile lg
quietly log using "`lg'", text replace name(trr)
capture noisily mata: tr_ref("RK1")
local rc = _rc
quietly log close trr
mata: st_local("hdef",  strofreal(tr_has(st_local("lg"), "Delta is rank deficient")))
mata: st_local("hcnt",  strofreal(tr_has(st_local("lg"), "more free parameters than sample statistics")))
mata: st_local("hr21",  strofreal(tr_has(st_local("lg"), "rescov[y2,y1]")))
mata: st_local("hr43",  strofreal(tr_has(st_local("lg"), "rescov[y4,y3]")))
mata: st_local("hart",  strofreal(tr_has(st_local("lg"), "The problem remained when the starting values were changed")))
mata: st_local("hstay", strofreal(tr_has(st_local("lg"), "stayed at")))
display "RK1: rc `rc', rank-deficient `hdef', count message `hcnt', rescov[y2,y1] `hr21', rescov[y4,y3] `hr43', no-hint text `hart', stayed-at `hstay'"
display "RK1: want rc 3498, 1, 0, 1, 1, 1, 0"
if `rc' != 3498 | `hdef' != 1 | `hcnt' != 0 | `hr21' != 1 | `hr43' != 1 | `hart' != 1 | `hstay' != 0 {
    display as error "RK1: rc `rc' deficient `hdef' count `hcnt' r21 `hr21' r43 `hr43' hint-free text `hart' stayed-at `hstay'"
    local ++nfail
}

if `nfail' {
    display as error "test_identify_rescov: `nfail' failure(s)"
    exit 9
}
display "test_identify_rescov: pass"
