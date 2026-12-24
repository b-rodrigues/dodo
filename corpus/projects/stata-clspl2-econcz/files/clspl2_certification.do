* CERTIFICATION FILE for clspl2 2.1.0
* (reference values computed with pyclsp 5.1.0 at alpha = 1; the values of
* the first three models are those of pyclsp 5.0.0 to within 1e-15)
version 16.0
clear all
set more off

* ap_zd
matrix b1 = (10.0 \ 20.0 \ 15.0 \ 15.0)
quietly clspl2 ap, b(b1) m(2) p(2) zerodiagonal
matrix z_ref = (-1.666666666666667 \ 12.499999999999996 \ 17.5 \  ///
    1.6666666666666703)
assert mreldif(e(z), z_ref) < 1e-7
matrix zhat_ref = (-1.666666666666667 \ 12.499999999999996 \ 17.5 \  ///
    1.6666666666666703)
assert mreldif(e(zhat), zhat_ref) < 1e-7
assert e(rank) == 4
assert reldif(e(kappaA), 3.2255049266776945) < 1e-8
assert abs(e(residual) - 2.886751345948128) < 1e-7 * 2.886751345948128
assert "`e(step1)'" == "converged"
assert e(n_fixed) == 0

* ap_bounded
matrix b2 = (4.0 \ 6.0 \ 4.0 \ 3.0 \ 3.0 \ 4.0 \ 4.0 \ 1.4 \ 2.7)
mata: st_matrix("M2", I(12)[(1,7),.])
quietly clspl2 ap, b(b2) m(3) p(4) model(M2) lowerbound(0) upperbound(1.3)
matrix z_ref = (1.3 \ 0.29999999999999616 \ 1.2666666666666644 \  ///
    1.2666666666666666 \ 1.3 \ 1.3 \ 1.3 \ 1.3 \ 0.2666666666666707 \  ///
    1.2666666666666608 \ 1.3 \ 1.3)
assert mreldif(e(z), z_ref) < 1e-7
assert e(rank) == 8
assert reldif(e(kappaA), 4.541211137538452) < 1e-8
assert abs(e(residual) - 1.648231375343482) < 1e-7 * 1.648231375343482
assert "`e(step1)'" == "converged"
assert e(n_fixed) == 7

* general_signed
matrix b3 = (1.4215233046958706 \ 0.1676147113912871 \  ///
    0.05798804780838524 \ 1.4093200453609402)
matrix C3 = ( ///
    -1.2845077012756871, 0.48034489601636315, -0.5025179225702057, ///
    1.2962369708153316, -0.8684669668602986 \  ///
    1.6795007751046502, -0.2327994873325264, -0.06683461627538188, ///
    -0.4596174468805437, -0.15544917728804994 \  ///
    -0.28453330201297, 1.0313905113962327, 0.265905822844194, ///
    -0.0637040464640801, 0.003361841595721128 \  ///
    -0.6847318872758229, 1.898569382283777, 0.07304017675745032, ///
    1.3327682738044462, 0.21193392149368132)
matrix S3 = (1.0, 0.0 \ 0.0, 1.0 \ 0.0, 0.0 \ 0.0, 0.0)
quietly clspl2 general, b(b3) c(C3) s(S3) slacksign scale ///
    lowerbound(-0.5) upperbound(0.5)
matrix z_ref = (-0.49999999999999994 \ 0.1520844191000698 \ -0.5 \ 0.5 \  ///
    0.5 \ 0.24107251631707635 \ 1.316886277687979)
assert mreldif(e(z), z_ref) < 1e-7
assert e(rank) == 4
assert reldif(e(kappaA), 5.889919030598914) < 1e-8
assert abs(e(residual) - 0.08878129330834988) < 1e-7
assert "`e(step1)'" == "converged"
assert e(n_fixed) == 4

* sample (if and missing values select the rows)
clear
quietly set obs 4
generate double c4 = 1
generate double b4 = cond(_n <= 2, 1, 100)
quietly clspl2 general if _n <= 2, c(c4) b(b4)
assert e(N) == 2 & abs(el(e(x), 1, 1) - 1) < 1e-12
quietly replace b4 = . in 3/4
quietly clspl2 general, c(c4) b(b4)
assert e(N) == 2 & abs(el(e(x), 1, 1) - 1) < 1e-12
clear

* model_only (no rows of C)
matrix M5 = (1, 0 \ 0, 1)
matrix b5 = (1 \ 2)
quietly clspl2 general, model(M5) b(b5)
matrix x_ref = (1 \ 2)
assert mreldif(e(x), x_ref) < 1e-12
quietly estat corr
assert e(rmsa) == .
quietly estat ttest, samplesize(10) seed(1) partial simulate
assert mreldif(e(x), x_ref) < 1e-12

* one_row (corr refits an empty design) and one_column (bounded)
matrix C6 = (1, 2)
matrix b6 = (5)
quietly clspl2 general, c(C6) b(b6)
quietly estat corr
assert e(rmsa) == .
matrix C7 = (2 \ 2)
matrix b7 = (2 \ 2)
quietly clspl2 general, c(C7) b(b7) lowerbound(0)
assert abs(el(e(x), 1, 1) - 1) < 1e-12

* corr (the norm changes are vectors)
matrix C8 = (1, 2 \ 2, 1)
matrix b8 = (5 \ 4)
quietly clspl2 general, c(C8) b(b8)
quietly estat corr
assert colsof(e(rmsa_dx)) == 1 & rowsof(e(rmsa_dx)) == 2

* errors (an unknown option)
capture clspl2 general, c(C6) b(b6) auditbogus
assert _rc == 198
* 2.0.1: a surplus b() entry with zerodiagonal is an error
matrix b9 = (1 \ 1 \ 1 \ 1 \ 999)
capture clspl2 ap, b(b9) m(2) p(2) zerodiagonal
assert _rc == 503

* 2.0.1: estat corr refits with the condtolerance() of the fit
matrix C9 = (1, 0, 0 \ 0, 1e-8, 0 \ 0, 0, 1e-10)
matrix b10 = (1 \ 1 \ 1)
quietly clspl2 general, c(C9) b(b10) condtolerance(1e-6)
quietly estat corr
assert reldif(el(e(rmsa_dkappaA), 1, 1), 99) < 1e-8
assert abs(el(e(rmsa_dkappaA), 2, 1)) < 1e-8 &  ///
    abs(el(e(rmsa_dkappaA), 3, 1)) < 1e-8

* 2.0.1: the projector check is absolute (a relative 1e-5 accepted 0.999995)
matrix C10 = (1)
matrix b11 = (1)
matrix Z10 = (0.999995)
capture clspl2 general, c(C10) b(b11) z(Z10) tolerance(1e-12)
assert _rc == 503

* 2.0.1: a bounded fit does not depend on the units
matrix C11 = (1, 2, 0, 1, 3, 1 \ 0, 1, 1, 2, 1, 0 \  ///
    2, 0, 1, 1, 0, 1 \ 1, 1, 2, 0, 1, 2)
matrix b12 = C11 * (1 \ -1 \ 2 \ -0.5 \ 1 \ 0.3)
quietly clspl2 general, c(C11) b(b12) lowerbound(0)
matrix x_u = e(x)
foreach s in 1e-9 1e9 {
    matrix b13 = b12 * `s'
    quietly clspl2 general, c(C11) b(b13) lowerbound(0)
    matrix x_s = e(x) / `s'
    assert mreldif(x_s, x_u) < 1e-8
}

* 2.1.0: a small variable next to a large one is released in its own terms
* (2.0.1: zhat = (0, 1e15), rho = 1); the two blocks are solved apart
matrix C12 = I(2)
matrix b14 = (1 \ 1e15)
quietly clspl2 general, c(C12) b(b14) lowerbound(0 .) upperbound(2 .)
matrix x_ref = (1 \ 1e15)
assert mreldif(e(x), x_ref) < 1e-12 & mreldif(e(zhat), x_ref) < 1e-12
assert "`e(step1)'" == "converged" & "`e(final_status)'" == "optimal"
assert e(rho) < 1e-12

* 2.1.0: totals and a known diagonal (1e8, 1, 1, 1), bounds (0, 2e8)
* (2.0.1: the unit cells at 0, rho = 3)
matrix b15 = (1e8 \ 1 \ 1 \ 1 \ 1e8 \ 1 \ 1 \ 1 \ 1e8 \ 1 \ 1 \ 1)
mata: st_matrix("M15", I(16)[(1, 6, 11, 16), .])
quietly clspl2 ap, b(b15) m(4) p(4) model(M15) lowerbound(0) upperbound(2e8)
matrix x_ref = (1e8, 0, 0, 0 \ 0, 1, 0, 0 \ 0, 0, 1, 0 \ 0, 0, 0, 1)
mata: st_numscalar("err", max(abs(st_matrix("e(x)") -                       ///
                   st_matrix("x_ref")) :/ rowmax((abs(st_matrix("x_ref")),  ///
                   J(4,4,1)))))
assert err < 1e-6 & e(rho) < 1e-6
assert "`e(step1)'" == "converged"

* 2.1.0: row totals (1e8 + 1, 1e7), column totals (1, 1.1e8), x >= 0: every
* total is met in its own terms (2.0.1: the column total 1 fitted as 0)
matrix b16 = (100000001 \ 1e7 \ 1 \ 1.1e8)
quietly clspl2 ap, b(b16) m(2) p(2) lowerbound(0)
mata: x = st_matrix("e(x)"); st_numscalar("err", max(abs((rowsum(x) \      ///
      colsum(x)') - st_matrix("b16")) :/ st_matrix("b16")))
assert err < 1e-6 & "`e(polish)'" == "True" & "`e(final_status)'" == "optimal"

* 2.1.0: x + y = 0, y + z = 1, t = 1e8, x >= 0: every row is checked (2.0.1:
* the clipped anchor (0, 1/3, 2/3, 1e8), which misses the first row)
matrix C17 = (1, 1, 0, 0 \ 0, 1, 1, 0 \ 0, 0, 0, 1)
matrix b17 = (0 \ 1 \ 1e8)
quietly clspl2 general, c(C17) b(b17) lowerbound(0)
matrix x_ref = (0 \ 0 \ 1 \ 1e8)
assert mreldif(e(x), x_ref) < 1e-12
assert "`e(solver)'" != "none (anchor feasible)" & "`e(polish)'" == "True"

* 2.1.0: rows of 23 next to one of 8.2e15, also with a zero row appended
* (2.0.1: the clipped anchor (4.6, 4, 2.3, 2.3), "none (anchor feasible)")
matrix C18 = (1, 2, 1, 1, 0, 0, 0 \ 0, 2, 2, 2, 0, 0, 0 \ 0, 0, 0, 0, 1, 2, 2)
matrix b18 = (23 \ 23 \ 8246328410e6)
matrix x_ref = (7.5 \ 4 \ 3.75 \ 3.75)
quietly clspl2 general, c(C18) b(b18) lowerbound(. 0 0 0 0 0 0)              ///
    upperbound(. 4 . . . . .)
matrix x4 = e(x)
matrix x4 = x4[1..4, 1]
assert mreldif(x4, x_ref) < 1e-12 & "`e(final_status)'" == "optimal"
matrix C18 = C18 \ J(1, 7, 0)
matrix b18 = b18 \ 0
quietly clspl2 general, c(C18) b(b18) lowerbound(. 0 0 0 0 0 0)              ///
    upperbound(. 4 . . . . .)
matrix x4 = e(x)
matrix x4 = x4[1..4, 1]
assert mreldif(x4, x_ref) < 1e-12 & "`e(final_status)'" == "optimal"
assert rowsof(e(sv_discarded)) == 1 & el(e(sv_discarded), 1, 1) == 0

* 2.1.0: an inconsistent zero row adds b_i to rho, a zero column keeps 0
matrix C19 = (1, 1, 0, 0 \ 0, 0, 0, 0 \ 0, 0, 1, 0)
matrix b19 = (3 \ 2 \ 1e9)
quietly clspl2 general, c(C19) b(b19) lowerbound(0)
matrix x_ref = (1.5 \ 1.5 \ 1e9 \ 0)
assert mreldif(e(x), x_ref) < 1e-12 & e(rank) == 2
assert abs(e(rho) - 2) < 1e-12 & abs(e(residual) - 2) < 1e-12
* (the default cutoff counts the rows that are not exactly zero)
matrix C20 = (1, 0 \ 0, 2.3e-8 \ 0, 0)
matrix b20 = (1 \ 1 \ 0)
quietly clspl2 general, c(C20) b(b20)
assert e(rank) == 2 & reldif(el(e(x), 2, 1), 1 / 2.3e-8) < 1e-9

* 2.1.0: a note for rows that differ in scale by more than 1e12
tempfile lg
foreach big in 1e13 1e11 {
    matrix C21 = (1, `big' \ 1, 1)
    matrix b21 = C21 * (1 \ 1)
    quietly log using "`lg'", text replace name(chk)
    noisily clspl2 general, c(C21) b(b21)
    quietly log close chk
    mata: st_local("found", strofreal(any(strpos(cat("`lg'"),               ///
          "differ in scale"))))
    assert `found' == ("`big'" == "1e13")
}

* 2.1.0: range-safe norms and statistics (exactly equal entries: sd = 0)
matrix C22 = (1 \ 0)
foreach s in 1e-170 1e155 {
    matrix b22 = (`s' \ `s')
    quietly clspl2 general, c(C22) b(b22)
    assert reldif(e(rho), `s') < 1e-12 & reldif(e(residual), `s') < 1e-12
    matrix C23 = (`s', 2 * `s')
    matrix b23 = (`s')
    quietly clspl2 general, c(C23) b(b23) scale lowerbound(0)
    matrix x_ref = (0.5 \ 0.25)
    assert mreldif(e(x), x_ref) < 1e-12
}
matrix M24 = (1 \ 0 \ 0)
matrix b24 = J(3, 1, 0.1)
quietly clspl2 general, model(M24) b(b24)
assert e(nrmse) == . & e(nrmse_partial) == . & e(r2_partial) == .
matrix b24 = (0.75 \ 0.6 \ 0.5) * 7e307
quietly clspl2 general, model(M24) b(b24)
assert abs(e(r2_partial) + 18.263157894736842) < 1e-9

* 2.1.0: the right-tail p-value is P(T >= t), not 1 - P(T <= t)
matrix C25 = (1, 1, 1 \ 0.2, -0.1, -0.1)
matrix b25 = (3 \ 0.6)
quietly clspl2 general, c(C25) b(b25) lowerbound(0) upperbound(4) rcond(0.2)
mata: CLSP = CLSPL2(); CLSP.solve("", st_matrix("C25"), J(0,0,.), J(0,0,.),  ///
      st_matrix("b25"), ., ., ., ., ., 1, J(0,0,.), 0.2, ., ., ., ., 0, 4);  ///
      T = CLSP.ttest(1, 2000, 8); st_numscalar("pr", T.get("p_one_right"));  ///
      st_numscalar("pt", T.get("p_two_sided"))
assert pr > 0 & pr < 1e-20 & reldif(pt, 2 * pr) < 1e-9
mata: mata drop CLSP T x

* 2.1.0: near-equal columns 1 and 6 and x5 at its bound: the bounds of
* Step 2 are relaxed by 1e-10 times the size of each variable (at least
* that of the correction), as the solvers of pyclsp meet them (the exactly
* feasible point is zhat, objective 0.557); the objective of pyclsp 5.1.0
* is 0.0935942435168
matrix C26 = ( ///
    -0.741969662134379, -2.869942022614988, 0.37524254100552845, ///
    -0.7750566908269465, 1.4153575632783801, -0.7419696621488822 \ ///
    1.174423909942914, 1.2880655000223125, -0.5835881146409665, ///
    0.66906665378994, -1.8059453661398224, 1.1744239099314642 \ ///
    -1.1129796973984531, -0.2218444242755765, -1.74251333984986, ///
    1.0456019131155418, 1.465581463816146, -1.112979697400477 \ ///
    -0.6029957115375566, 0.6966606286022076, 1.035658814097594, ///
    0.8544780184133662, 0.9157246626129039, -0.6029957115441571 \ ///
    -0.14354514753494238, -0.4146175619282584, -1.1293449670256432, ///
    -2.22130300070139, 0.847034249411099, -0.14354514754175707)
matrix b26 = (0.04003122216483584 \ -0.2634391995388381 \ ///
    0.5092753047914088 \ 0.8258035897713099 \ -0.20300842542200964)
foreach k in 1 1e3 1e6 {
    matrix Ck = `k' * C26
    matrix bk = `k' * b26
    quietly clspl2 general, c(Ck) b(bk) lowerbound(-0.3) upperbound(0.9) ///
        rcond(1e-8)
    mata: st_numscalar("f", sum((st_matrix("e(z)") - ///
          st_matrix("e(zhat0)")):^2))
    assert f <= 0.0935942435168 * (1 + 1e-6)
    assert "`e(final_status)'" == "optimal"
}

* 2.1.0: lowerbound() and upperbound() keep the numbers as typed (numlist
* kept 13 significant digits: 1866501084.0716588 was 1866501084.072)
matrix Cn = (1, 1)
matrix bn = (1866501090)
quietly clspl2 general, c(Cn) b(bn) lowerbound(1866501084.0716588 0) ///
    upperbound(1866501084.0716588 .)
assert reldif(el(e(x_lb), 1, 1), 1866501084.0716588) == 0
assert reldif(el(e(x), 1, 1), 1866501084.0716588) < 1e-15

* 2.1.0: a variable at a bound of 0 that blocks the nearly null direction
* of two equal columns by rounding (x2 crossed by 1.1e-12 along a move of
* 0.57): the relaxed bounds of Step 2 have the floor of the correction s_d
* (with 1e-10·|zhat_j| = 0, z was zhat, objective 0.322); rclsp 3.1.0 and
* pyclsp 5.1.0 return (0.40116, 0, 0.40116), objective 2.7639665e-5
matrix C27 = (-0.9394498870912488, -2.6715277745974753, ///
    -0.9394498870797658 \ -0.0029270251363929375, 0.05948910985815512, ///
    -0.002927025143379559)
matrix M27 = (0.856625423354567, 0.44969353608038076, 0.856625423354567 \ ///
    -2.096799262219375, -0.7560242229941327, -2.096799262219375 \ ///
    -0.2881256138181449, 0.39994176047304647, -0.2881256138181449 \ ///
    -0.6080912822500857, 1.6833827282823632, -0.6080912822500857)
matrix b27 = (-0.7816750889223776 \ -0.003048134592661997 \ ///
    0.6592730824678189 \ -1.6615038571475917 \ -0.28879264883219 \ ///
    -0.5286097468909962)
quietly clspl2 cmls, c(C27) model(M27) b(b27) rcond(1e-4) lowerbound(0) ///
    upperbound(2)
mata: st_numscalar("f", sum((st_matrix("e(z)") - st_matrix("e(zhat0)")):^2))
assert f <= 2.7639665e-5 * (1 + 1e-6) & "`e(final_status)'" == "optimal"
assert reldif(el(e(z), 1, 1), 0.40116018747909) < 1e-6 & el(e(z), 2, 1) == 0

* 2.1.0: the same with a signed slack at 0 (rows met to 8e-10 by pyclsp and
* rclsp, objective 1.8153e-6; was zhat, objective 0.385)
matrix C28 = (0.5318129826636029, 0.5318129826562948 \ ///
    0.5476554572817647, 0.5476554572798166)
matrix S28 = (1, 0 \ 0, -1)
matrix b28 = (-0.0014911728173524672 \ -0.001535594196639014)
quietly clspl2 general, c(C28) slackvars(S28) b(b28) slacksign ///
    lowerbound(. -0.2) upperbound(1.25 .)
mata: st_numscalar("f", sum((st_matrix("e(z)") - st_matrix("e(zhat0)")):^2))
assert f <= 1.8153035e-6 * (1 + 1e-6) & "`e(final_status)'" == "optimal"
assert reldif(el(e(x), 1, 1), -0.00140197105560) < 1e-6

* 2.1.0: bounds of 1e19 at full precision (%25.17g gave the next double)
quietly clspl2 general, c(Cn) b(bn) lowerbound(1.2345678901234567e+19 0) ///
    upperbound(1.2345678901234567e+19 .)
assert el(e(x_lb), 1, 1) == 1.2345678901234567e+19
assert el(e(x), 1, 1) == 1.2345678901234567e+19

* 2.1.0: e(seed) keeps all its digits (it was 1.23e+08, read back as
* 123000000 by a later estat ttest)
quietly clspl2 general, c(Cn) b(bn)
assert "`e(seed)'" == "123456789"
quietly estat ttest, samplesize(10) seed(987654321)
assert "`e(seed)'" == "987654321"

di as res _n "clspl2: all certification checks passed"
