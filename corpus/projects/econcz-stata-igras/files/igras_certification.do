* CERTIFICATION FILE for igras 1.0.4
* (run in an empty session and a scratch directory with igras and stock
* tmpinvi on the adopath)
version 16.0
clear
set more off
display c(stata_version)
which igras
which igras_balance
which tmpinvi
which tmpinv
which tmpinvl2
matrix A1 = (4,-1,3 \ 1,-5,-2)
matrix rownames A1 = first second
matrix colnames A1 = a b c
matrix B1 = (8,-.25,6 \ .5,-5,-4)
matrix A2 = (4,-1,3 \ 1,5,-2)
matrix B2 = (8,-.25,6 \ .5,5,-4)
matrix A3 = (1,0,2 \ 3,4,0)
matrix B3 = (2,0,2 \ 3,12,0)
matrix A4 = A1'
matrix B4 = B1'
forvalues i=1/4 {
	matrix br = B`i'*J(colsof(B`i'),1,1)
	matrix bc = J(1,rowsof(B`i'),1)*B`i'
	matrix original = A`i'
	igras_balance A`i', brow(br) bcol(bc) tol(1e-12)
	matrix H = r(X)
	local rn : rowfullnames H
	local cn : colfullnames H
	local rows : rowfullnames original
	local cols : colfullnames original
	assert "`rn'"=="`rows'" & "`cn'"=="`cols'"
	matrix D = H - B`i'
	matrix R = H*J(colsof(H),1,1)-br
	matrix C = J(1,rowsof(H),1)*H-bc
	scalar cell = 0
	scalar gap = 0
	* the tolerance is relative to the largest of 1, the target and the cells
	forvalues j=1/`=rowsof(D)' {
		scalar size = max(1,abs(br[`j',1]))
		forvalues k=1/`=colsof(D)' {
			scalar size = max(size,abs(H[`j',`k']))
			scalar cell = max(cell,abs(D[`j',`k']))
		}
		assert abs(R[`j',1])<=1e-12*size
		scalar gap = max(gap,abs(R[`j',1]))
	}
	forvalues k=1/`=colsof(D)' {
		scalar size = max(1,abs(bc[1,`k']))
		forvalues j=1/`=rowsof(D)' {
			scalar size = max(size,abs(H[`j',`k']))
		}
		assert abs(C[1,`k'])<=1e-12*size
		scalar gap = max(gap,abs(C[1,`k']))
	}
	display "FIXTURE `i' " %23.16e cell " " %23.16e gap " " %23.16e ///
		r(error) " " r(iterations)
	assert cell<2e-11 & r(error)<=1e-12 & mreldif(A`i',original)==0
}
matrix tiny = (1e-14)
matrix zero = (0)
capture igras_balance tiny, brow(zero) bcol(zero)
assert _rc==459
igras_balance zero, brow(tiny) bcol(tiny)
assert r(iterations)==0
matrix br = (13.75\-8.5)
matrix bc = (8.5,-5.25,2)
igras_balance B1, brow(br) bcol(bc)
assert r(iterations)==0 & r(seed_error)==0
capture igras_balance A1, brow(br) bcol(bc) iter(1)
assert _rc==430
capture igras_balance A1, brow(br) bcol(bc) upper(7)
assert _rc==459
capture igras_balance A1, brow(br) bcol(bc) tol(0)
assert _rc==198
capture igras_balance A1, brow(br) bcol(bc) iter(0)
assert _rc==198
matrix bad = (8.5,-5,2)
capture igras_balance A1, brow(br) bcol(bad)
assert _rc==459
matrix bad = (8.5,.,2)
capture igras_balance A1, brow(br) bcol(bad)
assert _rc==504
matrix bad = (1,2)
capture igras_balance A1, brow(br) bcol(bad)
assert _rc==503
matrix bad = A1
matrix bad[1,1] = .
capture igras_balance bad, brow(br) bcol(bc)
assert _rc==504
matrix A = (1e200,-1e-200)
matrix bc = (1,-1)
igras_balance A, brow(zero) bcol(bc)
assert r(error)<1e-12
matrix br = (4\15)
matrix bc = (5,12,2)
igras_balance A3, brow(br) bcol(bc) lower(. . . . 12 .) ///
	upper(. . . . 12 .) tol(1e-12)
assert el(r(X),2,2)==12 & mreldif(r(X),B3)<1e-11

* Cancellation: small cells, transposition, and subtraction of fixed cells.
foreach L in 36028797018963968 1.6069380442589903e60 {
	matrix A = (`L',5,-`L' \ -`L',-5,`L')
	matrix br = (8\-8)
	matrix bc = (0,0,0)
	local b `L' . -`L' -`L' . `L'
	igras_balance A, brow(br) bcol(bc) lower(`b') upper(`b')
	assert r(iterations)==1 & r(seed_error)==.375 & r(error)<=1e-12
	assert abs(el(r(X),1,2)-8)<1e-13 & abs(el(r(X),2,2)+8)<1e-13
	matrix A = (`L',1,-`L',-.5 \ -`L',-1,`L',.5)
	matrix br = (-.5\.5)
	matrix bc = (0,0,0,0)
	local b `L' . -`L' . -`L' . `L' .
	igras_balance A, brow(br) bcol(bc) lower(`b') upper(`b')
	assert r(iterations)==1 & r(seed_error)==1
	assert abs(el(r(X),1,2)-.5)<1e-14 & abs(el(r(X),1,4)+1)<1e-14
	matrix A = (`L',1,-`L' \ -`L',-1,`L')'
	matrix br = (0\0\0)
	matrix bc = (1,-1)
	igras_balance A, brow(br) bcol(bc)
	assert r(iterations)==0 & r(error)==0
	matrix br = (`L')
	matrix A = (`L',1,-1)
	igras_balance A, brow(br) bcol(A) lower(`L' 1 .) upper(`L' 1 .)
	assert r(iterations)==0 & r(error)==0
	matrix A = (`L',1)
	igras_balance A, brow(br) bcol(A)
	assert r(row_error)==1 & r(error)==1/`L'
}
matrix br = (2^55)
matrix A = (2^55,1)
capture igras_balance A, brow(br) bcol(A) tol(1e-18)
assert _rc==459

* The zero column must not undo an exact row solution or create a cycle.
matrix A = (150000 \ -150000)
matrix br = (300000 \ -300000)
matrix bc = (0)
igras_balance A, brow(br) bcol(bc) iter(1)
assert r(iterations)==1 & r(error)==0 & mreldif(r(X),br)==0
matrix A = (524288 \ -524288)
matrix br = (1048575.9999999999 \ -1048575.9999999999)
igras_balance A, brow(br) bcol(bc) iter(1)
assert r(iterations)==1 & r(error)==0 & mreldif(r(X),br)==0

* The positive mass and a naive partial sum both exceed double range.
local v 6.7413492557336847e307
matrix br = (`v')
matrix half = (br[1,1]/2)
foreach row in "`v',`v',`v',-`v',-`v'" "-`v',-`v',`v',`v',`v'" {
	matrix A = (`row')
	igras_balance A, brow(br) bcol(A)
	assert r(iterations)==0 & r(error)==0
	matrix bc = A/2
	igras_balance A, brow(half) bcol(bc) iter(1)
	assert r(iterations)==1 & r(error)==0 & mreldif(r(X),bc)==0
}
* A finite answer can require a multiplier of 2^1025.
local tiny 1.1125369292536007e-308
matrix A = J(2,2,`tiny')
matrix br = (8,8)
matrix expected = J(2,2,4)
igras_balance A, brow(br) bcol(br) iter(1)
assert r(error)==0 & mreldif(r(X),expected)==0
matrix A = J(2,2,-4)
matrix br = (-2*`tiny',-2*`tiny')
igras_balance A, brow(br) bcol(br) iter(1)
assert r(error)==0 & el(r(X),1,1)==-`tiny' & el(r(X),2,2)==-`tiny'
* A redundant 1/4 multiplier would erase the smallest positive cell.
scalar sub = `tiny'/2251799813685248
matrix A = (4,sub,-sub,0 \ 0,0,0,1 \ 0,0,0,2)
matrix br = (1,2,3)
matrix bc = (1,sub,-sub,5)
igras_balance A, brow(br) bcol(bc) iter(1)
assert sub>0 & r(error)==0 & el(r(X),1,2)==sub & el(r(X),1,3)==-sub

* Shared zero margin, transpose and a cycle with no singleton edges.
matrix A = (300000,-1200000 \ -600000,0)
matrix br = (0,-600000)
matrix expected = (600000,-600000 \ -600000,0)
* Below the spacing of the cells only the exact table passes.
igras_balance A, brow(br) bcol(br) tol(1e-17) iter(1)
assert r(iterations)==1 & r(error)==0 & mreldif(r(X),expected)==0
igras_balance A, brow(br) bcol(br)
assert mreldif(r(X),expected)<=1e-9
matrix A = A'
igras_balance A, brow(br) bcol(br) tol(1e-17)
assert r(error)==0 & mreldif(r(X),expected)==0

* The tolerance is relative to the free cells of a margin, at any scale.
matrix U = (.5,-.5 \ .5,14)
matrix expected = (1,-1 \ 1,7)
foreach s in 1 2097152 33554432 -2097152 {
	matrix A = `s'*U
	matrix br = (0,8*`s')
	matrix bc = (2*`s',6*`s')
	igras_balance A, brow(br) bcol(bc)
	matrix X = r(X)/`s'
	assert mreldif(X,expected)<=1e-9 & r(error)<=1e-10
	if `s'==1 local sweeps = r(iterations)
	assert r(iterations)==`sweeps'
	if `s'==2097152 matrix X21 = X
	if `s'==33554432 assert mreldif(X,X21)==0
}
* Fixed cells are constants and do not loosen the test.
matrix A = (1099511627776,5,-1099511627776)
matrix br = (8)
matrix bc = (1099511627776,8,-1099511627776)
igras_balance A, brow(br) bcol(bc) lower(1099511627776 . -1099511627776) ///
	upper(1099511627776 . -1099511627776)
assert r(iterations)==1 & r(seed_error)==.375 & el(r(X),1,2)==8
matrix A = (74954.5,74954.5,-599636 \ 74954,74954,-599632)
matrix br = (0,0)
matrix bc = (299817,299817,-599634)
matrix expected = (149909,149909,-299818 \ 149908,149908,-299816)
igras_balance A, brow(br) bcol(bc) iter(1)
assert r(error)==0 & mreldif(r(X),expected)==0
foreach sign in 1 -1 {
	scalar s = `sign'*sub
	matrix A = (4*`sign',s \ s,0)
	matrix br = (2*s,s)
	igras_balance A, brow(br) bcol(br) iter(1)
	assert el(r(X),1,1)==s & el(r(X),1,2)==s & el(r(X),2,1)==s
}
matrix A = (4,sub,-sub \ 0,-sub,sub)
matrix br = (1,0)
matrix bc = (1,0,0)
igras_balance A, brow(br) bcol(bc) iter(1)
assert r(error)==0 & el(r(X),1,2)==sub & el(r(X),2,2)==-sub

* The exact gap exceeds 2^-33 by just 2^-87; the reported gap rounds down.
matrix A = (2^(-33)+2^(-33)/4503599627370496)
matrix b = (3*2^(-33)/4503599627370496/4)
local tol 1.1641532182693481e-10
igras_balance A, brow(b) bcol(b) tol(`tol')
assert r(seed_error)==2^(-33) & r(iterations)==1 & r(error)==0
capture igras_balance A, brow(A) bcol(b) tol(`tol')
assert _rc==459
local bound 1.1641532182693484e-10
capture igras_balance A, brow(b) bcol(b) tol(`tol') lower(`bound') ///
	upper(`bound')
assert _rc==459
* A rounded product can also hide a strict violation: 5 * double(.3) < 1.5.
matrix A = (-3.5)
matrix b = (-5)
igras_balance A, brow(b) bcol(b) tol(.3)
assert r(iterations)==1 & r(seed_error)==.3
matrix A = (5.5)
matrix b = (5)
igras_balance A, brow(b) bcol(b) tol(.1)
assert r(iterations)==0
* Nonunit scale, below-one cutoff: an exact tie and a quarter-ULP excess.
matrix br = (19\-19)
matrix bc = (0,0,0)
matrix A = (19,19/34359738368,0 \ -19,-19/34359738368,0)
igras_balance A, brow(br) bcol(bc) tol(2.9103830456733704e-11)
assert r(iterations)==0
matrix A[1,3] = 1/34359738368/1125899906842624
matrix A[2,3] = -A[1,3]
igras_balance A, brow(br) bcol(bc) tol(2.9103830456733704e-11)
assert r(iterations)==1 & r(seed_error)==1/34359738368
* Exact equality must pass without rounding the option or taking a sweep.
matrix A = (65.000000000000924\-65.000000000000924)
matrix br = (65\-65)
matrix bc = (0)
igras_balance A, brow(br) bcol(bc) tol(1.4210854715202004e-14)
assert r(iterations)==0

* A failed new estimation must not leave the old result or current stock fit.
clear
set obs 2
generate double p1 = 1
generate double p2 = 1
matrix b = (4,4)
foreach engine in l2 python {
	local opts `engine' brow(b) bcol(b) ival(p1 p2) r(1) alpha(1)
	quietly igras full, `opts'
	assert abs(el(e(X),1,1)-2)<1e-12
	capture igras full, `opts' grasiterations(0)
	assert _rc==198
	local stored : e(matrices)
	assert "`e(cmd)'`stored'"==""
	capture igras full, `opts' get(a b c)
	assert _rc==198
	local stored : e(matrices)
	assert "`e(cmd)'`stored'"==""
	capture confirm variable a
	assert _rc==111
	quietly igras full, `opts' grastol(.09999999999999)
	assert e(gras_iterations)>0 & abs(el(e(X),1,1)-2)<1e-12
}

* Analytic full fit: two unknowns with opposite signs, all-negative column.
clear
set obs 2
generate double p1 = cond(_n==1,2.59,.)
generate double p2 = cond(_n==1,-2.53,-4.91)
generate double p3 = cond(_n==1,3.59,.)
matrix br = (8.9\-6.2)
matrix bc = (5.4,-6,3.3)
matrix expected_seed = (4,-1.21,5\1.1,-5,-2)
matrix expected = (4.4,-1,5.5\1,-5,-2.2)
foreach engine in l2 python {
	local opts `engine' brow(br) bcol(bc) ival(p1 p2 p3) r(1) alpha(1)
	quietly tmpinvi full, `opts'
	matrix S = e(X)
	igras_balance S, brow(br) bcol(bc) tolerance(1e-12)
	matrix H = r(X)
	quietly igras full, `opts' grastolerance(1e-12) grasiterations(1000) ///
		get(y`engine') double
	assert mreldif(S,e(X_seed))<1e-12 & mreldif(H,e(X))<1e-12
	mkmat y`engine'1 y`engine'2 y`engine'3, matrix(Y)
	assert mreldif(Y,e(X))==0 & e(gras_error)<=1e-12 & e(gras_iterations)>0
	matrix D = Y - expected
	matrix E = S - expected_seed
	matrix R = Y*J(3,1,1)-br
	matrix C = J(1,2,1)*Y-bc
	scalar seederr = 0
	scalar cell = 0
	forvalues j=1/2 {
		assert abs(R[`j',1])<=1e-12*abs(br[`j',1])
		forvalues k=1/3 {
			assert abs(C[1,`k'])<=1e-12*abs(bc[1,`k'])
			scalar seederr = max(seederr,abs(E[`j',`k']))
			scalar cell = max(cell,abs(D[`j',`k']))
		}
	}
	assert seederr<1e-10 & cell<1e-10
	display "ANALYTIC `engine' " %15.8e seederr " " %15.8e cell " " %15.8e ///
		e(gras_error)
}
clear
set obs 5
generate double rv = cond(_n==2,6.6,-6.2)
generate double p1 = cond(_n==2,4,1)
generate double p2 = cond(_n==2,-1,-5)
generate double p3 = cond(_n==2,3,.)
matrix bc = (5.4,-6.1,1.1)
foreach engine in l2 python {
	foreach model in "full" "3 3" {
		local spec `model' if _n!=3 in 2/4, brow(rv) bcol(bc) ///
			ival(p1 p2 p3) `engine'
		quietly tmpinvi `spec'
		matrix S = e(X)
		scalar residual = e(check_residual)
		igras_balance S if _n!=3 in 2/4, brow(rv) bcol(bc) tol(1e-12)
		matrix H = r(X)
		quietly igras `spec' grastol(1e-12) get(p1 p2 p3) update double
		assert mreldif(S,e(X_seed))<1e-11 & mreldif(H,e(X))<1e-11
		assert e(gras_iterations)>0 & e(gras_converged)==1 & ///
			e(gras_error)<=1e-12
		assert e(check_residual)==residual & e(sample)==inlist(_n,2,4)
		assert p3==3 & p1==4 in 2
		assert abs(p3-el(H,2,3))<1e-10 in 4
		assert missing(p3) if !e(sample)
		quietly igras
		if "`model'"!="full" quietly igras, reduced(1)
		assert mreldif(H,e(X))<1e-11 & mreldif(S,e(X_seed))<1e-11
		assert "`e(cmd)'"=="igras" & e(gras_error)<=1e-12
		assert e(sample)==inlist(_n,2,4)
		quietly replace p3=. in 4
		display "INTEGRATION `engine' `model' passed"
	}
	quietly replace p3=-2 in 4
	quietly igras `spec' get(g`engine') double
	mkmat g`engine'1 g`engine'2 g`engine'3 if e(sample), matrix(G)
	assert mreldif(G,e(X))<1e-14
	capture igras `spec' grasiterations(1) get(fail)
	assert _rc==430
	capture confirm variable fail1
	assert _rc==111
	quietly replace p3=. in 4
}
clear
set obs 4
generate double t = 1
generate byte group = ceil(_n/2)
matrix d = (1\1\1\1)
matrix c = (1.5\1\.75\.75)
generate double prior = cond(_n==1,.,.4)
forvalues j=2/4 {
	generate double prior`j' = .
}
scalar lo = ".25 0 0 0 0 0 0 0 0 0 0 0 0 0 0 0"
scalar hi = ".25 . . . . . . . . . . . . . . ."
foreach engine in l2 python {
	quietly igras full, `engine' brow(d) bcol(c) ival(prior*) ilower(lo) ///
		iupper(hi)
	assert el(e(X),1,1)==.25 & e(gras_error)<=1e-10
	quietly igras full, `engine' brow(d) bcol(c) lower(0) exactdiagonal
	forvalues i=1/4 {
		assert el(e(X),`i',`i')==0
	}
	quietly bysort group: igras full, brow(t) bcol(t) `engine' ///
		get(y`engine') double
	assert abs(y`engine'1-.5)<1e-12 & abs(y`engine'2-.5)<1e-12
	assert e(sample)==(group==2)
	quietly replace y`engine'1=-9
	quietly igras full if group==1, brow(t) bcol(t) `engine' ///
		get(y`engine') replace
	assert abs(y`engine'1-cond(group==1,.5,-9))<1e-10
}
foreach opt in symmetric i(2) j(2) slackvars(t) z(d) grastol(0) grasiter(0) {
	capture igras full, l2 brow(d) bcol(c) `opt'
	assert _rc==198
}
* A finite replacement must be rejected even when e(X) has no missings.
program define igras_cert_flag, eclass
	tempname mask
	matrix `mask' = e(replaced)
	matrix `mask'[1,1] = 1
	ereturn matrix replaced = `mask'
end
capture igras full, l2 brow(d) bcol(c) postestimation(igras_cert_flag) get(bad)
assert _rc==459
capture confirm variable bad1
assert _rc==111
program drop igras_cert_flag
quietly igras full, alpha(1) brow(total) bcol(t) ///
	preestimation(generate double total=1) get(out)
assert "`e(seed_cmd)'"=="tmpinvl2" & e(gras_iterations)==0
capture confirm variable total
assert _rc==111
* Balancing uses the controls seen by the solver even when a hook edits them.
program define igras_cert_targets
	replace t = 2
	matrix changed = (2,2,2,2)
end
matrix changed = (1,1,1,1)
quietly igras full, l2 brow(t) bcol(changed) ///
	postestimation(igras_cert_targets) get(snap) double
assert el(changed,1,1)==2 & t==1
assert e(gras_iterations)==0 & abs(snap1-.25)<1e-12
program drop igras_cert_targets

* Multiple blocks: postestimation sees each seed model, GRAS only the last
* table.
forvalues j=1/4 {
	generate double soft`j' = cond(_n==1,.4,.)
}
foreach engine in l2 python {
	local opts `engine' brow(d) bcol(d) ival(soft*) r(1) alpha(1)
	quietly tmpinvi 3 3, `opts'
	matrix S = e(X)
	igras_balance S, brow(d) bcol(d)
	matrix H = r(X)
	scalar calls = 0
	quietly igras 3 3, `opts' postestimation(scalar calls=calls+1) loop
	assert calls==`e(model_n)' & calls>1 & e(gras_iterations)>0
	assert mreldif(S,e(X_seed))<1e-12 & mreldif(H,e(X))<1e-12
	quietly igras, `engine' reduced(1)
	assert mreldif(S,e(X_seed))<1e-12 & mreldif(H,e(X))<1e-12
	assert e(sample)==1
	display "MULTIBLOCK `engine' passed"
}
* Pure GRAS: noimpute balances the complete table in ival() without tmpinvi.
clear
input double(a1 a2 a3 w)
4 -1 3 1
1 -5 -2 1
9 9 9 0
end
matrix pr = (13.75 \ -8.5)
matrix pc = (8.5,-5.25,2)
matrix A = (4,-1,3 \ 1,-5,-2)
matrix W = (8,-.25,6 \ .5,-5,-4)
igras_balance A, brow(pr) bcol(pc) tolerance(1e-12)
matrix H = r(X)
igras full if w, noimpute brow(pr) bcol(pc) ival(a1-a3) grastol(1e-12) ///
	get(b) double
assert mreldif(e(X),H)==0 & mreldif(e(X_seed),A)==0 & mreldif(e(X),W)<1e-10
assert "`e(seed_cmd)'"=="none" & "`e(cmd)'"=="igras" & e(sample)==(w==1)
assert b1==el(H,_n,1) if w
assert b1==. if !w
igras
assert mreldif(e(X),H)==0 & mreldif(e(X_seed),A)==0
foreach opt in reduced(1) l2 python {
	capture igras, `opt'
	assert _rc==198
}
foreach opt in l2 python r(1) alpha(1) i(1) j(1) update ///
	preestimation(display) postestimation(display) {
	capture igras full if w, noimpute brow(pr) bcol(pc) ival(a1-a3) `opt'
	assert _rc==198 & "`e(cmd)'"==""
}
capture igras 3 3 if w, noimpute brow(pr) bcol(pc) ival(a1-a3)
assert _rc==198
capture igras full if w, noimpute brow(pr) bcol(pc)
assert _rc==198
* A command with noimpute is never a replay of older results.
igras full if w, noimpute brow(pr) bcol(pc) ival(a1-a3)
capture igras, noimpute ival(a1-a3)
assert _rc==198 & "`e(cmd)'"==""
* Existing values cannot survive in the export of a pure table.
generate double q1 = 99 in 1
capture igras full if w, noimpute brow(pr) bcol(pc) ival(a1-a3) get(q) update
assert _rc==198 & q1[1]==99
drop q1
* i(1) and j(1) stay neutral with imputation; other values are refused.
capture igras full if w, brow(pr) bcol(pc) ival(a1-a3) i(2)
assert _rc==198
* An accepted table that misses a small target by its own size is announced.
matrix small = (1e9,-1e9+.0625 \ -1e9,1e9-.0625)
matrix sr = (-.01 \ .01)
matrix sz = (0 \ 0)
tempfile warnlog
foreach t in 1e-10 1e-12 {
	log using "`warnlog'", text replace name(missed)
	igras_balance small, brow(sr) bcol(sz) tolerance(`t')
	matrix H = r(X)
	scalar k = r(iterations)
	scalar gap = r(row_error)
	log close missed
	mata: st_numscalar("hit", ///
		any(strpos(cat("`warnlog'"),"misses its target"):>0))
	if "`t'"=="1e-10" assert hit & k==0 & mreldif(H,small)==0
	else assert !hit & gap<1e-6
}
replace a2 = . in 1
capture igras full if w, noimpute brow(pr) bcol(pc) ival(a1-a3)
assert _rc==416
display "iGRAS certification passed"
