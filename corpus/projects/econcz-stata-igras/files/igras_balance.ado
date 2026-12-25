*! version 1.0.4  19dec2026  I I Bolotov
program define igras_balance, rclass
	version 16.0
	/*
		igras_balance balances a complete, finite, signed matrix to row and
		column totals by generalized RAS (GRAS; Temurshoev, Miller and
		Bouwmeester, 2013): in each row and column, positive cells are
		multiplied and negative cells divided by one factor, so that zeros
		and signs are kept. Equal finite bounds and an exact zero diagonal fix
		cells; other bounds are checked, never clipped. A row or column is
		accepted when its unrounded gap is at most tolerance() times the
		largest of 1, its target and its largest free cell.

		Author: Ilya Bolotov, MBA, Ph.D.
		Date: 19 December 2026
	*/
	syntax name(name=seed) [if] [in], BROW(string) BCOL(string)            ///
		[TOLerance(string) ITERations(integer 1000) EXACTdiagonal          ///
		 LOWERbound(string) UPPERbound(string)]
	confirm matrix `seed'
	// A real-valued syntax option would round the user's decimal macro.
	if `"`tolerance'"'=="" local tolerance 1e-10
	confirm number `tolerance'
	if !inrange(`iterations',1,2147483647) | real("`tolerance'")<=0 | ///
		real("`tolerance'")>=1 {
		di as err "GRAS requires positive iterations() and " ///
			"tolerance() in (0,1)"
		exit 198
	}
	tempname browmat bcolmat x info
	foreach side in row col {
		capture confirm matrix `b`side''
		if !_rc {
			matrix `b`side'mat' = `b`side''
		}
		else {
			quietly mkmat `b`side'' `if' `in', matrix(`b`side'mat')
		}
		if min(rowsof(`b`side'mat'), colsof(`b`side'mat')) != 1 error 503
	}
	// Expand numlist ranges without rounding literal double-precision bounds.
	foreach side in lowerbound upperbound {
		local numbers
		foreach token of local `side' {
			if real("`token'")<. | ustrregexm("`token'","^\.[a-z]?$") {
				local numbers `numbers' `token'
			}
			else {
				numlist "`token'", miss
				local numbers `numbers' `r(numlist)'
			}
		}
		local `side' `numbers'
	}
	matrix `x' = `seed'
	mata: _igras_fit("`x'", "`browmat'", "`bcolmat'", "`info'", ///
		strtoreal(st_local("tolerance")), `iterations', "`exactdiagonal'"!="")
	matrix colnames `info' = converged iterations seed_error row_error ///
		col_error error
	local j 0
	foreach s in converged iterations seed_error row_error col_error error {
		local ++j
		return scalar `s' = el(`info',1,`j')
	}
	return matrix info = `info'
	return matrix X = `x'
end

version 16.0
mata:
mata set matastrict on

// Terms of |gap| - tol*scale when the two rounded values tie. Dekker's
// split gives the exact product as hi + lo. Powers of two protect both
// the split and its low part at the limits of the double exponent range.
real rowvector _igras_boundary(real rowvector parts, real scalar tol,
                               real scalar scale)
{
	real scalar up, a, b, t, ah, al, bh, bl, hi, lo, p128, p256
	if (scale==1) return((parts,-tol))
	// Mata's ^ can round even integer powers of two. Scaling must be exact.
	t = 4294967296 * 4294967296
	p128 = t*t
	p256 = p128*p128
	up = tol*scale<1
	a = tol * (up ? p256 : p128)
	b = scale / (up ? p128 : p256)
	t = 134217729*a
	ah = t-(t-a); al = a-ah
	t = 134217729*b
	bh = t-(t-b); bl = b-bh
	hi = a*b
	lo = (((ah*bh-hi)+ah*bl)+al*bh)+al*bl
	if (up) return((parts:*p128,-hi,-lo))
	return((parts,-hi*p128,-lo*p128))
}

// Grow a FastTwoSum expansion for each row. Neither a fixed precision
// accumulator nor subtraction after rounding the sum protects every gap.
real colvector _igras_rowsum(real matrix a, | real scalar tol,
                             real colvector scale, real colvector ok)
{
	real colvector totals
	real rowvector parts, boundary, v
	real scalar row, col, n, j, i, x, y, tmp, hi, lo, cutoff, wide, left, right
	totals = J(rows(a),1,0)
	if (args()==4) ok = J(rows(a),1,1)
	parts = J(1,cols(a),0)
	for (row=1; row<=rows(a); row++) {
		n = 0
		// Near the exponent limit consume the opposite sign first. This
		// avoids overflowing before cancellation and preserves tiny tails.
		wide = max(abs(a[row,.]))>8.452712498170644e270
		if (wide) {
			v = a[row,.]
			v = (select(v,v:>=0),select(v,v:<0))
			left = 1; right = cols(a)
		}
		for (col=1; col<=cols(a); col++) {
			if (!wide) x = a[row,col]
			else if (n ? parts[n]>0 : 0) x = v[right--]
			else x = v[left++]
			if (x==0) continue
			j = 0
			for (i=1; i<=n; i++) {
				y = parts[i]
				if (abs(x)<abs(y)) {
					tmp = x; x = y; y = tmp
				}
				hi = x+y
				if (missing(hi)) exit(504)
				lo = y-(hi-x)
				if (lo!=0) parts[++j] = lo
				x = hi
			}
			n = j
			if (x!=0) parts[++n] = x
		}
		if (!n) continue
		hi = parts[n]
		for (i=n-1; i>=1; i--) {
			x = hi
			hi = x+parts[i]
			lo = parts[i]-(hi-x)
			if (lo!=0) {
				// A smaller part can break a half-way tie.
				if (i>1) {
					if (sign(lo)==sign(parts[i-1]) & (hi+2*lo)-hi==2*lo)
						hi = hi+2*lo
				}
				break
			}
		}
		totals[row] = hi
		if (args()==4) {
			// Rounding is monotone. Only ties require the unrounded terms.
			cutoff = tol*scale[row]
			ok[row] = abs(hi)<cutoff
			if (abs(hi)==cutoff) {
				boundary = _igras_boundary(sign(hi):*parts[1..n],tol,
				                           scale[row])
				ok[row] = _igras_rowsum(boundary)<=0
			}
		}
	}
	return(totals)
}

// Adapted from the native tmpinv_gras prototype. Check support even if
// the seed is already within tolerance (a tiny positive is not a zero).
void _igras_support(real colvector p, real colvector n, real colvector b)
{
	if (hasmissing((p,n,b))) exit(504)
	if (any(((p:==0) :& (b:>=0) :& ((n:>0) :| (b:>0))) :|
	        ((n:==0) :& (b:<=0) :& ((p:>0) :| (b:<0))))) {
		errprintf("GRAS: residual target incompatible with " +
		          "free-cell signs or zeros\n")
		exit(459)
	}
}

// A single square root preserves exact products like 300000*1200000.
// Normalize extreme operands independently in exact steps of 2^512.
real scalar _igras_geomean(real scalar p, real scalar n)
{
	real scalar i, k, step, g
	real rowvector x
	if (p<=0 | n<=0 | hasmissing((p,n))) exit(459)
	if (min((p,n))>=1e-132 & max((p,n))<=1e132) return(sqrt(p*n))
	step = 1.3407807929942597e154
	x = (p,n)
	k = 0
	for (i=1; i<=2; i++) {
		while (x[i]>1e132) {
			x[i] = x[i]/step
			k++
		}
		while (x[i]<1e-132) {
			x[i] = x[i]*step
			k--
		}
	}
	g = sqrt(x[1]*x[2])
	for (i=1; i<=abs(k); i++) g = k>0 ? g*sqrt(step) : g/sqrt(step)
	return(g)
}

real scalar _igras_factor(real scalar p, real scalar n, real scalar b)
{
	real scalar s, g, t, h, z
	if (n==0) return(b/p)
	g = _igras_geomean(p,n)
	s = max((g,b))
	t = b/s
	z = g/s
	h = (sqrt(t*t + 4*(z*z))+t)/2
	// Form the positive mass first unless near the exponent limits.
	if (s>8.452712498170644e270 | s<1/8.452712498170644e270) return((s/p)*h)
	return((s*h)/p)
}

void _igras_project(real matrix P, real matrix N, real colvector b,
                    real colvector active, real colvector count)
{
	real scalar i, g, u, v, p, n, a, high, low, step
	real rowvector pos, neg
	// Exact binary powers 2^512 and 2^1000, written as round-trip decimals.
	step = 1.3407807929942597e154
	for (i=1; i<=rows(P); i++) {
		if (!active[i] | count[i]==0) continue
		if (count[i]==1) {
			// Cancel the ratio before rounding or overflowing it.
			P[i,.] = (P[i,.]:>0) :* b[i]
			N[i,.] = (N[i,.]:>0) :* (-b[i])
			continue
		}
		if (count[i]==2 & b[i]==0) {
			// Both magnitudes are the same geometric mean.
			g = _igras_geomean(max(P[i,.]),max(N[i,.]))
			P[i,.] = (P[i,.]:>0) :* g
			N[i,.] = (N[i,.]:>0) :* g
			continue
		}
		// Solve the reciprocal equation for a negative target. Opposite
		// margins then have exactly opposite rounded projections.
		pos = b[i]<0 ? N[i,.] : P[i,.]
		neg = b[i]<0 ? P[i,.] : N[i,.]
		do {
			// Give each sign headroom separately. For masses p*u^2 and
			// n*v^2, substitute a = z*v/u into the original equation.
			u = max(pos)>8.452712498170644e270 ? 4294967296 : 1
			v = max(neg)>8.452712498170644e270 ? 4294967296 : 1
			p = _igras_rowsum(pos :/ (u*u))
			n = _igras_rowsum(neg :/ (v*v))
			a = _igras_factor(p,n,abs(b[i])/(u*v)) * (v/u)
			// A ratio can exceed Stata's range even for finite cells.
			high = a>1.0715086071862673e301
			low = a<1/1.0715086071862673e301
			if (high) a = step
			if (low) a = 1/step
			pos = pos :* a
			neg = neg :/ a
			if (high | low) {
				if (hasmissing((pos,neg))) exit(504)
				if (sum((pos+neg):>0)!=count[i]) exit(459)
			}
		} while (high | low)
		P[i,.] = b[i]<0 ? neg : pos
		N[i,.] = b[i]<0 ? pos : neg
	}
}

// Each terminal edge has a forced value and a multiplier recoverable
// in reverse order. Keep the original seed on all remaining cycles.
real matrix _igras_forced(real matrix free, real matrix f, real colvector r,
                          real colvector c)
{
	real matrix left, x
	real scalar i, j, side, changed
	real colvector b
	left = free:!=0
	x = f
	do {
		changed = 0
		for (side=1; side<=2; side++) {
			b = side==1 ? r : c
			for (i=1; i<=rows(left); i++) {
				if (sum(left[i,.])!=1) continue
				j = selectindex(left[i,.])
				x[i,j] = -_igras_rowsum((x[i,.],-b[i]))
				left[i,j] = 0
				changed = 1
			}
			x = x'
			left = left'
		}
	} while (changed)
	x = x + free:*left
	if (any(sign(x-f):!=sign(free)) | any(_igras_rowsum((x,-r)):!=0) |
	    any(_igras_rowsum((x',-c)):!=0)) return(J(0,0,.))
	return(x-f)
}

real scalar _igras_tiny(real matrix x)
{
	return(any((x:!=0) :& (abs(x):<2.2250738585072014e-308)))
}

real matrix _igras_bound(string scalar spec, real scalar m, real scalar p)
{
	real rowvector b
	if (strtrim(spec)=="") return(J(m,p,.))
	b = strtoreal(tokens(spec))
	if (cols(b)==1) return(J(m,p,b))
	if (cols(b)!=m*p) {
		errprintf("GRAS: use one bound or one per cell in row-major order\n")
		exit(503)
	}
	return(colshape(b,p))
}

void _igras_fit(string scalar xname, string scalar br, string scalar bc,
                string scalar info, real scalar tol, real scalar limit,
                real scalar exact)
{
	real matrix x, lo, hi, fixed, f, P, N, y, Pt, Nt, previous, forced
	real colvector r, c, u, v, dr, dc, sr, sc, errors, rok, cok, nr, nc
	real colvector cg, shared
	real scalar m, p, k, rowerr, colerr, initial, gap, compatible, leaves, tiny
	real scalar i
	real colvector t, missed
	x = st_matrix(xname)
	m = rows(x); p = cols(x)
	r = colshape(st_matrix(br),1)
	c = colshape(st_matrix(bc),1)
	if (rows(r)!=m | rows(c)!=p) {
		errprintf("GRAS: supply one target for each row and column\n")
		exit(503)
	}
	if (hasmissing(x) | hasmissing(r) | hasmissing(c)) {
		errprintf("GRAS: seed and targets must be complete\n")
		exit(504)
	}
	dr = rowmax((J(m,1,1),abs(r)))
	dc = rowmax((J(p,1,1),abs(c)))
	gap = _igras_rowsum((r',-c'),tol,max((dr\dc)),compatible)
	if (!compatible) {
		errprintf("GRAS: row and column grand totals disagree\n")
		exit(459)
	}
	lo = _igras_bound(st_local("lowerbound"),m,p)
	hi = _igras_bound(st_local("upperbound"),m,p)
	if (exact) {
		for (k=1; k<=min((m,p)); k++) {
			if ((lo[k,k]<. & lo[k,k]>0) | hi[k,k]<0) exit(459)
			lo[k,k] = hi[k,k] = 0
		}
	}
	if (any((lo:<.) :& (lo:>hi))) exit(198)
	fixed = (lo:==hi) :& (lo:<.)
	f = editmissing(lo,0) :* fixed
	u = -_igras_rowsum((f,-r),tol,dr,rok)
	v = -_igras_rowsum((f',-c),tol,dc,cok)
	P = (x:>0) :* x :* (1:-fixed)
	N = (x:<0) :* (-x) :* (1:-fixed)
	errors = (abs(_igras_rowsum((x,-r))) \ abs(_igras_rowsum((x',-c))))
	if (hasmissing(errors) | hasmissing(u) | hasmissing(v)) exit(504)
	// Tolerance is relative to the largest of one, the target and the
	// free cells of that margin: a zero-net row of large cells cannot be
	// resolved below their spacing. Fixed cells are constants, not scale.
	y = abs(x) :* (1:-fixed)
	initial = max(errors:/(rowmax((dr,y))\rowmax((dc,y'))))
	// A fully fixed or empty margin can have a rounding residual.
	u = u :* ((rowmax(P+N):>0) :| (rok:==0))
	v = v :* ((colmax(P+N)':>0) :| (cok:==0))
	_igras_support(rowmax(P),rowmax(N),u)
	_igras_support(colmax(P)',colmax(N)',v)
	nr = rowsum((P+N):>0)
	nc = colsum((P+N):>0)'
	// If all edges end in singleton columns, the row multiplier cancels.
	// Avoid losing a subnormal cell before the column update.
	shared = rowsum(((P+N):>0) :& (nc':>1)):>0
	leaves = any(nr:==1) | any(nc:==1)
	tiny = _igras_tiny(P+N) | _igras_tiny(u) | _igras_tiny(v)
	previous = x
	for (k=0; k<=limit; k++) {
		y = P - N + f
		if (hasmissing(y)) exit(504)
		sr = rowmax((dr,P+N))
		sc = rowmax((dc,(P+N)'))
		errors = (abs(_igras_rowsum((y,-r),tol,sr,rok)) \
		          abs(_igras_rowsum((y',-c),tol,sc,cok)))
		if (hasmissing(errors)) exit(504)
		gap = max(errors:/(sr\sc))
		// A lost sign cannot return in a later sweep.
		if (any((1:-fixed) :& (sign(y):!=sign(x)))) {
			errprintf("GRAS: lost free-cell sign or support\n")
			exit(459)
		}
		if (all(rok) & all(cok)) break
		if (k==limit) continue
		if (leaves) {
			if (tiny | (k>0 & y==previous)) {
				leaves = 0
				forced = _igras_forced(x:*(1:-fixed),f,r,c)
				if (rows(forced)) {
					P = (forced:>0) :* forced
					N = (forced:<0) :* (-forced)
					continue
				}
			}
			previous = y
		}
		_igras_project(P,N,u,shared :& (errors[1..m]:!=0),nr)
		if (hasmissing(P) | hasmissing(N)) exit(504)
		Pt = P'; Nt = N'
		cg = _igras_rowsum((Pt-Nt+f',-c))
		_igras_project(Pt,Nt,v,cg:!=0,nc)
		P = Pt'; N = Nt'
	}
	rowerr = max(errors[1..m])
	colerr = max(errors[(m+1)..(m+p)])
	if (k>limit) {
		errprintf("GRAS: no convergence in %g sweeps at tolerance %g " +
		          "(error %g)\n",
		          limit,tol,gap)
		errprintf("max row/column gaps %g, %g; allow more sweeps or " +
		          "a looser tolerance\n",
		          rowerr,colerr)
		exit(430)
	}
	if (any((lo:<.) :& (y:<lo)) | any(y:>hi)) {
		errprintf("GRAS: balancing would violate a cell bound; " +
		          "no table posted\n")
		exit(459)
	}
	// The table is accepted, but a nonzero target is missed by its own size.
	t = r \ c
	missed = (t:!=0) :& (errors:>=abs(t))
	if (any(missed)) {
		i = selectindex(missed)[1]
		printf("{txt}Warning: GRAS %s %g misses its target %g by %g\n",
		       (i<=m ? "row" : "column"), (i<=m ? i : i-m), t[i], errors[i])
		printf("{txt}(nonzero targets missed by at least their own " +
		       "size: %g);\n", sum(missed))
		printf("{txt}tighten the tolerance if such totals matter\n")
	}
	// Replace only the cells of the private copy, retaining both stripes.
	st_replacematrix(xname,y)
	st_matrix(info,(1,k,initial,rowerr,colerr,gap))
}
end
