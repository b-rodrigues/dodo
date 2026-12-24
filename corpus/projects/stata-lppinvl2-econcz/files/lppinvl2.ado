*! version 2.1.0  05dec2026  I I Bolotov
program define lppinvl2, eclass byable(recall)
	version 16.0
	/*
		Linear Programming via Regularized Least Squares (LPPinv) writes a
		system of linear inequality, equality and bound constraints as a Convex
		Least Squares Programming (CLSP) problem and estimates it in two steps:
		(1) a pseudoinverse estimate of the canonical system, with the bounds
		on the variables and the signs of the inequality slacks enforced by
		bounded-variable least squares; (2) a verified Ridge-type correction
		(α = 1) by the Mata engine of clspl2, as in pylppinv 5.1.0. LPPinv has
		no objective function: for feasible constraints, it returns the
		feasible point (x, s) of minimum norm, and for infeasible ones, a
		least-squares compromise between the rows.

		Author: Ilya Bolotov, MBA, Ph.D.
		Date: 5 December 2026
	*/
	tempname vars
	// check for third-party packages from SSC
	cap which clspl2
	if _rc {
		di as err "clspl2 not found; install from SSC"
		exit 499
	}
	// replay last result
	if replay() {
		if _by() {
			error 190
		}
		cap conf mat e(z)
		if _rc {
			di as err "results of lppinvl2 not found"
			exit 301
		}
		clspl2										   // print summary
		exit 0
	}
	// syntax
	syntax																	///
	[anything] [if] [in], [													///
		AUB(string) AEQ(string) BUB(string) BEQ(string)						///
		LOWERbound(string) UPPERbound(string)								///
		REPLACEvalue(string) KEEPestimates noSLACKSign SCALE				///
		r(int 1) Z(name) RCOND(real 0) TOLerance(real -1)					///
		ITERationlimit(int 0) noFINAL CONDTOLerance(real 1e-14) *			///
	]
	// adjust and preprocess options for the LPPinvL2 Mata code
	if (`"`options'"' != "" & ! ustrregexm(`"`anything'"', "^estat", 1))      {
		di as err `"option `options' not allowed"'
		exit 198
	}
	// bounds as typed, at full double precision
	_fullnumlist lowerbound   `"`lowerbound'"'
	_fullnumlist upperbound   `"`upperbound'"'
	_fullnumlist replacevalue `"`replacevalue'"' 1
	if           ustrregexm( `"`anything'"',       "^estat",     1)           {
		_estat `=ustrregexrf(`"`anything'"',       "^estat", "", 1)', `options'
		exit 0
	}
	else if    ! ustrregexm( `"`anything'"',       "^(non|free)",1)           {
		di as error "invalid mode; specify {bf:nonneg} or {bf:free}"
		exit 198
	}
	if ("`aub'`aeq'"                                         == "")           {
		di as err "At least one complete constraint set (A_ub, b_ub) or "	///
		          "(A_eq, b_eq) must be provided."
		exit 198
	}
	if ("`aub'"                                              != "")           {
			   cap unab varlist :     `aub'
		if _rc cap conf mat           `aub'
		else       loc  aub           `varlist'
		if _rc                                                                {
			di as err                 "aub: `aub'"
			di as err                 "invalid varlist or matrix"
			exit 198
		}
	}
	if ("`aeq'"                                              != "")           {
			   cap unab varlist :     `aeq'
		if _rc cap conf mat           `aeq'
		else       loc  aeq           `varlist'
		if _rc                                                                {
			di as err                 "aeq: `aeq'"
			di as err                 "invalid varlist or matrix"
			exit 198
		}
	}
	if ("`aub'" != "" & "`bub'" == "") | ("`aub'" == "" & "`bub'" != "")	///
	 | ("`aeq'" != "" & "`beq'" == "") | ("`aeq'" == "" & "`beq'" != "")   {
		di as err "At least one complete constraint set (A_ub, b_ub) or "	///
		          "(A_eq, b_eq) must be provided."
		exit 198
	}
	if ("`bub'"                                              != "")           {
			   cap unab varlist :     `bub',       max(1)
		loc rc =   _rc
		if _rc cap conf mat           `bub'
		else       loc  bub           `varlist'
		if _rc     &  `rc' != 103 {
			di as err                 "bub: `bub'"
			di as err                 "invalid varname or matrix"
			exit cond(`rc' == 103, 103, 198)
		}
		else       if `rc' == 103 error 103
	}
	if ("`beq'"                                              != "")           {
			   cap unab varlist :     `beq',       max(1)
		loc rc =   _rc
		if _rc cap conf mat           `beq'
		else       loc  beq           `varlist'
		if _rc     &  `rc' != 103 {
			di as err                 "beq: `beq'"
			di as err                 "invalid varname or matrix"
			exit cond(`rc' == 103, 103, 198)
		}
		else       if `rc' == 103 error 103
	}
	if ("`replacevalue'" != ""    &  "`keepestimates'"       != "")           {
		di as err "must specify either replacevalue() or keepestimates option"
		exit 198
	}
	if (`r' <  1 | `iterationlimit'                           <  0)           {
		di as err "r() must be at least 1 and iterationlimit() non-negative"
		exit 198
	}
	if ("`z'"                                                != "")         ///
	conf mat  `z'
	if ! (`rcond'     == -1 | (`rcond'     >= 0 & `rcond'     < 1))           {
		di as err "rcond() must be -1 or lie in [0,1)"
		exit 198
	}
	if ! (`tolerance' == -1 | (`tolerance' >  0 & `tolerance' < 1))           {
		di as err "tolerance() must be -1 or lie in (0,1)"
		exit 198
	}
	sca                 `vars'    = ""				   // markout [if] [in]
	foreach name in     `aub' `aeq' `bub' `beq'                               {
		cap conf var    `name'
		if ! _rc sca    `vars'    =   `vars' +  " `name'"
	}
	tempvar              touse
	mark                `touse'  `if' `in'
	markout             `touse'  `=   `vars''
	mata:     A1 =J(0,0,.)
	if  "`aub'"          != ""                                                {
		mata: if (! hasmissing( _st_varindex(tokens("`aub'"            )))) ///
			  A1 =  st_data(.,  _st_varindex(tokens("`aub'"            )),  ///
			                                        "`touse'"             );;
		mata: if (J(0,0,.)        !=      st_matrix("`aub'"              )) ///
			  A1 =                        st_matrix("`aub'"               );;
	}
	mata:     A2 =J(0,0,.)
	if  "`aeq'"          != ""                                                {
		mata: if (! hasmissing( _st_varindex(tokens("`aeq'"            )))) ///
			  A2 =  st_data(.,  _st_varindex(tokens("`aeq'"            )),  ///
			                                        "`touse'"             );;
		mata: if (J(0,0,.)        !=      st_matrix("`aeq'"              )) ///
			  A2 =                        st_matrix("`aeq'"               );;
	}
	mata:     b1 =J(0,1,.)
	if  "`bub'"          != ""                                                {
		mata: if (! hasmissing( _st_varindex(tokens("`bub'"            )))) ///
			  b1 =  st_data(.,  _st_varindex(tokens("`bub'"            )),  ///
			                                        "`touse'"             );;
		mata: if (J(0,0,.)        !=      st_matrix("`bub'"              )) ///
			  b1 =                        st_matrix("`bub'"               );;
	}
	mata:     b2 =J(0,1,.)
	if  "`beq'"          != ""                                                {
		mata: if (! hasmissing( _st_varindex(tokens("`beq'"            )))) ///
			  b2 =  st_data(.,  _st_varindex(tokens("`beq'"            )),  ///
			                                        "`touse'"             );;
		mata: if (J(0,0,.)        !=      st_matrix("`beq'"              )) ///
			  b2 =                        st_matrix("`beq'"               );;
	}
	mata:     Z  =J(0,0,.)
	if  "`z'"            != ""                                                {
		mata: if (J(0,0,.)        !=      st_matrix("`z'"                )) ///
			  Z  =                        st_matrix("`z'"                 );;
	}
	mata: lowerbound     =  J(0,1,.)
	mata: upperbound     =  J(0,1,.)
	if ("`lowerbound'"                                       != "")         ///
	mata: lowerbound     =  strtoreal(tokens("`lowerbound'"))'
	if ("`upperbound'"                                       != "")         ///
	mata: upperbound     =  strtoreal(tokens("`upperbound'"))'
	// estimate with the help of the LPPinvL2 Mata code
	mata: CLSP           = _lppinvl2(A1, colshape(b1,1), A2, colshape(b2,1), ///
		                    ustrregexm(`"`anything'"', "^non", 1),           ///
		                    lowerbound, upperbound, "`keepestimates'" != "", ///
		                    strtoreal("`replacevalue'"),                     ///
		                    "`slacksign'" != "noslacksign", `r', Z,          ///
		                    `rcond', `tolerance' > 0 ? `tolerance' : .,      ///
		                    `iterationlimit' ? `iterationlimit' : .,         ///
		                    "`final'" != "" ? 0 : 1, `condtolerance',        ///
		                    "`scale'" != "")
	eret clear                         // no results of an earlier fit
	eret loc cmdline   lppinvl2 `0'
	eret loc cmd       lppinvl2
	eret loc estat_cmd lppinvl2 estat
	eret loc title     LPPinv estimation
	qui  clspl2 general, post nested esample(`touse')
	// display the result summary
	clspl2											   // print summary
	foreach s in  b1 b2 A1 A2 Z lowerbound upperbound CLSP                    {
		cap mata: mata drop  `s'                       // clean up
	}
end

program define _estat
	version 16.0
	// assert last result
	cap conf mat e(z)
	if _rc {
		di as err "results of lppinvl2 not found"
		exit 301
	}
	// syntax
	syntax   [anything], [*]
	clspl2   estat `=ustrregexrf(`"`anything'"',"^estat","",1)',     `options'
end

* Mata library ************
version 16.0
cap mata: st_local("v", strofreal(strtoreal(tokens(subinstr(				///
	clspl2_version(), ".", " "))) * (1e6 \ 1e3 \ 1) >= 2001000))
if _rc | "`v'" != "1" {
	di as err "lclspl2.mlib 2.1.0 or later not found; install clspl2 from " ///
			  "SSC and type {bf:mata mlib index}"
	exit 3499
}

* Mata code ***************
version 16.0

loc RS        real scalar
loc RV        real colvector
loc RM        real matrix
loc CS        class CLSPL2 scalar

mata:
mata set matastrict on

`CS' _lppinvl2(`RM' A_ub, `RV' b_ub, `RM' A_eq, `RV' b_eq,
			   `RS' non_negative, `RV' lb0, `RV' ub0, `RS' keep,
			   `RS' replace_value, `RS' slack_sign, `RS' r, `RM' Z,
			   `RS' rcond, `RS' tolerance, `RS' iteration_limit, `RS' final,
			   `RS' cond_tolerance, `RS' scale)
{
	/*
		--
		CLSP = `CS' _lppinvl2(A_ub, b_ub, A_eq, b_eq, non_negative, ...)
		                      -  -
		The LPPinv estimator of pylppinv 5.1.0 on the CLSPL2 Mata class
		(α = 1): [A_ub, I \ A_eq, 0]·(x; s) = (b_ub; b_eq) with s ≥ 0
		(slack_sign) and the bounds on x (x ≥ 0 by default if non_negative)
		enforced exactly in both steps. All rows are least-squares rows, met
		within the numerical rank if the constraints are feasible. Rows with
		b_ub = . (+inf) impose no restriction and are dropped. The elements of
		x that violate their bounds by more than `tolerance` are replaced by
		replace_value in obj.x (obj.z is kept), unless keep = 1 (a safeguard).

		returns: the fitted CLSPL2 object                                (1 x 1)
	*/
	`RS' n, k, tl, n_ub
	`RV' lb, ub, b, keep_rows, nz, x
	`RM' C, S
	`CS' obj

	// assert conformability of the constraint sets
	n_ub = rows(A_ub)
	if (rows(A_ub) & rows(A_ub) != rows(b_ub)) {
		errprintf("A_ub and b_ub must have the same number of rows: "          +
		          strofreal(rows(A_ub)) + " vs " + strofreal(rows(b_ub))       +
		          ".\n")
		exit(503)
	}
	if (rows(A_eq) & rows(A_eq) != rows(b_eq)) {
		errprintf("A_eq and b_eq must have the same number of rows: "          +
		          strofreal(rows(A_eq)) + " vs " + strofreal(rows(b_eq))       +
		          ".\n")
		exit(503)
	}
	if (rows(A_eq) & hasmissing(b_eq)) {
		errprintf("b_eq must not contain inf or -inf.\n")
		exit(504)
	}
	if (rows(A_ub) & rows(A_eq) & cols(A_ub) != cols(A_eq)) {
		errprintf("A_ub and A_eq must have the same number of columns: "       +
		          strofreal(cols(A_ub)) + " vs " + strofreal(cols(A_eq))       +
		          ".\n")
		exit(503)
	}
	if (hasmissing(A_ub) | hasmissing(A_eq)) {
		errprintf("A_ub and A_eq must be finite (no NaN or inf).\n")
		exit(504)
	}
	n = rows(A_ub) ? cols(A_ub) : cols(A_eq)           // number of variables

	// (bounds), (b) Normalize the bounds, construct the right-hand side
	lb = rows(lb0) ? lb0 : J(1,1,.)
	ub = rows(ub0) ? ub0 : J(1,1,.)
	if (! (rows(lb) == 1 | rows(lb) == n) | ! (rows(ub) == 1 | rows(ub) == n)) {
		errprintf("Bounds length " + strofreal(max((rows(lb), rows(ub))))      +
		          " does not match number of variables " + strofreal(n)        +
		          ".\n")
		exit(503)
	}
	lb = rows(lb) == 1 ? J(n,1,lb) : lb
	ub = rows(ub) == 1 ? J(n,1,ub) : ub
	if (non_negative & (any((lb :< .) :& (lb :< 0))                       |
	                    any((ub :< .) :& (ub :< 0)))) {
		errprintf("Negative lower or upper bounds are not allowed in linear "  +
		          "programs.\n")
		exit(198)
	}
	if (non_negative) lb = editmissing(lb, 0)          // x ≥ 0 by default
	b = (rows(A_ub) ? b_ub : J(0,1,.)) \ (rows(A_eq) ? b_eq : J(0,1,.))

	// (C), (S) Construct conformable blocks for the design matrix A
	C = (rows(A_ub) ? A_ub : J(0,n,0)) \ (rows(A_eq) ? A_eq : J(0,n,0))
	S = (n_ub ? I(n_ub) : J(0,0,0))
	if (rows(A_eq)) S = (n_ub ? S \ J(rows(A_eq),n_ub,0) : J(rows(A_eq),0,0))
	keep_rows = b :< .                                 // drop b_ub = +inf rows
	if (! any(keep_rows)) {
		errprintf("At least one constraint with a finite right-hand side "     +
		          "must be provided.\n")
		exit(198)
	}
	C = select(C, keep_rows)
	b = select(b, keep_rows)
	if (cols(S)) {
		S  = select(S, keep_rows)
		nz = colsum(S :!= 0)'                          // the S columns kept
		S  = any(nz) ? S[., selectindex(nz)] : J(rows(C),0,0)
	}

	// (result) Perform the estimation
	obj = CLSPL2()
	obj.solve("general", C, (cols(S) ? S : J(0,0,.)), J(0,0,.), b, ., ., 1,
	          1, 0, r, Z, rcond, tolerance, iteration_limit, final,
	          cond_tolerance, lb, ub, slack_sign, scale)

	// (result) Replace out-of-bound values with `replace_value`
	if (! keep) {
		tl = tolerance < . ? tolerance : sqrt(epsilon(1))
		x  = colshape(obj.x, 1)
		for (k = 1; k <= rows(x); k++) {
			if ((obj.x_lb[k] > -maxdouble() & x[k] < obj.x_lb[k] - tl)       |
			    (obj.x_ub[k] <  maxdouble() & x[k] > obj.x_ub[k] + tl))
				x[k] = replace_value
		}
		obj.x = colshape(x, cols(obj.x))
	}
	return(obj)
}
end

program define _fullnumlist
	version 16.0
	/*
		numlist at full double precision: syntax checks the list as before,
		but its result keeps 13 significant digits, so each number is taken
		as typed, written with 18 significant digits (%25.17e: %25.17g
		dropped a digit, e.g. 1.2345678901234567e+19 became the next double)
		and kept as typed if that does not give the same double; a token
		that numlist expands (a range such as 0/5, or 1e400, a missing
		value) is expanded alone
	*/
	args lname list max
	if (`"`list'"' == "") exit
	loc 0 `", `lname'(`list')"'
	syntax , `lname'(numlist miss `=cond("`max'" != "", "max=`max'", "")')
	loc out
	foreach t of loc list {
		if      ustrregexm("`t'", "^\.[a-z]?$") loc out `out' `t'
		else if (real("`t'") < .)                                           {
			loc v  = strtrim(string(real("`t'"), "%25.17e"))
			if (real("`v'") != real("`t'")) loc v `t'
			loc out `out' `v'
		}
		else                                                                {
			cap numlist "`t'", miss
			if _rc                                                          {
				c_local `lname' ``lname''          // as numlist expands it
				exit
			}
			loc out `out' `r(numlist)'
		}
	}
	c_local `lname' `out'
end
