*! version 2.1.0  05dec2026  I I Bolotov
program define tmpinvl2, eclass byable(recall)
	version 16.0
	/*
		Tabular Matrix Problems via Pseudoinverse Estimation (TMPinv) writes
		a table with known row and column totals, known cells and bounds on
		the cells (allocation problems, transaction matrices or input–output
		tables) as an allocation problem, AP (TM), of Convex Least Squares
		Programming (CLSP) and estimates it in two steps: (1) a pseudoinverse
		estimate of the canonical system, with the bounds on the cells
		enforced exactly; (2) a verified Ridge-type correction (α = 1) by the
		Mata engine of clspl2. The totals and the known cells are least-squares
		rows. A reduced model is estimated by block-coordinate (Gauss–Seidel)
		sweeps over contiguous blocks of the table, as in pytmpinv 5.1.0; the
		cutoff rcond is applied to each block separately, so that the result
		depends on the partition.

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
		cap conf mat e(X)
		if _rc {
			di as err "results of tmpinvl2 not found"
			exit 301
		}
		syntax, [REDuced(numlist int max=1 >=-`e(model_n)' <=`e(model_n)')]
		_update `reduced'							   // switch result
		clspl2										   // print summary
		_sweeps
		exit 0
	}
	// syntax
	syntax																	///
	[anything] [if] [in], [													///
		REDuced(int -1) BROW(string) BCOL(string) BVAL(string)				///
		Slackvars(string) MODel(string) i(int 1) j(int 1) ZERODiagonal		///
		EXACTdiagonal SYMmetric LOWERbound(string)                          ///
		UPPERbound(string) REPLACEvalue(string)                             ///
		KEEPestimates noSLACKSign SCALE SWEEPlimit(int 100) r(int 1)		///
		Z(name) RCOND(real 0) TOLerance(real -1) ITERationlimit(int 0)		///
		noFINAL																///
		CONDTOLerance(real 1e-14) SAving(string) *							///
	]
	// adjust and preprocess options for the TMPinvL2 Mata code
	if (`"`options'"' != "" & ! ustrregexm(`"`anything'"', "^estat", 1))      {
		di as err `"option `options' not allowed"'
		exit 198
	}
	loc options             `"`options'    reduced(`reduced')"'
	// bounds as typed, at full double precision
	_fullnumlist lowerbound   `"`lowerbound'"'
	_fullnumlist upperbound   `"`upperbound'"'
	_fullnumlist replacevalue `"`replacevalue'"' 1
	if           ustrregexm( `"`anything'"',       "^estat",     1)           {
		_estat `=ustrregexrf(`"`anything'"',       "^estat", "", 1)', `options'
		exit 0
	}
	else if      ustrregexm( `"`anything'"',       "\d+",        1)           {
		cap numlist          `"`anything'"',       int range(>=1) min(2) max(2)
		if _rc             == 125 {
			di as err                 "Each reduced block must be at "		///
									  "least (3, 3), i.e. 2×2 data blocks."
			exit 198
		}
		else if _rc {
			di as err                 "reduced must be a pair of whole "	///
									  "numbers (rows, columns), each ≥ 3."
			exit 198
		}
		mata:    rm_list   =          strtoreal(tokens("`r(numlist)'"));
		mata:    if (any(rm_list :< 3)) {                                   ///
			         errprintf("Each reduced block must be at least (3, " + ///
			                   "3), i.e. 2×2 data blocks.\n");              ///
			         exit(198);                                             ///
			     };;
		loc      full                 "False"
	}
	else                                                                      {
		mata:    rm_list   =          .,.;
		loc      full                 "True"
	}
	if ("`brow'" == ""            |  "`bcol'"                == "")           {
		di as err                     "Both b_row and b_col must be provided."
		exit 198
	}
	if ("`brow'"                                             != "")           {
			   cap unab varlist :     `brow',      max(1)
		loc rc =   _rc
		if _rc cap conf mat           `brow'
		else       loc  brow          `varlist'
		if _rc     &  `rc' != 103 {
			di as err                 "brow: `brow'"
			di as err                 "invalid varname or matrix"
			exit cond(`rc' == 103, 103, 198)
		}
		else       if `rc' == 103 error 103
	}
	if ("`bcol'"                                             != "")           {
			   cap unab varlist :     `bcol',      max(1)
		loc rc =   _rc
		if _rc cap conf mat           `bcol'
		else       loc  bcol          `varlist'
		if _rc     &  `rc' != 103 {
			di as err                 "bcol: `bcol'"
			di as err                 "invalid varname or matrix"
			exit cond(`rc' == 103, 103, 198)
		}
		else       if `rc' == 103 error 103
	}
	if ("`bval'"                                             != "")           {
		if ("`model'"                                        == "")           {
			di as err                 "Both M and b_val must be defined."
			exit 198
		}
			   cap unab varlist :     `bval',      max(1)
		loc rc =   _rc
		if _rc cap conf mat           `bval'
		else       loc  bval          `varlist'
		if _rc     &  `rc' != 103 {
			di as err                 "bval: `bval'"
			di as err                 "invalid varname or matrix"
			exit cond(`rc' == 103, 103, 198)
		}
		else       if `rc' == 103 error 103
	}
	if ("`slackvars'"                                        != "")           {
			   cap unab varlist :     `slackvars'
		if _rc cap conf mat           `slackvars'
		else       loc  slackvars     `varlist'
		if _rc                                                                {
			di as err                 "slackvars: `slackvars'"
			di as err                 "invalid varlist or matrix"
			exit 198
		}
	}
	if ("`model'"                                            != "")           {
		if ("`bval'"                                         == "")           {
			di as err                 "Both M and b_val must be defined."
			exit 198
		}
			   cap unab varlist :     `model'
		if _rc cap conf mat           `model'
		else       loc  model         `varlist'
		if _rc                                                                {
			di as err                 "model: `model'"
			di as err                 "invalid varlist or matrix"
			exit 198
		}
	}
	if (`i' <  1)                                                             {
		di as err "i must be a positive whole number."
		exit 198
	}
	if (`j' <  1)                                                             {
		di as err "j must be a positive whole number."
		exit 198
	}
	if ("`zerodiagonal'" != ""    &  "`exactdiagonal'"       != "")           {
		di as err "must specify either zerodiagonal or exactdiagonal option"
		exit 198
	}
	if ("`replacevalue'" != ""    &  "`keepestimates'"       != "")           {
		di as err "must specify either replacevalue() or keepestimates option"
		exit 198
	}
	if (`r' <  1 | `iterationlimit' <  0 | `sweeplimit'       <  1)           {
		di as err "r() and sweeplimit() must be at least 1, "				///
		          "iterationlimit() non-negative"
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
	tempfile             fit                           // the id of the fit
	glo   tmpinvl2_fits  =  0$tmpinvl2_fits   +   1    // survives clear all
	mata: st_local("fit_id", ustrregexra(pathbasename(st_local("fit"))   +  ///
	                         "_$tmpinvl2_fits" + "_"                     +  ///
	                         c("current_date") + c("current_time"),         ///
	                         "[^A-Za-z0-9]", "_"))
	loc   saving           `saving'                    // strip the quotes
	if (`"`saving'"'                                         == "")           {
		mata: st_local("saving", pathjoin(c("tmpdir"), "tmpinvl2_`fit_id'"))
	}
	sca                 `vars'    = ""				   // markout [if] [in]
	foreach name in     `slackvars' `model' `brow' `bcol' `bval'              {
		cap conf var    `name'
		if ! _rc sca    `vars'    =   `vars' +  " `name'"
	}
	tempvar              touse
	mark                `touse'  `if' `in'
	markout             `touse'  `=   `vars''
	mata:     b1 =J(0,1,.)
	if  "`brow'"         != ""                                                {
		mata: if (! hasmissing( _st_varindex(tokens("`brow'"           )))) ///
			  b1 =  st_data(.,  _st_varindex(tokens("`brow'"           )),  ///
			                                        "`touse'"             );;
		mata: if (J(0,0,.)        !=      st_matrix("`brow'"             )) ///
			  b1 =                        st_matrix("`brow'"              );;
	}
	mata:     b2 =J(0,1,.)
	if  "`bcol'"         != ""                                                {
		mata: if (! hasmissing( _st_varindex(tokens("`bcol'"           )))) ///
			  b2 =  st_data(.,  _st_varindex(tokens("`bcol'"           )),  ///
			                                        "`touse'"             );;
		mata: if (J(0,0,.)        !=      st_matrix("`bcol'"             )) ///
			  b2 =                        st_matrix("`bcol'"              );;
	}
	mata:     b3 =J(0,1,.)
	if  "`bval'"         != ""                                                {
		mata: if (! hasmissing( _st_varindex(tokens("`bval'"           )))) ///
			  b3 =  st_data(.,  _st_varindex(tokens("`bval'"           )),  ///
			                                        "`touse'"             );;
		mata: if (J(0,0,.)        !=      st_matrix("`bval'"             )) ///
			  b3 =                        st_matrix("`bval'"              );;
	}
	mata:     S  =J(0,0,.)
	if  "`slackvars'"    != ""                                                {
		mata: if (! hasmissing( _st_varindex(tokens("`slackvars'"      )))) ///
			  S =   st_data(.,  _st_varindex(tokens("`slackvars'"      )),  ///
			                                        "`touse'"             );;
		mata: if (J(0,0,.)        !=      st_matrix("`slackvars'"        )) ///
			  S =                         st_matrix("`slackvars'"         );;
	}
	mata:     M  =J(0,0,.)
	if  "`model'"        != ""                                                {
		mata: if (! hasmissing( _st_varindex(tokens("`model'"          )))) ///
			  M =   st_data(.,  _st_varindex(tokens("`model'"          )),  ///
			                                        "`touse'"             );;
		mata: if (J(0,0,.)        !=      st_matrix("`model'"            )) ///
			  M =                         st_matrix("`model'"             );;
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
	// estimate with the help of the TMPinvL2 Mata code
	mata: _tmpinvl2_X    =  .; _tmpinvl2_R = .; _tmpinvl2_n = .
	mata: _tmpinvl2_c    =  .; _tmpinvl2_k = .
	mata: _tmpinvl2_M    =  _tmpinvl2(colshape(b1,1), colshape(b2,1), S, M, ///
		                    colshape(b3,1), `i', `j',                       ///
		                    "`zerodiagonal'" != "", "`exactdiagonal'" != "", ///
		                    rm_list, "`symmetric'" != "", lowerbound,       ///
		                    upperbound, "`keepestimates'" != "",            ///
		                    strtoreal("`replacevalue'"),                    ///
		                    "`slacksign'" == "noslacksign" ? 0 : .,         ///
		                    `r', Z, `rcond',                                ///
		                    `tolerance' > 0 ? `tolerance' : .,              ///
		                    `iterationlimit' ? `iterationlimit' : .,        ///
		                    "`final'" != "" ? 0 : 1, `condtolerance',       ///
		                    "`scale'" != "", `sweeplimit', _tmpinvl2_X,     ///
		                    _tmpinvl2_R, _tmpinvl2_n, _tmpinvl2_c,          ///
		                    _tmpinvl2_k)
	mata:         st_local(  "model_n",       strofreal(cols(_tmpinvl2_M)))
	mata:         st_local(  "sweeps",        strofreal(_tmpinvl2_n      ))
	// post the (block) models with the help of clspl2
	forval   k   =                                    1/`model_n'             {
		mata: CLSP           = _tmpinvl2_get(_tmpinvl2_M, `k')
		eret clear                     // no results of an earlier fit
		eret loc cmdline   tmpinvl2 `0'
		eret loc cmd       tmpinvl2
		eret loc estat_cmd tmpinvl2 estat
		eret loc title     TMPinv estimation
		eret loc full     `full'
		eret loc model_n  `model_n'
		eret loc model_i  `k'
		eret loc sweeps   `sweeps'
		if "`full'"        == "False"										///
		eret loc reduced   = ustrregexra(`"`saving'"',  "[.]ster", "", 1)
		qui  clspl2 ap,    post nested x esample(`touse')
		mata:     st_matrix("e(X)",               _tmpinvl2_X)
		mata:     st_matrix("e(replaced)",        _tmpinvl2_R)
		mata:     st_numscalar("e(converged)",      _tmpinvl2_c   )
		mata:     st_numscalar("e(check_change)",   _tmpinvl2_k[1])
		mata:     st_numscalar("e(check_residual)", _tmpinvl2_k[2])
		eret loc fit_id   `fit_id'
		if "`full'"        == "False"										///
		qui  est  save   "`e(reduced)'",									///
						  `=cond("`k'"=="1","replace","append")'
	}
	// update the result and display its summary
	_update `reduced'								   // switch result
	clspl2											   // print summary
	_sweeps
	foreach s in  b1 b2 b3 S M Z rm_list lowerbound upperbound CLSP         ///
				  _tmpinvl2_M _tmpinvl2_X _tmpinvl2_R _tmpinvl2_n           ///
				  _tmpinvl2_c _tmpinvl2_k                                     {
		cap mata: mata drop  `s'                       // clean up
	}
end

program define _estat
	version 16.0
	// assert last result
	cap conf mat e(z)
	if _rc {
		di as err "results of tmpinvl2 not found"
		exit 301
	}
	// syntax
	syntax																	///
	[anything], [															///
		REDuced(int -1) *													///
	]
	_update `reduced'								   // switch result
	clspl2   estat `=ustrregexrf(`"`anything'"',"^estat","",1)',     `options'
end

program define _sweeps
	version 16.0
	// the convergence of the sweeps of a reduced model, below the summary
	// of clspl2 (which displays the position of the block and the sweeps)
	cap conf sca e(converged)
	if ("`e(full)'" == "True" | _rc)                       exit
	mata: _tmpinvl2_show(st_numscalar("e(converged)"),                     ///
		                 st_numscalar("e(check_change)"),                  ///
		                 st_numscalar("e(check_residual)"))
end

program define _update, eclass
	version 16.0
	args reduced
	tempvar  es
	tempname hold
	if ("`e(full)'" == "False"                                )               {
		qui  g    byte    `es'           = e(sample)   // est use clears it
		_est hold         `hold',          copy		   // the current result
	}
	if ("`e(full)'" == "False"          &  "`reduced'"    != ""           & ///
	    "`reduced'"                     != "`e(model_i)'"     ) {
		if               abs(`reduced') >   `e(model_n)'  {
			di as err  "list index out of range"
			exit 7102
		}
		mata:         st_global("e(model_i)",strofreal(  `reduced' < 0    ? ///
			                                `e(model_n)'+`reduced' + 1    : ///
			                                             `reduced'           ))
	}
	if ("`e(full)'" == "False"                                )               {
		loc  block      "`e(fit_id)' `e(model_i)' `e(model_n)'" // requested
		cap  est  use                      "`e(reduced)'", number(`e(model_i)')
		if (_rc  |  "`e(fit_id)' `e(model_i)' `e(model_n)'"                 ///
		         != "`block'"                                     )           {
			_est unhold   `hold'					   // another fit
			di as err "`e(reduced)'.ster does not hold the blocks of this "	///
					  "model (it was overwritten or removed); re-estimate it"
			exit 498
		}
		_est drop         `hold'
		eret repost,       esample(`es')
	}
end

* Mata library ************
version 16.0
cap mata: st_local("v", clspl2_version())		   // (major, minor) ≥ 2.1
if _rc | real(word(subinstr("`v'", ".", " ", .), 1)) * 1000 +				///
		 real(word(subinstr("`v'", ".", " ", .), 2)) < 2001 {
	di as err "lclspl2.mlib 2.1.0 or later not found; install clspl2 from " ///
			  "SSC and type {bf:mata mlib index}"
	exit 3499
}

* Mata code ***************
version 16.0

loc RS        real scalar
loc SS        string scalar
loc RV        real colvector
loc RR        real rowvector
loc RM        real matrix
loc CR        class CLSPL2 rowvector

mata:
mata set matastrict on

`CR' _tmpinvl2(`RV' b_row, `RV' b_col, `RM' S, `RM' M, `RV' b_val,
			   `RS' i, `RS' j, `RS' zero_diagonal, `RS' exact, `RR' reduced,
			   `RS' symmetric, `RV' lb0, `RV' ub0, `RS' keep,
			   `RS' replace_value, `RS' slack_sign, `RS' r, `RM' Z,
			   `RS' rcond, `RS' tolerance, `RS' iteration_limit, `RS' final,
			   `RS' cond_tolerance, `RS' scale, `RS' sweep_limit, `RM' X,
			   `RM' replaced, `RS' sweeps, `RS' converged, `RR' check)
{
	/*
		--
		models = `CR' _tmpinvl2(b_row, b_col, S, M, b_val, ..., X, replaced, n,
		                      -  -                           converged, check)
		The TMPinv estimator of pytmpinv 5.1.0 on the CLSPL2 Mata class
		(α = 1). The full model is one AP (TM) fit with the bounds on the cells
		enforced exactly. The reduced model is estimated by block-coordinate
		(Gauss–Seidel) sweeps: each block is fitted to the totals minus the
		sums of the other blocks, with its known values and bounds, starting
		from the minimum-norm table of the totals (known cells inserted,
		clipped to the bounds), until the change of every cell is at most
		tolerance times its own scale plus a rounding floor (times q/(1 - q)
		while the sweeps contract steadily by a factor q, whose tail is then
		extrapolated) or sweep_limit is reached; every total and known value
		is then checked. Unless keep = 1, the cells of a model whose bounded
		first step did not converge and the cells that violate their bounds by
		more than `tolerance` (after symmetrization) are set to replace_value
		and marked in `replaced`.

		returns: the (block) models (1 × k), X (m × p), replaced (m × p), the
		         number of sweeps, converged (1 or 0) and check (1 × 2: the
		         stopping criterion of the last sweep and the largest residual
		         of a total or known value, in units of their tolerances), the
		         last three missing in the full model
	*/
	`RS' m, p, n, k, m_sub, p_sub, n_sweep, change, tl, rs, re, cs, ce,
	     mb, pb, n_b, kb, bounded, nc, sh, f_b, fl_x, jumped, hk, kc, n_st,
	     q, qs_q, qs_n, q_e, f_q, wait, done
	`RV' lb, ub, cells, vals, bs, lbs, ubs, rr, cc, inb, loc, ss_idx
	`RR' chk
	`RM' x_true, n_obs, x, x_rest, x_prev, Ms, blocks, lbm, ubm, M_diag, t_x,
	     kx, s1, s2, s3
	`CR' models

	// (m), (p) Process the parameters, assert conformity and get dimensions
	if (rows(b_row) < 2 | rows(b_col) < 2) {
		errprintf("Minimum length for b_row and b_col is 2.\n")
		exit(198)
	}
	if (hasmissing(b_row) | hasmissing(b_col)) {
		errprintf("b_row and b_col must not contain inf or NaN.\n")
		exit(504)
	}
	m = rows(b_row) * i
	p = rows(b_col) * j
	n = m * p
	if (rows(S) & cols(S)) {
		if (rows(S) != rows(b_row) + rows(b_col)) {
			errprintf("S must have " + strofreal(rows(b_row) + rows(b_col))    +
			          " rows.\n")
			exit(503)
		}
		if (! all((S :== -1) :| (S :== 0) :| (S :== 1))                      |
		    max((colsum(abs(S)), 0)) > 1 | max((rowsum(abs(S)) \ 0)) > 1) {
			errprintf("S must be a zero-padded subset of ±I.\n")
			exit(198)
		}
	}
	if (rows(M) & cols(M)) {
		if (cols(M) != n) {
			errprintf("M must have exactly " + strofreal(n) + " columns.\n")
			exit(503)
		}
		if (rows(b_val) == 0) {
			errprintf("Both M and b_val must be defined.\n")
			exit(198)
		}
		if (hasmissing(b_val)) {
			errprintf("b_val must not contain inf or NaN.\n")
			exit(504)
		}
		if (rows(M) != rows(b_val)) {
			errprintf("M and b_val must have the same number of rows: "        +
			          strofreal(rows(M)) + " vs " + strofreal(rows(b_val))     +
			          ".\n")
			exit(503)
		}
	}
	// (bounds) One (low, high) pair per cell (. = an unbounded side)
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
	if (any((lb :< .) :& (ub :< .) :& (lb :> ub))) {
		errprintf("bounds must satisfy low ≤ high.\n")
		exit(198)
	}
	if (exact) {                                       // zero_diagonal='exact'
		for (k = 1; k <= min((m, p)); k++) {
			if ((lb[(k-1)*p+k] < . & lb[(k-1)*p+k] > 0)                        |
			    (ub[(k-1)*p+k] < . & ub[(k-1)*p+k] < 0)) {
				errprintf("zero_diagonal='exact' requires bounds that admit "  +
				          "0 on the diagonal.\n")
				exit(198)
			}
			lb[(k-1)*p+k] = 0
			ub[(k-1)*p+k] = 0
		}
	}
	bounded = any(lb :< .) | any(ub :< .)
	tl      = tolerance < . ? tolerance : sqrt(epsilon(1))
	replaced = J(m,p,0)

	// perform full estimation
	if (reduced[1] >= .) {
		models = CLSPL2(1)
		models[1].solve("ap", J(0,0,.), S, M,
		                b_row \ b_col \ (rows(b_val) ? b_val : J(0,1,.)),
		                m, p, i, j, zero_diagonal, r, Z, rcond, tolerance,
		                iteration_limit, final, cond_tolerance,
		                bounded ? lb : J(0,1,.), bounded ? ub : J(0,1,.),
		                slack_sign < . ? slack_sign : (rows(S) & cols(S)),
		                scale)
		X        = models[1].x
		replaced = J(m,p, substr(models[1].step1, 1, 13) == "not converged")
		sweeps   = converged = .
		check    = (., .)
	}

	// perform reduced estimation by block sweeps
	else {
		if (i != 1 | j != 1) {
			errprintf("Grouped totals (i, j > 1) are not supported in the "    +
			          "reduced model.\n")
			exit(198)
		}
		/* the residual-sign refinement (r > 1) builds the slacks of a block  */
		/* from the residuals of that block, which change between the block   */
		/* updates, so that the sweeps do not minimize a common objective (a  */
		/* 4x4 table with unit totals and a known unit diagonal, x >= 0,      */
		/* gave 0.625 on the diagonal with reduced(3 3) and r(2)); one block  */
		/* is the full model                                                  */
		if (r < . & r > 1 & (m > reduced[1] - 1 | p > reduced[2] - 1)) {
			errprintf("r > 1 (the residual-sign refinement) is not supported " +
			          "in the reduced model with more than one block; use "    +
			          "r(1) or the full model.\n")
			exit(198)
		}
		if (sweep_limit >= . | sweep_limit < 1                                 |
		    sweep_limit != trunc(sweep_limit)) {
			errprintf("sweep_limit must be a positive whole number.\n")
			exit(198)
		}
		m_sub = reduced[1] - 1
		p_sub = reduced[2] - 1
		if (zero_diagonal) {                           // as M rows, not by CLSP
			M_diag = J(min((m, p)), n, 0)
			for (k = 1; k <= min((m, p)); k++) M_diag[k, (k-1)*p+k] = 1
			M      = rows(M) & cols(M) ? M \ M_diag : M_diag
			b_val  = (rows(b_val) ? b_val \ J(min((m, p)),1,0)
			                      : J(min((m, p)),1,0))
		}
		// (cells), (vals) Cell and value of every model row, repeated cells
		// kept as separate rows; (x_true) their mean, used only as a start
		cells = J(0,1,.)
		vals  = J(0,1,.)
		if (rows(M) & cols(M)) {
			if (! (all((abs(M) :< 1e-8) :| (abs(M :- 1) :< 1e-8))            &
			       all(rowsum(abs(M :- 1) :< 1e-8) :== 1))) {
				errprintf("M must consist of rows of the identity matrix in "  +
				          "the reduced model.\n")
				exit(198)
			}
			cells = J(rows(M),1,.)
			for (k = 1; k <= rows(M); k++)
				cells[k] = selectindex(abs(M[k,.] :- 1) :< 1e-8)[1]
			vals  = b_val
		}
		n_obs  = J(m,p,0)
		x_true = J(m,p,0)
		for (k = 1; k <= rows(cells); k++) {
			rs = floor((cells[k] - 1) / p) + 1
			cs = mod(cells[k] - 1, p) + 1
			n_obs[rs,cs]  = n_obs[rs,cs]  + 1
			x_true[rs,cs] = x_true[rs,cs] + vals[k]
		}
		rr = cc = J(0,1,.)                             // no known cells
		if (rows(cells)) {
			rr = floor((cells :- 1) :/ p) :+ 1
			cc = mod(cells :- 1, p) :+ 1
		}
		if ((rows(S) & cols(S)) & any(S :!= 0))
			printf("{txt}note: User-provided S is ignored in the reduced "     +
			       "model.\n")
		// (lbm), (ubm) Bounds on the cells
		lbm = colshape(editmissing(lb, -maxdouble()), p)
		ubm = colshape(editmissing(ub,  maxdouble()), p)
		// (x) Start: the min-norm fit of the totals, the known values, bounds
		sh  = (sum(b_col) - sum(b_row)) / (m + p)      // LS shift of totals
		x   = ((b_row :+ sh) :/ p) * J(1,p,1)                               +
		      J(m,1,1) * ((b_col' :- sh) :/ m)                             :-
		      ((sum(b_row) + m * sh) / (m * p))        // an outer sum: Mata
		                                               // does not broadcast
		                                               // m × 1 with 1 × p
		for (rs = 1; rs <= m; rs++) {
			for (cs = 1; cs <= p; cs++) {
				if (n_obs[rs,cs]) x[rs,cs] = x_true[rs,cs] / n_obs[rs,cs]
			}
		}
		x   = rowmin((rowmax((colshape(x,1), colshape(lbm,1))),
		              colshape(ubm,1)))
		x   = colshape(x, p)
		blocks = J(0,4,.)
		for (rs = 1; rs <= m; rs = rs + m_sub) {
			for (cs = 1; cs <= p; cs = cs + p_sub) {
				blocks = blocks \ (rs, min((rs + m_sub - 1, m)),
				                   cs, min((cs + p_sub - 1, p)))
			}
		}
		n_b  = rows(blocks)
		// (f_b) Size of the totals and known values, for the rounding floor
		// of the stopping rule and of the check
		f_b  = _tmpinvl2_norm(b_row \ b_col \ vals)
		// (x) Block-coordinate (Gauss–Seidel) sweeps on the full problem
		s1   = s2 = s3 = kx = J(0,0,.)
		kc   = .
		n_st = 0                                       // changes since a jump
		hk   = 0                                       // (kx, kc) before it
		qs_q = .                                       // last steady q, sweep
		qs_n = 0
		wait = 0                                       // no jump before it
		done = 0                                       // the rule was met
		f_q  = 1
		for (n_sweep = 1; n_sweep <= sweep_limit; n_sweep++) {
			x_prev = x
			models = CLSPL2(n_b)
			for (kb = 1; kb <= n_b; kb++) {
				rs = blocks[kb,1]; re = blocks[kb,2]
				cs = blocks[kb,3]; ce = blocks[kb,4]
				mb = re - rs + 1;  pb = ce - cs + 1
				x_rest = x                             // other blocks
				x_rest[|rs,cs \ re,ce|] = J(mb,pb,0)
				bs = (b_row - rowsum(x_rest))[rs::re]                          \
				     (b_col - colsum(x_rest)')[cs::ce]
				Ms = J(0,0,.)
				if (rows(cells)) {
					inb = (rr :>= rs) :& (rr :<= re) :&
					      (cc :>= cs) :& (cc :<= ce)
					if (any(inb)) {                    // the original rows
						loc = select((rr :- rs) :* pb :+ (cc :- cs) :+ 1, inb)
						bs  = bs \ select(vals, inb)
						Ms  = I(mb * pb)[loc, .]
					}
				}
				lbs = colshape(lbm[|rs,cs \ re,ce|], 1)
				ubs = colshape(ubm[|rs,cs \ re,ce|], 1)
				models[kb].solve("ap", J(0,0,.), J(0,0,.), Ms, bs, mb, pb,
				                 1, 1, 0, r, Z, rcond, tolerance,
				                 iteration_limit, final, cond_tolerance,
				                 bounded ? lbs : J(0,1,.),
				                 bounded ? ubs : J(0,1,.), ., scale)
				x[|rs,cs \ re,ce|]        = models[kb].x
				replaced[|rs,cs \ re,ce|] = J(mb,pb,
				    substr(models[kb].step1, 1, 13) == "not converged")
			}
			/* every cell within tol of its own scale (normwise, tol·max|x|  */
			/* stopped a 4x4 table with a cell of 1e8, a known unit diagonal */
			/* and x >= 0 after 23 sweeps at 1.40, 0.82 and 0.82 on the unit */
			/* diagonal; pytmpinv 5.0: 22 at 0.40), in units of its          */
			/* tolerance (<= 1: settled); an all-zero table stops at once    */
			t_x    = tl * _tmpinvl2_scale(x, b_row, b_col, cells, vals)
			fl_x   = _tmpinvl2_floor(x, f_b)
			change = _tmpinvl2_ratio(abs(x - x_prev), t_x, fl_x)
			/* a pending extrapolation (below) is kept if the sweep from it  */
			/* changed the table less than the sweep before it; otherwise    */
			/* the table before it is restored (early sweeps are not yet in  */
			/* their asymptotic contraction) and no extrapolation follows    */
			/* for 10 sweeps; a kept one does not end the sweeps (a sweep    */
			/* from it can barely move a cell that the next sweep moves 60   */
			/* times as much: a zero row stopped at 35 times its tolerance)  */
			jumped = hk
			if (hk) {
				hk   = 0
				n_st = 0
				if (change > kc & change < .) {
					x      = kx
					change = kc
					wait   = n_sweep + 10
					continue
				}
			}
			/* (q) a steady contraction of the last three sweeps: with q     */
			/* close to 1, a change within tolerance can leave an error of   */
			/* change·q/(1 - q) (on a table of 1e9 next to small cells,      */
			/* q = 0.97 stopped 20 times the tolerance away from the fit),   */
			/* so that the rule asks for that estimate; the last steady q    */
			/* counts for 10 sweeps (the ratios of a slow contraction        */
			/* fluctuate, and an extrapolation restarts the steps)           */
			s1   = s2
			s2   = s3
			s3   = x - x_prev
			n_st = min((n_st + 1, 3))
			q    = n_st < 3 ? . : _tmpinvl2_contraction(s1, s2, s3, t_x :+ fl_x)
			if (q < .) {
				qs_q = q
				qs_n = n_sweep
			}
			q_e  = n_sweep - qs_n < 10 ? qs_q : .
			f_q  = q_e < . ? max((1, q_e / (1 - q_e))) : 1
			if (change * f_q <= 1 & ! jumped) {
				done = 1
				break
			}
			/* (x) extrapolation of the steady contraction: the error decays */
			/* as q^k along the last step, and x + q/(1 - q)·(x - x_prev),   */
			/* clipped to the bounds, skips its tail; the next sweep starts  */
			/* from it, and the one after it decides convergence             */
			if (q < . & n_sweep >= wait & n_sweep + 1 < sweep_limit) {
				hk = 1
				kx = x
				kc = change
				x  = rowmin((rowmax((colshape(x + q / (1 - q) * s3, 1),
				                     colshape(lbm, 1))), colshape(ubm, 1)))
				x  = colshape(x, p)
			}
		}
		if (! done) {
			/* with the factor of a slow contraction (a change of 0.27 times */
			/* its tolerance alone read as settled)                          */
			n_sweep = sweep_limit
			printf("{txt}note: Reduced model: the block sweeps did not "       +
			       "converge in %g sweeps (largest change of a cell %s times " +
			       "its tolerance%s); increase sweep_limit.\n", n_sweep,
			       strtrim(strofreal(change, "%10.3e")),
			       f_q > 1 ? "; times q/(1 - q) = " + _tmpinvl2_g3(f_q)        +
			                 " of a slow contraction, "                        +
			                 strtrim(strofreal(change * f_q, "%10.3e")) : "")
		}
		/* (check) every total and known value of the full table; a settled  */
		/* sweep can still be far from the fit if the sweeps contract slowly */
		/* or if known values or bounds conflict with the totals. Totals     */
		/* that disagree cannot be met by any table (their least-squares fit */
		/* misses them, as in the full model), so that they are only         */
		/* reported in check                                                 */
		chk = _tmpinvl2_check(x, b_row, b_col, cells, vals, tl, f_b)
		if (done & chk[2] & chk[1] > 1 & chk[1] < .)
			printf("{txt}note: Reduced model: after %g sweeps, a total or "    +
			       "known value of the table is unmet by %s times its "       +
			       "tolerance, although the row and column totals agree "     +
			       "(known values or bounds that conflict with the totals, "  +
			       "or sweeps that stopped far from the fit); compare with "  +
			       "the full model.\n", n_sweep,
			       strtrim(strofreal(chk[1], "%10.3e")))
		X         = x
		sweeps    = n_sweep
		/* the sweeps settled and every block fit of the last sweep          */
		/* converged (False below if a cell is replaced)                     */
		converged = done & ! any(replaced)
		check     = (change * f_q, chk[1])
	}

	// enforce symmetry
	if (symmetric) {
		if (m != p) {
			errprintf("symmetric=True requires a square matrix (m == p).\n")
			exit(198)
		}
		X = 0.5 * (X + X')
		/* the residual of the returned table (the note above concerns the   */
		/* sweeps: the symmetrization can miss a known value whose mirror    */
		/* cell differs, as in the full model)                               */
		if (reduced[1] < .)
			check[2] = _tmpinvl2_check(X, b_row, b_col, cells, vals, tl,
			                           f_b)[1]
	}

	// (replaced) Replace non-converged and out-of-bound values
	lbm = colshape(lb, p)
	ubm = colshape(ub, p)
	replaced = replaced :| ((lbm :< .) :& (X :< lbm :- tl))                   :|
	                       ((ubm :< .) :& (X :> ubm :+ tl))
	if (symmetric) replaced = replaced :| replaced'
	if (keep)      replaced = J(m,p,0)
	else {
		for (rs = 1; rs <= m; rs++) {
			for (cs = 1; cs <= p; cs++) {
				if (replaced[rs,cs]) X[rs,cs] = replace_value
			}
		}
	}
	/* a replaced cell is not a settled one (converged with 9 cells of .,    */
	/* as a block fit of the last sweep did not converge)                    */
	if (reduced[1] < . & any(replaced)) {
		converged = 0
		check[2]  = .
	}
	return(models)
}

void _tmpinvl2_show(`RS' c, `RS' dc, `RS' dr)
{
	/*
		--
		void _tmpinvl2_show(converged, change, residual)
		                      -  -
		display e(converged), e(check_change) and e(check_residual) of a
		reduced model, as the summary of clspl2

		returns: nothing
	*/
	`RS' k, v
	`SS' f
	printf("\n{res}Convergence of the Sweeps:\n")
	printf("  {txt}%-20s{res}%16s\n", "Converged:",
	       c >= . ? "." : (c ? "True" : "False"))
	for (k = 1; k <= 2; k++) {
		v = k == 1 ? dc : dr
		f = abs(v) >= 1e-5 & abs(v) < 1e6 ? "%10.4f" : "%10.3e"
		printf("  {txt}%-20s{res}%16s\n",
		       (k == 1 ? "Check (change):" : "Check (residual):"),
		       v >= . ? "." : sprintf(f, v))
	}
}

class CLSPL2 scalar _tmpinvl2_get(`CR' models, `RS' k)
{
	/*
		--
		CLSP = class CLSPL2 scalar _tmpinvl2_get(models, k)
		                      -  -
		the k-th (block) model (an element of a class array cannot be
		assigned in interactive Mata)

		returns: (models[k])                                             (1 x 1)
	*/
	return(models[k])
}

`RS' _tmpinvl2_norm(`RV' v)
{
	/*
		--
		f = `RS' _tmpinvl2_norm(v)
		                      -  -
		‖v‖₂, scaled by max|v| (unscaled, it overflowed for entries above
		1.3e154 and underflowed below 1e-154); 0 for an all-zero v

		returns: (‖v‖₂)                                                  (1 x 1)
	*/
	`RS' s
	s = max((0, max(abs(v))))
	return(s > 0 ? s * norm(v / s) : 0)
}

void _tmpinvl2_terms(`RM' x, `RV' b_row, `RV' b_col, `RV' cells,
					 `RV' vals, `RV' t_row, `RV' t_col, `RV' t_val)
{
	/*
		--
		void _tmpinvl2_terms(x, b_row, b_col, cells, vals, t_row, t_col, t_val)
		                      -  -
		the terms |b_k| + Σ|x_ij| of the row totals, the column totals and the
		known values (cells `cells` of x row by row, values `vals`)

		returns: t_row (m x 1), t_col (p x 1) and t_val (k x 1)
	*/
	`RM' a
	a     = abs(x)
	t_row = abs(b_row) + rowsum(a)
	t_col = abs(b_col) + colsum(a)'
	t_val = rows(cells) ? abs(vals) + colshape(a, 1)[cells] : J(0,1,.)
}

`RM' _tmpinvl2_scale(`RM' x, `RV' b_row, `RV' b_col, `RV' cells, `RV' vals)
{
	/*
		--
		s = `RM' _tmpinvl2_scale(x, b_row, b_col, cells, vals)
		                      -  -
		the scale of each cell for the stopping rule of the sweeps: the larger
		of |x_ij| and the smallest terms of its row, column and known values.
		A cell enters its row, its column and its known values; a change within
		tolerance of the smallest of them meets each of them to its own scale
		(a cell of 1e-3 in a row of 1 is held to 1, a cell of 1 in a row of 1
		next to a row of 1e8 is held to 1, not to 1e8). Cells that tend to 0
		keep the scale of their row or column.

		returns: (s)                                                     (m x p)
	*/
	`RS' k
	`RV' t_row, t_col, t_val, s_val
	`RM' a, r, c, s
	_tmpinvl2_terms(x, b_row, b_col, cells, vals, t_row, t_col, t_val)
	a = abs(x)
	r = t_row * J(1,cols(x),1)
	c = J(rows(x),1,1) * t_col'
	s = r :* (r :<= c) + c :* (r :> c)
	if (rows(cells)) {                                 // repeated: smallest
		s_val = J(rows(x) * cols(x),1,maxdouble())
		for (k = 1; k <= rows(cells); k++) {
			if (t_val[k] < s_val[cells[k]]) s_val[cells[k]] = t_val[k]
		}
		s_val = colshape(s_val, cols(x))
		s     = s :* (s :<= s_val) + s_val :* (s :> s_val)
	}
	return(a :* (a :>= s) + s :* (a :< s))
}

`RS' _tmpinvl2_floor(`RM' x, `RS' f_b)
{
	/*
		--
		fl = `RS' _tmpinvl2_floor(x, f_b)
		                      -  -
		the rounding floor 30·eps·max(‖b‖₂, max|x|) of the sweeps. The block
		fits round the totals minus the other blocks and their own rows at the
		scale of the largest of them, and the rounding error of a cell of 1e8
		reaches the small cells of its rows and columns through the next block
		fits; 30·eps·f is the floor of the row check of CLSP. It scales with
		the units (a table in units of 1e-9 does not stop after one sweep), and
		is 0 for an all-zero table.

		returns: (fl)                                                    (1 x 1)
	*/
	return(30 * epsilon(1) * max((f_b, max(abs(x)))))
}

`RS' _tmpinvl2_ratio(`RM' d, `RM' t, `RS' fl)
{
	/*
		--
		r = `RS' _tmpinvl2_ratio(d, t, fl)
		                      -  -
		max d_k / (t_k + fl), the largest change or residual d in units of its
		tolerance t + fl (0 for none, maxdouble() for a nonzero d with a zero
		tolerance)

		returns: (r)                                                     (1 x 1)
	*/
	`RM' tol, r
	tol = t :+ fl
	r   = (tol :> 0) :* (d :/ (tol + (tol :<= 0)))                            +
	      (tol :<= 0) :* (d :> 0) * maxdouble()
	return(max((0, max(r))))
}

`RS' _tmpinvl2_contraction(`RM' s1, `RM' s2, `RM' s3, `RM' t)
{
	/*
		--
		q = `RS' _tmpinvl2_contraction(s1, s2, s3, t)
		                      -  -
		the factor q by which the last three steps of the sweeps (s1, s2, s3)
		contract, or missing if they do not contract steadily. Each step is
		measured by the root mean square of its cells in units of their
		tolerances t (of the last sweep, so that a cell that tends to 0 does not
		shrink its own unit); q is steady if 0.5 <= q < 1 and the two ratios
		differ by at most 0.25·(1 - q), which bounds the error of q/(1 - q) by
		about a quarter.

		returns: (q)                                                     (1 x 1)
	*/
	`RS' n, c1, c2, c3, q
	`RM' u
	n  = rows(t) * cols(t)
	u  = t + (t :<= 0)                                 // 1 for t = 0
	c1 = sqrt(sum(((t :> 0) :* (s1 :/ u)) :^ 2) / n)
	c2 = sqrt(sum(((t :> 0) :* (s2 :/ u)) :^ 2) / n)
	c3 = sqrt(sum(((t :> 0) :* (s3 :/ u)) :^ 2) / n)
	if (c1 <= 0 | c2 <= 0) return(.)
	q  = c3 / c2
	return(0.5 <= q & q < 1 & abs(q - c2 / c1) <= 0.25 * (1 - q) ? q : .)
}

`RR' _tmpinvl2_check(`RM' x, `RV' b_row, `RV' b_col, `RV' cells, `RV' vals,
					 `RS' tol, `RS' f_b)
{
	/*
		--
		chk = `RR' _tmpinvl2_check(x, b_row, b_col, cells, vals, tol, f_b)
		                      -  -
		the largest residual of a total or known value of x in units of its
		tolerance (<= 1: met; missing for a missing cell) and whether the row
		and column totals agree. The tolerance of an equation is
		sqrt(tol)·(its terms), as the row check of CLSP, plus 4 times the
		tolerances of the stopping rule of its cells, 4·Σ(tol·s_ij + floor): a
		settled cell lies within about one of them of the fit, or within
		q/(1 - q) <= 4 of them if its own contraction q <= 0.8 is slower than
		the one measured. The totals agree if their sums differ by at most the
		smallest tolerance of a total: the least-squares fit then misses no
		total by more than that difference (if the bounds and known values
		admit a table that meets all totals but one).

		returns: (residual, agree)                                       (1 x 2)
	*/
	`RV' t_row, t_col, t_val, tol_k, e
	`RM' t_x
	_tmpinvl2_terms(x, b_row, b_col, cells, vals, t_row, t_col, t_val)
	t_x   = 4 * (tol * _tmpinvl2_scale(x, b_row, b_col, cells, vals)         :+
	             _tmpinvl2_floor(x, f_b))
	tol_k = sqrt(tol) * t_row + rowsum(t_x) \ sqrt(tol) * t_col + colsum(t_x)'
	e     = abs(rowsum(x) - b_row) \ abs(colsum(x)' - b_col)
	if (rows(cells)) {
		tol_k = tol_k \ sqrt(tol) * t_val + colshape(t_x, 1)[cells]
		e     = e     \ abs(colshape(x, 1)[cells] - vals)
	}
	return((hasmissing(x) ? . : _tmpinvl2_ratio(e, tol_k, 0),
	        abs(sum(b_row) - sum(b_col)) <=
	        min(tol_k[|1 \ rows(x) + cols(x)|])))
}

`SS' _tmpinvl2_g3(`RS' v)
{
	/*
		--
		s = `SS' _tmpinvl2_g3(v)
		                      -  -
		v > 0 with three significant digits, as Python's format "{:.3g}"
		(e.g. 4.56, 12.3, 1.23e+03)

		returns: (s)                                                     (1 x 1)
	*/
	`RS' e
	`SS' s
	if (v >= . | v <= 0) return(strofreal(v))
	s = strtrim(sprintf("%9.2e", v))
	e = strtoreal(substr(s, strpos(s, "e") + 1, .))    // exponent, rounded
	if (e < -4 | e >= 3) {
		s = regexr(regexr(s, "0+e", "e"), "[.]e", "e")
	}
	else {
		s = strtrim(sprintf("%20." + strofreal(2 - e) + "f", v))
		if (strpos(s, ".")) s = regexr(regexr(s, "0+$", ""), "[.]$", "")
	}
	return(s)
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
* an extra line to even the total number
