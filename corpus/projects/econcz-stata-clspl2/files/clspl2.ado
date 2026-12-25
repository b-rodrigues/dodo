*! version 2.1.0  05dec2026  I I Bolotov
program define clspl2, eclass byable(recall)
	version 16.0
	/*
		Convex Least Squares Programming (CLSP) is a two-step estimator for
		underdetermined, ill-posed or structurally constrained least-squares
		problems. Step 1 computes a pseudoinverse estimate, with bounds on the
		unknowns and signed slacks enforced by bounded-variable least squares;
		Step 2 selects, among the solutions with the same fit, the one closest
		to the pseudoinverse estimate in the L2 norm (the Ridge case, α = 1),
		solved exactly in Mata, polished and verified, each row and variable in
		its own terms. All rows are least-squares rows; only the bounds and the
		slack signs are enforced exactly. The command follows the methodology
		of pyclsp 5.1.0 and reports condition numbers, partial R², the NRMSE,
		bootstrap or Monte Carlo t-tests on the NRMSE and sensitivity bands.

		Author: Ilya Bolotov, MBA, Ph.D.
		Date: 5 December 2026
	*/
	tempname vars
	// replay last result
	if replay() {
		if _by() {
			error 190
		}
		cap conf mat e(z)
		if _rc {
			di as err "results of clspl2 not found"
			exit 301
		}
		_summary									   // print summary
		exit 0
	}
	// syntax
	syntax																	///
	[anything] [if] [in], [													///
		b(string) Constraints(string) Slackvars(string) MODel(string)		///
		m(int 0) p(int 0) i(int 1) j(int 1) ZERODiagonal r(int 1) Z(name)	///
		RCOND(real  0) TOLerance(real -1) ITERationlimit(int 0) noFINAL		///
		LOWERbound(string) UPPERbound(string) SLACKSign SCALE				///
		CONDTOLerance(real 1e-14) nested x POST ESAMPLE(varname) *			///
	]
	// adjust and preprocess options for the CLSPL2 Mata class
	if (`"`options'"' != "" & ! ustrregexm(`"`anything'"', "^estat", 1))      {
		di as err `"option `options' not allowed"'
		exit 198
	}
	// bounds as typed, at full double precision
	_fullnumlist lowerbound   `"`lowerbound'"'
	_fullnumlist upperbound   `"`upperbound'"'
	if           ustrregexm( `"`anything'"',       "^estat",     1)           {
		_estat `=ustrregexrf(`"`anything'"',       "^estat", "", 1)', `options'
		exit 0
	}
	if ("`post'"                                             != "")           {
		if ("`nested'"                                       == "")           {
			di as err "option post requires option nested"
			exit 198
		}
		tempvar              touse		   /* the Mata object CLSP is posted */
		qui g  byte         `touse'  = 1   /* (e.g. a block of tmpinvl2)     */
		if ("`esample'"                                      != "")         ///
		qui replace         `touse'  = `esample'
		_post, touse(`touse') cmdline(`"clspl2  `0'"') `nested' `x'
		exit 0
	}
	if ("`b'"                                                == "")           {
		di as err "option b() required"
		exit 198
	}
	if ("`b'"                                                != "")           {
			   cap unab varlist :     `b',         max(1)
		loc rc =   _rc
		if _rc cap conf mat           `b'
		else       loc  b             `varlist'
		if _rc     &  `rc' != 103 {
			di as err                 "b: `b'"
			di as err                 "invalid varname or matrix"
			exit cond(`rc' == 103, 103, 198)
		}
		else       if `rc' == 103 error 103
	}
	if ("`constraints'"                                      != "")           {
			   cap unab varlist :     `constraints'
		if _rc cap conf mat           `constraints'
		else       loc  constraints   `varlist'
		if _rc                                                                {
			di as err                 "constraints: `constraints'"
			di as err                 "invalid varlist or matrix"
			exit 198
		}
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
			   cap unab varlist :     `model'
		if _rc cap conf mat           `model'
		else       loc  model         `varlist'
		if _rc                                                                {
			di as err                 "model: `model'"
			di as err                 "invalid varlist or matrix"
			exit 198
		}
	}
	if (`m' <  0 | `p' <  0 | `i' <  0 | `j' <  0)                            {
		di as err "m(), p(), i() and j() must be non-negative"
		exit 198
	}
	if (`r' <  1 | `iterationlimit'          <  0)                            {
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
	foreach name in     `constraints' `slackvars' `model' `b'                 {
		cap conf var    `name'
		if ! _rc sca    `vars'    =   `vars' +  " `name'"
	}
	tempvar              touse
	mark                `touse'  `if' `in'
	markout             `touse'  `=   `vars''
	mata: problem = "general"
	mata: if (ustrregexm(`"`anything'"',                       "ap|tm", 1)) ///
		  problem =      "ap";;
	mata: if (ustrregexm(`"`anything'"',                     "cmls|rp", 1)) ///
		  problem =    "cmls";;
	mata:     C = J(0,0,.)
	if  "`constraints'"  != ""                                                {
		mata: if (! hasmissing( _st_varindex(tokens("`constraints'"    )))) ///
			  C =   st_data(.,  _st_varindex(tokens("`constraints'"    )),  ///
			                                        "`touse'"             );;
		mata: if (J(0,0,.)        !=      st_matrix("`constraints'"      )) ///
			  C =                         st_matrix("`constraints'"       );;
	}
	mata:     S = J(0,0,.)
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
	mata:     b  =J(0,0,.)
	if  "`b'"            != ""                                                {
		mata: if (! hasmissing( _st_varindex(tokens("`b'"              )))) ///
			  b =   st_data(.,  _st_varindex(tokens("`b'"              )),  ///
			                                        "`touse'"             );;
		mata: if (J(0,0,.)        !=      st_matrix("`b'"                )) ///
			  b =                         st_matrix("`b'"                 );;
	}
	mata: m              =  `m'                    ? `m'                  : .
	mata: p              =  `p'                    ? `p'                  : .
	mata: i              =  `i'                    ? `i'                  : 1
	mata: j              =  `j'                    ? `j'                  : 1
	mata: zero_diagonal  = "`zerodiagonal'" != ""  ?  1                   : 0
	mata: r              =  `r'                    ? `r'                  : 1
	mata:     Z  =J(0,0,.)
	if  "`z'"            != ""                                                {
		mata: if (J(0,0,.)        !=      st_matrix("`z'"                )) ///
			  Z  =                        st_matrix("`z'"                 );;
	}
	mata: rcond          =  `rcond'           /* 0: default, -1: tolerance   */
	mata: tolerance      =  `tolerance'     >   0  ? `tolerance'          : .
	mata: iteration_limit=  `iterationlimit'       ? `iterationlimit'     : .
	mata: final          = "`final'"        != ""  ?  0                   : 1
	mata: lowerbound     =  J(0,1,.)
	mata: upperbound     =  J(0,1,.)
	if ("`lowerbound'"                                       != "")         ///
	mata: lowerbound     =  strtoreal(tokens("`lowerbound'"))'
	if ("`upperbound'"                                       != "")         ///
	mata: upperbound     =  strtoreal(tokens("`upperbound'"))'
	mata: slack_sign     = "`slacksign'"    != ""  ?  1                   : 0
	mata: scale          = "`scale'"        != ""  ?  1                   : 0
	// estimate with the help of the CLSPL2 Mata class
	mata: if (b == J(0,0,.))                                   {            ///
		      errprintf("RHS error: b() is misspecified\n");                ///
		      exit(198);                                                    ///
		  };;
	mata: if (C == J(0,0,.) & M == J(0,0,.) & m == . & p == .) {            ///
		      errprintf("LHS error: all of constraints(), model(), m() " +  ///
		                "and p() are misspecified\n");                      ///
		      exit(198);                                                    ///
		  };;
	mata: CLSP = CLSPL2();                                                  ///
		  CLSP.solve(problem, C, S, M, b, m, p, i, j, zero_diagonal,        ///
		                      r, Z, rcond, tolerance, iteration_limit,      ///
		                      final, `condtolerance', lowerbound,           ///
		                      upperbound, slack_sign, scale)
	mata: mata drop           C  S  M  b  m  p  i  j  zero_diagonal         ///
		                      r  Z  rcond  tolerance  iteration_limit       ///
		                      final lowerbound upperbound slack_sign scale  ///
		                      problem
	_post, touse(`touse') cmdline(`"clspl2  `0'"') `nested' `x'
end

program define _post, eclass
	version 16.0
	// syntax
	syntax, TOUSE(name) CMDLINE(string asis) [nested x]
	// make the command metadata (clspl2 can be both standalone and nested)
	if ("`nested'" != "" & `"`e(cmdline)'"' != "") loc cmdline `"`e(cmdline)'"'
	else                                           loc cmdline   `cmdline'
	loc cmd              =   cond("`nested'"!= ""  & "`e(cmd)'"      != "", ///
								  "`e(cmd)'",        "clspl2             ")
	loc estat_cmd        =   cond("`nested'"!= ""  & "`e(estat_cmd)'"!= "", ///
								  "`e(estat_cmd)'",  "clspl2 estat       ")
	loc title            =   cond("`nested'"!= ""  & "`e(title)'"    != "", ///
								  "`e(title)'",      "CLSP estimation    ")
	if  "`nested'" !=  ""                                                   ///
	foreach  s   in    full model_n model_i reduced sweeps /* tmpinvl2 */     {
		loc           `s' "`e(`s')'"
	}
	mata: st_eclear()                                  // store results
	eret post,         esample(`touse')
	qui  count   if    e(sample)
	eret sca N      =  r(N)
	foreach  s   in    iteration_limit r r_max rcond tolerance alpha rank	///
					   rho residual kappaC kappaB kappaA r2_partial nrmse	///
					   nrmse_partial slack_sign scale n_fixed tol_v			///
					   kkt_error bound_error eq_error m p i j zero_diagonal	///
					   cond_tolerance                                         {
		_store  `s',   r(e) t(scalar)
	}
	foreach  s   in    cmdline cmd estat_cmd  title                         ///
					   full model_n model_i reduced sweeps /* tmpinvl2 */     {
		eret loc      `s' ``s''
	}
	if ("`nested'" !=  "" & "`e(cmd)'" ==  "clspl2")   error 199
	foreach  s   in    final seed distribution problem step1 rho_source		///
					   final_status solver retry polish                       {
		_store  `s',   r(e) t(macro )
	}
	foreach  s   in    A A_base C_idx S_idx b Z zhat0 zhat z x y			///
					   sv_discarded x_lb x_ub z_lower z_upper x_lower		///
					   x_upper y_lower y_upper                                {
		_store  `s',   r(e) t(matrix)
	}
	if ("`nested'" !=  "" & "`x'"      !=  ""      )                        ///
	mata: st_matrix("e(X)",       st_matrix("e(x)"))
	_summary, noread								   // store summary
end

program define _estat, eclass
	version 16.0
	tempname tmp warnings error bar
	// assert last result
	cap conf mat e(z)
	if _rc {
		di as err "results of clspl2 not found"
		exit 301
	}
	// syntax
	syntax																	///
	[anything], [															///
		RESET THRESHold(real 0) BAR HBAR MATrix(name) NCOLs(int 1)			///
		SAMPLEsize(int 50) SEED(int -1) DISTribution(string) PARTial		///
		SIMulate Level(cilevel)												///
	]
	// adjust and preprocess options for the CLSPL2 Mata class
	if ("`anything'"                                         == "")           {
		di as err "subcommand required"
		exit 321
	}
	if (`threshold'                          <  0)                            {
		di as err "threshold() must be non-negative"
		exit 198
	}
	if ("`bar'"               != "" & "`hbar'"               != "")           {
		di as err "must specify either bar or hbar option"
		exit 198
	}
	loc   matrix         = cond("`matrix'"  != "",  "`matrix'", "rmsa_i")
	mata: reset          = "`reset'"        != ""  ?  1                   : 0
	mata: threshold      =  `threshold'
	mata: sample_size    =  `samplesize'
	mata: seed           =  `seed'          >=  0  ? `seed'               : .
	mata: distribution   = "`distribution'"
	mata: partial        = "`partial'"      != ""  ?  1                   : 0
	mata: simulate       = "`simulate'"     != ""  ?  1                   : 0
	// compute the structural correlogram of the CLSP constraint system
	if  ustrregexm( `"`anything'"',                "^corr",      1)           {
		_read
		mata: (void) CLSP.corr(reset, threshold)       // store results
		foreach  s   in    rmsa rmsa_failures                                 {
			_store  `s',   r(e) t(scalar)
		}
		foreach  s   in    rmsa_i rmsa_dkappaC rmsa_dkappaB rmsa_dkappaA	///
						   rmsa_dnrmse rmsa_dzhat rmsa_dz rmsa_dx             {
			_store  `s',   r(e) t(matrix)
		}
		_summary, noread							   // store summary
		if "`bar'"      != ""  |											///
		   "`hbar'"     != ""                                                 {
			loc b        = cond("`bar'" != "",    "bar", "hbar")
			tempname f
			mkf     `f'
			frame   `f':   qui svmat    e(`matrix'), n(`matrix')
			frame   `f':   qui g constraint    = _n
			frame   `f':   if `: colsof e(`matrix')' < 2 ren `matrix'* `matrix'
			loc j    = 1							   // plot result
			frame   `f':   foreach var of varl               `matrix'*        {
				graph `b' `var', over(constraint) title("`var'")			///
								 name(_clsp`j', replace) nodraw
				loc  g "`g' _clsp`j'"
				loc  ++j
			}
			graph combine   `g', cols(`ncols'   )							///
								 name(`matrix', replace) nodraw
			graph drop      `g'
			graph display   `matrix'
		}
		exit 0
	}
	// perform bootstrap or Monte Carlo t-tests on the NRMSE statistic from the
	// CLSP estimator
	if  ustrregexm( `"`anything'"',                "^ttest",     1)           {
		_read
		mata: (void) CLSP.ttest(reset, sample_size, seed, distribution,     ///
			                    partial,  simulate)    // store results
		foreach  s   in    nrmse_ttest                                        {
			_store  `s',   r(e) t(matrix)
		}
		foreach  s   in    nrmse_ttest_failures                               {
			_store  `s',   r(e) t(scalar)
		}
		foreach  s   in    seed distribution                                  {
			_store  `s',   r(e) t(macro )
		}
		tempname f
		mkf     `f'
		frame   `f':   qui svmat    e(nrmse_ttest), n(nrmse_ttest)
		frame   `f':   ren            nrmse_ttest*    nrmse_ttest
		frame   `f':   qui sum
		loc t   `r(N)' `r(mean)' `r(sd)'									///
				`=cond("`partial'" != "",e(nrmse_partial),e(nrmse))'
		_summary, noread							   // store summary
		if `: word 1 of `t'' > 1 & real("`: word 4 of `t''") < .			///
		ttesti  `t', l(`level')						   // print ttest
		exit 0
	}
	di as err "{bf:estat `anything'} not valid"
	exit 321
end

program define _read, sclass
	version 16.0
	// scalars, macros and matrices in e()
	mata: CLSP =  CLSPL2()
	foreach  s   in    iteration_limit r r_max rcond tolerance alpha rank	///
					   rho residual kappaC kappaB kappaA rmsa rmsa_failures	///
					   r2_partial nrmse nrmse_partial slack_sign scale		///
					   n_fixed tol_v kkt_error bound_error eq_error m p i j	///
					   zero_diagonal nrmse_ttest_failures cond_tolerance      {
		cap mata: CLSP.`s'     =  (tmp=st_numscalar("e(`s')")) != J(0,0,.)  ///
			                      ? tmp : .
	}
	foreach  s   in    final seed distribution problem step1 rho_source		///
					   final_status solver retry polish                       {
			 if       "`s'"    == "final"									///
		cap mata: CLSP.`s'     =  st_global("e(`s')") == "True" ? 1 : 0
		else if       "`s'"    == "seed"									///
		cap mata: CLSP.`s'     =  strtoreal(st_global("e(`s')"))
		else																///
		cap mata: CLSP.`s'     =  st_global("e(`s')")
	}
	foreach  s   in    A A_base C_idx S_idx b Z zhat0 zhat z x y			///
					   sv_discarded x_lb x_ub rmsa_i rmsa_dkappaC			///
					   rmsa_dkappaB rmsa_dkappaA rmsa_dnrmse rmsa_dzhat		///
					   rmsa_dz rmsa_dx nrmse_ttest z_lower z_upper x_lower	///
					   x_upper y_lower y_upper                                {
		loc tmp                =  cond("`s'" == "b", "rhs", "`s'")
		cap mata: CLSP.`s'     =  st_matrix("e(`tmp')")
	}
	cap mata: CLSP.x_lb        =  editmissing(CLSP.x_lb, -maxdouble())
	cap mata: CLSP.x_ub        =  editmissing(CLSP.x_ub,  maxdouble())
end

program define _reorder, eclass
	version 16.0
	loc rows =  e(C_idx)[1, 1]
	loc cols =  e(C_idx)[1, 2]
	// scalars, macros and matrices in e()
	foreach  s   in    N iteration_limit r r_max rcond tolerance alpha rank	///
					   rho residual kappaC kappaB kappaA rmsa rmsa_failures	///
					   r2_partial nrmse nrmse_partial nrmse_ttest_failures	///
					   slack_sign scale n_fixed tol_v kkt_error bound_error	///
					   eq_error m p i j zero_diagonal                         {
		cap mata:      st_numscalar("e(`s')",      st_numscalar("e(`s')"),  ///
									anyof(("iteration_limit", "r_max", "m",	///
										   "p", "i", "j", "zero_diagonal",	///
										   "tol_v", "rmsa_failures",		///
										   "nrmse_ttest_failures"), "`s'")	///
									?      "hidden" :"visible"          )
	}
	foreach  s   in    distribution seed final model_n model_i reduced		///
					   sweeps full title estat_cmd cmd cmdline problem		///
					   step1 rho_source final_status solver retry polish      {
		cap mata:         st_global("e(`s')",         st_global("e(`s')"),  ///
									anyof(("full", "reduced", "problem"),	///
										   "`s'")							///
									?      "hidden" :"visible"          )
	}
	foreach  s   in    y_upper y_lower x_upper x_lower z_upper z_lower		///
					   nrmse_ttest rmsa_dx rmsa_dz rmsa_dzhat rmsa_dnrmse	///
					   rmsa_dkappaA rmsa_dkappaB rmsa_dkappaC rmsa_i x_ub	///
					   x_lb sv_discarded y x z zhat zhat0 X Z rhs S_idx		///
					   C_idx A_base A                                         {
		cap conf mat e(`s')
		if      _rc                   continue
		mata:             st_matrix("e(`s')",         st_matrix("e(`s')"),  ///
									anyof(("Z","rhs","C_idx","S_idx","A",	///
										   "A_base","sv_discarded"),"`s'")|	///
									ustrregexm("`s'","(rmsa|ttest)",   1)   ///
									?      "hidden" :"visible"          )
		if      inlist(  "`s'",        "X","x","x_lower","x_upper"      )	///
		mata:   st_local( "x" ,     cols(st_matrix("e(`s')")) ==  1         ///
			                               ?      `","`s'""'      :  "" )
		if               "`x'" == ""  continue   /* skip if non-vector       */
		if      inlist(  "`s'", "sv_discarded", "x_lb", "x_ub", "S_idx" )	///
		continue
		mata:   tmp =           st_matrixrowstripe("e(`s')"             )
			 if inlist(  "`s'", "A","A_base","rhs"                      )	///
		mata:   tmp[.,          1] =             J( rows(tmp),    1, "M");  ///
			    if (`rows') tmp[1..`rows', 1] =  J(`rows',        1, "C");;
		else if inlist(  "`s'", "C_idx"                                 )	///
		mata:   tmp =                             ("",               "C");
		else if inlist(  "`s'", "Z","zhat","zhat0","z","z_lower",		///
								"z_upper"                            `x')	///
		mata:   tmp[.,          1] =             J( rows(tmp),    1, "S");  ///
			    if (`cols') tmp[1..`cols', 1] =  J(`cols',        1, "C");;
		else if inlist(  "`s'", "y","y_lower","y_upper"                 )	///
		mata:   tmp[.,          1] =             J( rows(tmp),    1, "S");
		mata:                   st_matrixrowstripe("e(`s')",                ///
			                    /* row    stripes     */ tmp            )
		mata:   tmp =           st_matrixcolstripe("e(`s')"             )
			 if inlist(  "`s'", "A","A_base","Z"                        )	///
		mata:   tmp[.,          1] =             J( rows(tmp),    1, "S");  ///
			    if (`cols') tmp[1..min((`cols', rows(tmp))), 1] =			///
			                    J(min((`cols', rows(tmp))),   1, "C");;
		else if inlist(  "`s'", "C_idx"                                 )	///
		mata:   tmp =                             ("","rows")\("","cols");
		else																///
		mata:   tmp =                             ("",             "`s'");
		mata:                   st_matrixcolstripe("e(`s')",                ///
			                    /* column stripes     */ tmp            )
	}
	// macros and matrices in r()
	foreach  s   in    inverse x_bounds                                       {
		mata:             st_global("r(`s')",         st_global("r(`s')"))
	}
	foreach  s   in    y_upper y_lower x_upper x_lower z_upper z_lower		///
					   rmsa_dx rmsa_dz rmsa_dzhat rmsa_dnrmse rmsa_dkappaA	///
					   rmsa_dkappaB rmsa_dkappaC rmsa_i                       {
		mata:             st_matrix("r(`s')",         st_matrix("r(`s')"))
		cap conf mat r(`s')
		if _rc   continue
		mata:                   st_matrixrowstripe("r(`s')",  ("","`s'" ))
		mata:                   st_matrixcolstripe("r(`s')",                ///
			                                      ("","min" )\("","max" )\  ///
			                                      ("","mean")\("","sd"  ))
	}
end

program define _store, sclass
	version 16.0
	// syntax
	syntax name, Result(string) Type(string)
	loc result =             substr(strlower("`result'"),             1, 1)
	loc type   =          strproper(strlower("`type'"                    ))
	// scalars, macros and matrices in e() and r()
	mata:     st_local("_fun",     ("numscalar",   "global",  "matrix"   )[ ///
		               selectindex(("Scalar",      "Macro",   "Matrix"   )  ///
		                           :==                          "`type'")])
	loc tmp    =             cond("`namelist'" == "b", "rhs", "`namelist'")
	if       inlist("`namelist'", "x_lb", "x_ub")							///
	cap mata: st_matrix("`result'(`tmp')", editvalue(editvalue(CLSP.`tmp',  ///
		                                   -maxdouble(), .), maxdouble(), .))
	else if  inlist("`namelist'", "C_idx", "S_idx")							///
	cap mata: st_matrix("`result'(`tmp')",                CLSP.`tmp')
	else if  "`namelist'" =="final"											///
	cap mata: st_global("`result'(`tmp')", ("False","True")[CLSP.final+1]   )
	else if  "`namelist'" =="seed"											///
	cap mata: st_global("`result'(`tmp')", strofreal(CLSP.seed, "%21.0g"))
	else																	///
	cap mata: st_`_fun'("`result'(`tmp')",                  CLSP.`namelist')
	if _rc																	///
	cap mata: st_`_fun'("`result'(`tmp')",         "`type'" != "Macro"      ///
		                                           ? . : ""               )
end

program define _summary, sclass
	version 16.0
	tempname tmp
	if "`1'" == ""    _read
	mata:    st_rclear()                               // store results
	mata:    st_global("r(inverse)",  CLSP.inverse())
	mata:    st_global("r(x_bounds)", CLSP.x_bounds())
	foreach  s   in    rmsa_i rmsa_dkappaC rmsa_dkappaB rmsa_dkappaA		///
					   rmsa_dnrmse rmsa_dzhat rmsa_dz rmsa_dx				///
					   z_lower z_upper x_lower x_upper y_lower y_upper        {
		cap mata: st_matrix("r(`s')",(tmp=min(CLSP.`s'),max(CLSP.`s'),      ///
			                                  mean(colshape(CLSP.`s', 1)),  ///
			                         sqrt(variance(colshape(CLSP.`s', 1)))) ///
			                         != J(1,4,.) ? tmp :(regexm("`s'","^y") ///
			                                     ? tmp : J(0,0,.)        ))
		qui mata:                    if (st_matrix("r(`s')")  ==  J(0,0,.)) ///
			      st_matrix("r(`s')",                             J(1,4,.));;
	}
	cap mata: mata drop CLSP
	_reorder
	if ("`e(cmd)'" == "tmpinvl2"     &  "`e(full)'" != "True")				///
	di as  res  _n                                               "Reduced "	///
	   ustrregexrf(strproper("`e(title)'"), "tm\w+", "TMPinv", 1) " Model:"	///
	   as  txt  _n  %-20s                                     "  Position:"	///
	   as  res      %18s                    " `e(model_i)' of `e(model_n)'"	///
	   as  txt  _n  %-20s                                     "  Sweeps:"	///
	   as  res      %18s                                       " `e(sweeps)'"
	loc p  "partial"
	di as  res  _n "Estimator Configuration:"		   // print results
	mata:  display(_sprint("Generalized inverse",  st_global("r(inverse)"  )))
	mata:  display(_sprint("Iterations (r)",  _int(st_numscalar("e(r)"     ))))
	mata:  display(_sprint("Tolerance",         st_numscalar("e(tolerance)")))
	mata:  display(_sprint("Final correction",     st_global("e(final)"    )))
	mata:  display(                                usubinstr(               ///
				  _sprint("Regularization (a)", st_numscalar("e(alpha)")),  ///
				  "(a)",  "(α)",  .                                         ))
	mata:  display(_sprint("Bounds (x)",           st_global("r(x_bounds)" )))
	mata:  display(_sprint("Slack sign (S ≥ 0)",  ("False","True")[        ///
		                                   st_numscalar("e(slack_sign)") + 1]))
	mata:  display(_sprint("Column scaling",      ("False","True")[        ///
		                                   st_numscalar("e(scale)"     ) + 1]))
	mata:  display(_sprint("Fixed variables", _int(st_numscalar("e(n_fixed)"))))
	di as  res  _n "Numerical Stability:"
	mata:  display(_sprint("kappaC",            st_numscalar("e(kappaC)"   )))
	mata:  display(_sprint("kappaB",            st_numscalar("e(kappaB)"   )))
	mata:  display(_sprint("kappaA",            st_numscalar("e(kappaA)"   )))
	mata:  display(_sprint("rank",            _int(st_numscalar("e(rank)"  ))))
	cap conf sca e(rmsa)
	loc corr = ! _rc
	if `corr'																///
	mata:  display(_sprint("rmsa",              st_numscalar("e(rmsa)"     )))
	if `corr'																///
	foreach s in   rmsa_i rmsa_dkappaC rmsa_dkappaB rmsa_dkappaA			///
				   rmsa_dnrmse rmsa_dzhat rmsa_dz rmsa_dx                     {
		mata: display(_sprint(usubstr("`s'", 6, .), st_matrix("r(`s')"     )))
	}
	di as  res  _n "Goodness of Fit:"
	mata:  display(_sprint("r2_`p'",            st_numscalar("e(r2_`p')"   )))
	mata:  display(_sprint("nrmse",             st_numscalar("e(nrmse)"    )))
	mata:  display(_sprint("nrmse_`p'",         st_numscalar("e(nrmse_`p')")))
	cap conf mat r(z_lower)
	if ! _rc																///
	foreach s in   z_lower z_upper x_lower x_upper y_lower y_upper            {
		mata: display(_sprint("`s'",               st_matrix("r(`s')"      )))
	}
end

* Mata library ************
* (the methodology of pyclsp 5.1.0 requires lclspl2.mlib 2.1.0 or later)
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

loc RS           real scalar
loc SS           string scalar
loc TR           transmorphic rowvector

mata:
mata set matastrict on

`SS' _sprint(`SS' l,    `TR' v)
{
    if (orgtype(v) == "scalar")
    return("  {txt}" + l + ":" + max((0, 19 - ustrlen(l))) * " "              +
             "{res}" + sprintf( "%16s", _format(v,    10)))
    else
    return("  {txt}" + l + ":" + max((0, 15 - ustrlen(l))) * " " + "min="     +
             "{res}" + sprintf( "%10s", _format(v[1], 10))                    +
           "  {txt}"                             +  "max="                    +
             "{res}" + sprintf( "%10s", _format(v[2], 10))                    +
           "  {txt}"                             + "mean="                    +
             "{res}" + sprintf( "%10s", _format(v[3], 10))                    +
           "  {txt}"                             +   "sd="                    +
             "{res}" + sprintf( "%10s", _format(v[4], 10)))
}
`SS' _int(`RS' x)
{
    return(x < . ? strofreal(x, "%21.0f") : ".")    /* counts as integers    */
}
`SS' _format(`TR' x, |  `RS' w)
{
    `RS'  dp, ep
    `SS'  fixed
    w     = w != . ? w : 10
    dp    = max((3, trunc(w / 2) - 1))
    ep    = max((2, dp           - 1))

    if (isstring(x)) return(sprintf("%"+strofreal(w)+"s",                   x))
    fixed =                 sprintf("%"+strofreal(w)+"."+strofreal(dp)+"f", x)
    if ( missing(x)) return(sprintf("%"+strofreal(w)+"."+strofreal(dp)+"f", .))
    if ( !  (abs(x)  >= 10^(-(dp + 1))      & abs(x)    <  10^(w - dp)      &
          strlen(fixed)    <=      w))
                     return(sprintf("%"+strofreal(w)+"."+strofreal(ep)+"e", x))
    else             return(fixed)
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
