*! version 1.0.4  19dec2026  I I Bolotov
program define igras, eclass byable(recall)
	version 16.0
	/*
		igras estimates Imputation-Initialized Generalized RAS (iGRAS). Stage 1
		fits the incomplete table once with tmpinvi (backend tmpinvl2 or
		tmpinv); stage 2 balances the whole fitted table to the row and column
		totals with igras_balance, the generalized RAS method of Temurshoev,
		Miller and Bouwmeester (2013), which keeps zeros and signs. With
		noimpute, stage 1 is skipped and the complete table in ival() is
		balanced directly (pure GRAS).

		The stage 1 results of tmpinvi stay in e(); the seed, the balanced
		table and the GRAS diagnostics are added as e(X_seed), e(X) and
		e(gras_*).

		Author: Ilya Bolotov, MBA, Ph.D.
		Date: 19 December 2026
	*/
	tempname seed fit info
	// noimpute always asks for an estimation, even if the margins are missing.
	if replay() & !ustrregexm(`"`0'"', "b(row|col)[(]|(^|[ ,])noimp") {
		if _by() error 190
		if "`e(cmd)'" != "igras" error 301
		syntax [, REDuced(numlist int max=1) PYthon L2]
		if ("`python'"!="" & "`e(seed_cmd)'"!="tmpinv") | ///
		   ("`l2'"!="" & "`e(seed_cmd)'"!="tmpinvl2") {
			di as err "replay requires the backend used to estimate the seed"
			exit 198
		}
		// The L2 backend loads a saved block on replay. Keep the two
		// whole tables and diagnostics across that change of estimates.
		if "`e(seed_cmd)'"=="none" & "`reduced'"!="" {
			di as err "reduced() requires an imputed seed"
			exit 198
		}
		matrix `seed' = e(X_seed)
		matrix `fit' = e(X)
		matrix `info' = e(gras_info)
		local backend `e(seed_cmd)'
		local cmdline `"`e(cmdline)'"'
		if "`reduced'" != "" local options reduced(`reduced')
		if "`backend'"!="none" {
			di as txt "Stage 1: TMPinvi seed (before balancing)"
			`backend', `options'
		}
		_igras_post `seed' `fit' `info' `backend'
		ereturn local cmdline `"`cmdline'"'
		exit
	}
	// Failed estimation must not expose a prior result or an intermediate
	// TMPinvi fit. Replay above still operates on the last successful fit.
	local group 0
	if "`_byvars'"!="" local group `=_byindex()' `_byindex'
	capture noisily _igras_estimate `group' `0'
	if _rc {
		local rc = _rc
		ereturn clear
		exit `rc'
	}
end

program define _igras_estimate, eclass
	version 16.0
	gettoken group 0 : 0
	if `group' gettoken index 0 : 0
	tempname seed fit info
	tempvar id es
	tempfile output
	syntax [anything] [if] [in], BROW(string) BCOL(string) [             ///
		GRASTOLerance(string) GRASITERations(integer 1000)                ///
		Get(namelist) DOUBLE UPdate REPLACE FORCE FORmat(string)         ///
		PREestimation(string asis) ILOWERbound(name) IUPPERbound(name)   ///
		POSTestimation(string asis)                                      ///
		LOWERbound(string) UPPERbound(string) EXACTdiagonal               ///
		i(string) j(string) Slackvars(string) Z(name) SYMmetric   ///
		noIMPute *]
	if (`"`i'"'!="" & real(`"`i'"')!=1) | (`"`j'"'!="" & real(`"`j'"')!=1) ///
		| "`slackvars'`z'`symmetric'"!="" {
		di as err "iGRAS requires ungrouped equality margins; " ///
			"no Z() or symmetric"
		exit 198
	}
	if "`impute'"!="" & (!inlist(`"`anything'"',"","full") |            ///
		trim(`"`preestimation'`postestimation'`i'`j'`update'"')!="") {
		di as err "noimpute does not accept blocks, i(), j(), update, " ///
			"preestimation() or postestimation()"
		exit 198
	}
	// Keep the decimal literal intact: syntax's real option shortens it.
	if `"`grastolerance'"'=="" local grastolerance 1e-10
	confirm number `grastolerance'
	if !inrange(`grasiterations',1,2147483647) | real("`grastolerance'")<=0 ///
		| real("`grastolerance'")>=1 error 198
	if "`format'"!="" confirm format `format'
	if "`anything'"=="" local anything full
	if "`anything'"!="full" {
		numlist "`anything'", integer min(2) max(2) range(>=3)
	}
	// As in tmpinvi, retain original observation order through get() and by:.
	if "`get'"!="" | `group' {
		quietly generate long `id' = _n
		preserve
	}
	if `group' quietly keep if `index' == `group'
	if trim(`"`preestimation'"')!="" {
		`preestimation'
	}
	// Resolve dynamic string scalars once, after the preparatory hook.
	local constraints `exactdiagonal'
	foreach side in lowerbound upperbound {
		if "`i`side''"!="" {
			confirm scalar `i`side''
			local `side' = `i`side''
		}
		if "``side''"!="" local constraints `constraints' `side'(``side'')
	}
	// A postestimation hook can change a control matrix or variable.
	// Keep the values supplied to the solver, selecting rows by e(sample).
	local targetrow `brow'
	local targetcol `bcol'
	if trim(`"`postestimation'"')!="" {
		foreach side in row col {
			capture confirm matrix `b`side''
			if !_rc {
				tempname target`side'
				matrix `target`side'' = `b`side''
			}
			else {
				tempvar target`side'
				quietly clonevar `target`side'' = `b`side''
			}
		}
		local options `"`options' postestimation(`postestimation')"'
	}
	if "`impute'"!="" {
		// Pure GRAS: the complete table in ival() is the seed. Only ival()
		// may remain among the options meant for the solver.
		mark `es' `if' `in'
		local full0 `"`0'"'
		local 0 `", `options'"'
		syntax , IVAL(varlist numeric)
		local 0 `"`full0'"'
		foreach v of local ival {
			quietly count if `es' & missing(`v')
			if r(N) {
				di as err "noimpute requires a complete table; " ///
					"`v' has missing values"
				exit 416
			}
		}
		quietly count if `es'
		if !r(N) error 2000
		mkmat `ival' if `es', matrix(`seed')
		local backend none
	}
	else {
		di as txt "Stage 1: TMPinvi seed (before balancing)"
		tmpinvi `anything' `if' `in', brow(`brow') bcol(`bcol')      ///
			`constraints' `options'
		local backend `e(cmd)'
		matrix `seed' = e(X)
		mata: st_local("bad", strofreal(any(st_matrix("e(replaced)"):!=0)))
		if `bad' {
			di as err "iGRAS requires a complete fit without replaced cells"
			exit 459
		}
		quietly generate byte `es' = e(sample)
	}
	igras_balance `seed' if `es', brow(`targetrow') bcol(`targetcol') ///
		tolerance(`grastolerance') iterations(`grasiterations') `constraints'
	matrix `fit' = r(X)
	matrix `info' = r(info)
	// Only a successfully balanced table can reach getmata.
	if "`get'"!="" {
		local n : word count `get'
		if `n'>1 & `n'!=colsof(`fit') {
			di as err "get() must be a stub or one name per column"
			exit 198
		}
		if `n'==1 {
			mata: st_local("get", invtokens("`get'" :+                ///
				strofreal(1..cols(st_matrix("`fit'")))))
		}
		if `group'>1 & "`update'`replace'"=="" local update update
		quietly keep if `es'
		tempname solution
		mata: `solution' = st_matrix("`fit'")
		capture noisily getmata (`get')=`solution', `double' `update' ///
			`replace' `force'
		local rc = _rc
		mata: mata drop `solution'
		if `rc' exit `rc'
		if "`format'"!="" format `format' `get'
	}
	if "`get'"!="" | `group' {
		quietly keep `id' `es' `get'
		quietly save `output', replace
		restore
		if "`replace'"!="" local update update
		quietly merge 1:1 `id' using `output', `update' `replace' nogen
		quietly replace `es'=0 if missing(`es')
	}
	if "`backend'"=="none" ereturn post, esample(`es')
	else ereturn repost, esample(`es')
	_igras_post `seed' `fit' `info' `backend'
	ereturn local cmdline `"igras `0'"'
end

program define _igras_post, eclass
	version 16.0
	args seed fit info backend
	local j 0
	foreach s in converged iterations seed_error row_error col_error error {
		local ++j
		ereturn scalar gras_`s' = el(`info',1,`j')
	}
	ereturn matrix X_seed = `seed'
	ereturn matrix X = `fit'
	ereturn matrix gras_info = `info'
	ereturn local seed_cmd `backend'
	ereturn local cmd igras
	ereturn local title Imputation-Initialized Generalized RAS
	local stage = cond("`backend'"=="none","","Stage 2: ")
	if "`backend'"!="none" di
	di as txt "`stage'GRAS converged in " as res e(gras_iterations) ///
		as txt " sweeps; max scaled margin error "                   ///
		as res e(gras_seed_error)                                      ///
		as txt " -> " as res e(gras_error)
	di as txt "Final max absolute errors: rows " as res e(gras_row_error) ///
		as txt ", columns " as res e(gras_col_error)
end
