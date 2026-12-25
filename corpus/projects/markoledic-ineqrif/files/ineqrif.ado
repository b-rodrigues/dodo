*! version 1.0.10 15oct2026
program define ineqrif, eclass sortpreserve
    version 15.1

    syntax varname(numeric) [if] [in] [aweight fweight iweight pweight] , ///
        [ STATistics(string asis) V(real 0) RIF(string asis) ///
          GENerate(string asis) Level(cilevel) NOHeader NOTABle * ]

    marksample touse

    local rifopt `"`rif'"'
    local genopt `"`generate'"'

    if `"`rifopt'"'!="" & `"`genopt'"'!="" {
        di as err "{bf:rif()} and {bf:generate()} may not both be specified"
        exit 198
    }

    local passrif
    local rifnames
    if `"`rifopt'"'!="" {
        local passrif rif(`rifopt')
        local rifnames `"`rifopt'"'
    }
    else if `"`genopt'"'!="" {
        local passrif rif(`genopt')
        local rifnames `"`genopt'"'
    }

    local passlevel
    if `"`level'"' != "" local passlevel level(`level')

    local wgt
    if "`weight'" != "" local wgt [`weight'`exp']

    local statspec = lower(trim(`"`statistics'"'))
    if `"`statspec'"'=="" local statspec "sgini"

    local sg_branch 0
    local sg_v = `v'

    if regexm(`"`statspec'"', "^sgini(\(([^()]*)\))?$") {
        local sg_branch 1
        local sg_from_stat = regexs(2)
        if `"`sg_from_stat'"' != "" {
            capture confirm number `sg_from_stat'
            if _rc {
                di as err "invalid {bf:statistics()}: malformed {bf:sgini(...)}"
                exit 198
            }
            local sg_v = `sg_from_stat'
        }
        else if `sg_v'==0 {
            local sg_v = 2
        }
    }
    else if regexm(`"`statspec'"', "(^|[[:space:]])sgini(\(|$)") {
        di as err "{bf:sgini} may not be combined with other statistics"
        exit 198
    }

    if `sg_branch' {
        if `sg_v' <= 0 {
            di as err "S-Gini parameter must be greater than 0"
            exit 198
        }
        if `"`options'"' != "" {
            di as err "unsupported option(s) for custom {bf:sgini}: `options'"
            exit 198
        }

        * build weight-related options only when a weight is provided
        local pass_wopts ""
        if "`weight'" != "" {
            local wtype "`weight'"
            * preserve the original weight expression (including the leading "=") for proper assignment
            local pass_wopts "wtype(`wtype') wexp(`exp')"
        }

        * call helper with relevant options
        _ineqrif_sgini `varlist' if `touse', ///
            v(`sg_v') `pass_wopts' `passrif' `passlevel' `noheader' `notable'
        exit
    }

    if `v' != 0 {
        di as err "option {bf:v()} is only allowed with {bf:statistics(sgini)}"
        exit 198
    }

    quietly count if `touse'
    if r(N)==0 {
        di as err "no observations"
        exit 2000
    }

    capture which dstat
    if _rc {
        di as err "{bf:dstat} is required for statistics other than {bf:sgini}"
        di as err "install it with {stata ssc install dstat, replace}"
        exit 199
    }

    capture noisily dstat (`statspec') `varlist' if `touse' `wgt', ///
        `passrif' `passlevel' `noheader' `notable' `options'
    if _rc exit _rc

    ereturn local cmd2 "ineqrif"
    ereturn local ineqrif_stats `"`statspec'"'
    if `"`rifnames'"' != "" ereturn local ineqrif_rif `"`rifnames'"'
end

program define _ineqrif_sgini, eclass sortpreserve
    version 15.1
    syntax varname(numeric) [if] [in] , ///
        V(real) [WTYPE(string) WEXP(string asis) RIF(string asis) ///
        Level(cilevel) NOHeader NOTABle]

    marksample touse

    local rifnames `"`rif'"'
    if `"`level'"' == "" local level 95

    tempvar y w w2 wy first gw gshare gcum frank sbar pow1 pow2 wp1 covterm wcov ///
            intterm jterm rawif wraw rifv ifc wifc2
    tempname N W W2 Neff mu G S mz meanraw varif se b VV

    quietly {
        count if `touse'
        scalar `N' = r(N)
        if scalar(`N')==0 {
            di as err "no observations"
            exit 2000
        }

        gen double `y' = `varlist' if `touse'

        if `"`wtype'"' != "" {
            * use the raw weight expression (which begins with =) directly; this becomes "= var" in the generate statement
            gen double `w' `wexp' if `touse'
        }
        else {
            gen double `w' = 1 if `touse'
        }

        count if `touse' & missing(`y')
        if r(N)>0 {
            di as err "variable contains missing values in estimation sample"
            exit 459
        }

        count if `touse' & missing(`w')
        if r(N)>0 {
            di as err "weights contain missing values in estimation sample"
            exit 459
        }

        count if `touse' & (`w' <= 0)
        if r(N)>0 & `"`wtype'"' != "" {
            di as err "weights must be strictly positive"
            exit 459
        }

        count if `touse' & (`y' < 0)
        if r(N)>0 {
            di as err "current implementation requires nonnegative data"
            exit 459
        }

        summarize `w' if `touse', meanonly
        scalar `W' = r(sum)
        if scalar(`W') <= 0 {
            di as err "sum of weights must be strictly positive"
            exit 459
        }

        gen double `w2' = `w'^2 if `touse'
        summarize `w2' if `touse', meanonly
        scalar `W2' = r(sum)
        scalar `Neff' = (scalar(`W')^2) / scalar(`W2')

        gen double `wy' = `w' * `y' if `touse'
        summarize `wy' if `touse', meanonly
        scalar `mu' = r(sum) / scalar(`W')
        if scalar(`mu') <= 0 {
            di as err "weighted mean of variable must be strictly positive"
            exit 459
        }

        * handle different regions of v for the S-Gini coefficient
        * mirror the logic of the standalone sginirif implementation
        if (`v' == 1) {
            * For v equal to 1, the relative S-Gini is identically zero
            scalar `G'     = 0
            scalar `S'     = 0
            scalar `varif' = 0
            scalar `se'    = 0
            * create a constant RIF variable of zero for use downstream
            gen double `rifv' = 0 if `touse'
        }
        else if (`v' < 1) {
            * Analytic linearization for 0 < v < 1 is not implemented; advise bootstrap
            di as err "analytic linearization for 0 < v < 1 is not implemented; use bootstrap"
            exit 498
        }
        else {

        sort `y'
        by `y': gen byte `first' = (_n==1) if `touse'
        by `y': egen double `gw' = total(`w') if `touse'

        gen double `gshare' = `gw' / scalar(`W') if `touse' & `first'
        gen double `gcum'   = sum(cond(`touse' & `first', `gshare', 0)) if `touse'
        by `y': replace `gcum' = `gcum'[1] if `touse'

        gen double `frank' = `gcum' - 0.5*`gshare' if `touse' & `first'
        by `y': replace `frank' = `frank'[1] if `touse'

        gen double `sbar' = 1 - `frank' if `touse'
        gen double `pow1' = `sbar'^(`v' - 1) if `touse'
        gen double `pow2' = `sbar'^(`v' - 2) if `touse'

        gen double `wp1' = `w' * `pow1' if `touse'
        summarize `wp1' if `touse', meanonly
        scalar `mz' = r(sum) / scalar(`W')

        gen double `covterm' = ((`y'/scalar(`mu')) - 1) * (`pow1' - scalar(`mz')) if `touse'
        gen double `wcov' = `w' * `covterm' if `touse'
        summarize `wcov' if `touse', meanonly
        scalar `G' = -`v' * (r(sum) / scalar(`W'))
        scalar `S' = scalar(`mu') * scalar(`G')

        gen double `intterm' = (`w' * `y' * `pow2') / scalar(`W') if `touse'
        gen double `jterm'   = sum(cond(`touse', `intterm', 0)) if `touse'

        gen double `rawif' = ///
            ( `y' * (1 - `v' * `pow1') - `v' * (`v' - 1) * `jterm' - scalar(`G') * `y' ) ///
            / scalar(`mu') if `touse'

        gen double `wraw' = `w' * `rawif' if `touse'
        summarize `wraw' if `touse', meanonly
        scalar `meanraw' = r(sum) / scalar(`W')

        gen double `rifv' = scalar(`G') + (`rawif' - scalar(`meanraw')) if `touse'
        gen double `ifc'  = `rifv' - scalar(`G') if `touse'

        gen double `wifc2' = `w' * (`ifc'^2) if `touse'
        summarize `wifc2' if `touse', meanonly
        scalar `varif' = r(sum) / scalar(`W')
        scalar `se' = sqrt(scalar(`varif') / scalar(`Neff'))

        }

        if `"`rifnames'"' != "" {
            local nrif : word count `rifnames'
            if `nrif' != 1 {
                di as err "custom {bf:sgini} supports exactly one variable name in {bf:rif()}"
                exit 198
            }
            confirm new variable `rifnames'
            gen double `rifnames' = `rifv' if `touse'
            label var `rifnames' "RIF of S-Gini, v=`v'"
        }
    }

    matrix `b' = (`G')
    matrix colnames `b' = sgini
    matrix `VV' = (`se'^2)
    matrix rownames `VV' = sgini
    matrix colnames `VV' = sgini

    ereturn post `b' `VV', esample(`touse')
    ereturn scalar N = scalar(`N')
    ereturn scalar sum_w = scalar(`W')
    ereturn scalar neff = scalar(`Neff')
    ereturn scalar mean = scalar(`mu')
    ereturn scalar sgini = scalar(`G')
    ereturn scalar abs_sgini = scalar(`S')
    ereturn scalar se = scalar(`se')
    ereturn scalar v = `v'
    ereturn scalar level = `level'
    ereturn local cmd "ineqrif"
    ereturn local cmd2 "ineqrif"
    ereturn local subcmd "sgini"
    ereturn local stat "sgini"
    ereturn local vcetype "Analytic"
    if `"`wtype'"' != "" ereturn local wtype `"`wtype'"'
    if `"`wtype'"' != "" ereturn local wexp  `"`wexp'"'
    if `"`rifnames'"' != "" ereturn local ineqrif_rif `"`rifnames'"'
    ereturn local ineqrif_stats `"sgini(`v')"'

    if "`noheader'" == "" {
        di as txt ""
        di as txt "S-Gini (custom RIF-style analytic linearization)"
        di as txt "Variable:   " as res "`varlist'" as txt "   v = " as res %9.3f `v'
        if `"`wtype'"' != "" di as txt "Weights:    " as res `"`wtype'`wexp'"'
        di as txt "Obs:        " as res %12.0f scalar(`N')
        di as txt "Sum w:      " as res %12.6f scalar(`W')
        di as txt "Eff. N:     " as res %12.6f scalar(`Neff')
        di as txt "Mean:       " as res %12.6f scalar(`mu')
        di as txt "Abs. S-Gini:" as res %12.6f scalar(`S')
    }

    if "`notable'" == "" {
        ereturn display, level(`level')
        di as txt "Note: weighted empirical-distribution linearization; SE uses Kish effective sample size."
    }
end
