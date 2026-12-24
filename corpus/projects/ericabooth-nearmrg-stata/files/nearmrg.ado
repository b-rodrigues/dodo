*! nearmrg.ado - performs nearest match merges of nearvar within exact matches of optional varlist
*! version 3.0.3 E Booth Nov2026
*  version 3.0.3 E Booth Nov2026  generate() and nogenerate; closing line counts master rows
*  version 3.0.2 E Booth Nov2026  a missing nearvar value matches nothing
*  version 3.0.1 E Booth Jul2026  nearvar(m=u); ties take the lower value unless roundup
*  version 2.1.1 E Booth Jan2011
*  version 2.1.0 E Booth Oct2011
*  version 2.0.2 M Blasnik, K Smith Mar08
*  version 2.0.1 M Blasnik Sep03
*! Performs nearest neighbor matching for merging datasets.

program define nearmrg
    version 11.0
    syntax [varlist(default=none)] using/ ,  ///
        Nearvar(string) [TYPE(str)] ///
        [LIMit(real -1) GENMATCH(str) LOWer UPper ROundup DISTance(str) NOKEEP * ]

    // Parse Nearvar: support nearvar(master_var[=using_var])
    local nvspec : subinstr local nearvar " " "", all
    local eqpos = strpos("`nvspec'", "=")
    if `eqpos' > 0 {
        local m_nearvar = substr("`nvspec'", 1, `eqpos' - 1)
        local u_nearvar = substr("`nvspec'", `eqpos' + 1, .)
    }
    else {
        local m_nearvar `nvspec'
        local u_nearvar `nvspec'
    }
    if "`m_nearvar'" == "" | "`u_nearvar'" == "" | strpos("`u_nearvar'", "=") > 0 {
        di as err "nearvar() must be specified as nearvar(master_var) or nearvar(master_var=using_var)"
        exit 198
    }
    confirm numeric var `m_nearvar'
    
    // Error checking for options
    if "`type'" == "" local type "m:1"
    if !inlist("`type'", "1:1", "m:1", "1:m", "m:m") {
        di as err "type() must be 1:1, m:1, 1:m, or m:m"
        exit 198
    }
    
    if ("`lower'"!="") + ("`upper'"!="") + ("`roundup'"!="") > 1 {
        di as err "Cannot specify more than one of roundup, lower, or upper"
        exit 198
    }

    if "`genmatch'" != "" confirm new var `genmatch'
    if "`distance'" != "" confirm new var `distance'

    // merge's generate()/nogenerate are handled here, so the match report
    // and nokeep can use an internal merge variable whatever the user asked
    // (a second syntax call resets varlist and using, so keep copies)
    local keyvars `varlist'
    local usingfile `"`using'"'
    local 0 `", `options'"'
    syntax [, NOGENerate GENerate(name) * ]
    local varlist `keyvars'
    local using `"`usingfile'"'
    if "`nogenerate'" != "" & "`generate'" != "" {
        di as err "options generate() and nogenerate may not be combined"
        exit 198
    }
    local mergevar = cond("`generate'" != "", "`generate'", "_merge")
    if "`nogenerate'" == "" confirm new var `mergevar'

    // <= makes distance ties resolve to `last' (the lower value) by default;
    // roundup uses < so ties fall through to `next' (the higher value)
    local eq_op = cond("`roundup'" == "", "<=", "<")

    // Setup variables
    tempvar order mrg gen dist_tmp hold
    tempfile using_nomiss master_work
    gen double `order' = _n
    
    local fullvars_m `varlist' `m_nearvar'
    local fullvars_u `varlist' `u_nearvar'
    
    if "`varlist'" != "" {
        local bycmd "by `varlist':"
    }

    preserve
    quietly {
        // Prepare master lookup
        keep `order' `fullvars_m'
        save `"`master_work'"'
        
        // Load using data
        noi use `fullvars_u' using `"`using'"', clear
        noi confirm numeric var `u_nearvar'

        // A missing nearvar (. or .a-.z) is never a match candidate.  Drop
        // those using rows from the lookup, and remember to drop them from
        // the final merge too: an unmatched master row carries a missing
        // match key, and merge would otherwise pair it with such a row.
        qui count if missing(`u_nearvar')
        local n_umiss = r(N)
        if `n_umiss' > 0 {
            noi di as txt "(`n_umiss' using observation(s) with missing `u_nearvar' excluded; they cannot be matched)"
            qui drop if missing(`u_nearvar')
        }

        // Ensure uniqueness for m:1 logic if required
        sort `fullvars_u'
        cap isid `fullvars_u'
        if _rc {
            noi di as err "Variables `fullvars_u' are not unique in using dataset. Nearest match might be ambiguous."
            // We don't exit here to allow m:m or if the user knows what they are doing, 
            // but for the logic below we need unique values of nearvar within varlist in using.
            // Let's enforce it for the lookup phase.
            duplicates drop `fullvars_u', force
        }
        
        // Prepare using for lookup
        tempvar is_using
        gen byte `is_using' = 1
        if "`u_nearvar'" != "`m_nearvar'" {
            rename `u_nearvar' `m_nearvar' // temporary rename to match master for lookup
        }
        
        append using `"`master_work'"'
        sort `varlist' `m_nearvar' `is_using'
        
        tempvar last next
        gen double `last' = `m_nearvar' if `is_using' == 1
        gen double `next' = `last'
        
        `bycmd' replace `last' = `last'[_n-1] if mi(`last')
        
        gsort `varlist' -`m_nearvar' -`is_using'
        `bycmd' replace `next' = `next'[_n-1] if mi(`next')
        
        // Tie breaking and direction
        if "`lower'" != "" {
            gen double `gen' = `last'
        }
        else if "`upper'" != "" {
            gen double `gen' = `next'
        }
        else {
            // default nearest
            gen double `gen' = cond(abs(`m_nearvar'-`last') `eq_op' abs(`m_nearvar'-`next'), `last', `next')
            replace `gen' = `last' if mi(`next')
            replace `gen' = `next' if mi(`last')
        }
        
        // A master row with a missing nearvar has no nearest value
        replace `gen' = . if missing(`m_nearvar')

        // Apply limit if specified
        if `limit' != -1 {
            replace `gen' = . if abs(`m_nearvar' - `gen') > `limit'
        }
        
        // Clean up and save lookup
        keep if mi(`is_using')
        keep `order' `gen'
        save `"`master_work'"', replace
    }
    restore

    // Merge back the matched values
    qui merge 1:1 `order' using `"`master_work'"', nogenerate
    drop `order'

    // Save distance before renaming if requested
    if "`distance'" != "" {
        qui gen double `distance' = abs(`m_nearvar' - `gen')
    }

    // Shuffle names to perform the actual merge with the using dataset
    rename `m_nearvar' `hold'
    rename `gen' `u_nearvar'
    
    // Perform the actual merge (against a copy without missing-key rows
    // when the using file has any; see above).  If merge fails (a bad
    // passthrough option, a uniqueness failure), undo the renames so the
    // master data are left as they were.
    // the merge variable: the user's generate() name or _merge; with
    // nogenerate, _merge when that name is free (dropped afterwards)
    local mtv `mergevar'
    if "`nogenerate'" != "" {
        capture confirm new var _merge
        if _rc tempvar mtv
    }
    local usefile `"`using'"'
    if `n_umiss' > 0 {
        preserve
            qui use `"`using'"', clear
            qui drop if missing(`u_nearvar')
            qui save `"`using_nomiss'"'
        restore
        local usefile `"`using_nomiss'"'
    }
    capture noisily merge `type' `varlist' `u_nearvar' using `"`usefile'"', ///
        generate(`mtv') `options'
    if _rc {
        local rc = _rc
        capture drop `u_nearvar'
        capture drop `mtv'
        if "`distance'" != "" capture drop `distance'
        rename `hold' `m_nearvar'
        exit `rc'
    }
    
    // Handle results
    if "`genmatch'" != "" {
        rename `u_nearvar' `genmatch'
        label var `genmatch' "Matched value of `u_nearvar' from using"
    }
    else {
        drop `u_nearvar'
    }
    
    rename `hold' `m_nearvar'

    // Final report: master observations that found a match (codes 3-5;
    // 4 and 5 come from merge's update option) out of all master rows
    qui count if inlist(`mtv', 3, 4, 5)
    local matched = r(N)
    qui count if `mtv' != 2
    local total = r(N)

    if "`nokeep'" != "" {
        qui keep if inlist(`mtv', 3, 4, 5)
    }

    if "`nogenerate'" != "" {
        drop `mtv'
    }

    di as txt "Matched: `matched' out of `total' master observations."

end
