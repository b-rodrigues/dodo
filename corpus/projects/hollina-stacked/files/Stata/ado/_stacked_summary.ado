*! version 0.1.0  06jul2026
*! stacked summary: timing-group summary table for a stacked DiD design.
*! One row per sub-experiment: N obs, obs share, treated units, treated-obs
*! share, precision weight, corrective (Q) weight, their difference, ATT, SE,
*! p-value; then the design divergence D (and the D-gap) and the two
*! aggregation identities linking the sub-experiment ATTs to the stacked TWFE:
*!   unweighted (raw-mass) stacked TWFE  == precision-weighted sum of ATTs
*!   Q-weighted stacked TWFE             == corrective-weighted sum of ATTs
*! When the stack was built with population/survey weights the precision and
*! corrective weights (and D) are recast on that mass basis automatically.
program define _stacked_summary, rclass
    version 16

    syntax anything(name=depvar id="depvar") [, CLuster(string) REF(integer -1) ///
        COVariates(varlist numeric fv) Level(cilevel) ///
        MODel(string) FE(string) UNITvar(string) TIMEvar(string) ///
        WEIGHTtype(string) POPvar(string) WEIGHTvar(string) ]

    confirm numeric variable `depvar'

    * ---- checks ---------------------------------------------------------------
    foreach v in treat sub_exp q_weight {
        capture confirm variable `v'
        if _rc {
            display as error "variable `v' not found; run stacked build first"
            exit 111
        }
    }

    * ---- recover the design settings stamped by stacked build ---------------
    if "`unitvar'"    == "" local unitvar    "`: char _dta[stacked_unit]'"
    if "`timevar'"    == "" local timevar    "`: char _dta[stacked_time]'"
    if "`weighttype'" == "" local weighttype "`: char _dta[stacked_weighttype]'"
    if "`popvar'"     == "" local popvar     "`: char _dta[stacked_popvar]'"
    if "`weightvar'"  == "" local weightvar  "`: char _dta[stacked_weightvar]'"
    if "`weighttype'" == "" local weighttype "unit_weights"

    if "`unitvar'" == "" {
        display as error "unitvar() is required to count treated units and form masses"
        display as error "  pass unitvar(), or rebuild the stack with stacked build"
        exit 198
    }
    confirm variable `unitvar'
    if "`popvar'" != ""    confirm numeric variable `popvar'
    if "`weightvar'" != "" confirm numeric variable `weightvar'

    * ---- normalize model()/fe() ----------------------------------------------
    * default fe(interacted): the precision identity holds for the canonical
    * stacked TWFE (unit#sub_exp + time#sub_exp), mirroring R stack_summary()
    if inlist("`model'", "", "eventstudy", "event_study", "es") local model "eventstudy"
    else if "`model'" != "att" {
        display as error "model() must be eventstudy or att"
        exit 198
    }
    if "`fe'" == "" local fe "interacted"
    if inlist("`fe'", "saturated", "sat")      local fe "saturated"
    else if inlist("`fe'", "interacted", "int") local fe "interacted"
    else {
        display as error "fe() must be saturated or interacted"
        exit 198
    }
    if "`fe'" == "interacted" & "`timevar'" == "" {
        display as text "note: fe(interacted) needs unitvar()/timevar(); using fe(saturated)."
        display as text "      the precision identity is exact only for the canonical interacted TWFE."
        local fe "saturated"
    }

    * ---- weight-basis label ---------------------------------------------------
    if "`weighttype'" == "unit_weights" {
        if "`weightvar'" != "" local wbasis "survey-weighted counts (weightvar `weightvar')"
        else                   local wbasis "unit counts"
        local dsym "N"
    }
    else if "`weighttype'" == "sample_share" {
        local wbasis "sample share (observation counts)"
        local dsym "N"
    }
    else {
        local wbasis "population (`weighttype', popvar `popvar')"
        local dsym "M"
    }

    * ---- 1. precision benchmark: raw-mass-weighted (uncorrected) TWFE --------
    * raw mass = q_weight with the control-side correction removed; equals 1
    * under unit_weights, so this is the ordinary unweighted TWFE there.
    preserve
    tempvar wb
    _stacked_summary_basewt, gen("`wb'") weighttype("`weighttype'") ///
        popvar("`popvar'") weightvar("`weightvar'") unit("`unitvar'")
    quietly replace q_weight = `wb'
    _stacked_reg `depvar', nodisplay cluster(`cluster') ref(`ref') ///
        level(`level') model(`model') fe(`fe') unitvar(`unitvar') ///
        timevar(`timevar') covariates(`covariates')
    local twfe_prec = r(att)
    restore

    * ---- 2. per-cohort masses and observation counts (recast on the basis) ---
    preserve
    tempvar wb2 uf
    _stacked_summary_basewt, gen("`wb2'") weighttype("`weighttype'") ///
        popvar("`popvar'") weightvar("`weightvar'") unit("`unitvar'")
    quietly bysort sub_exp `unitvar': gen byte `uf' = (_n == 1)
    quietly bysort sub_exp: gen long __nobs = _N
    quietly egen long   __ntobs = total(treat == 1), by(sub_exp)
    quietly egen double __mD    = total(cond(treat==1, `wb2', 0) * `uf'), by(sub_exp)
    quietly egen double __mC    = total(cond(treat==0, `wb2', 0) * `uf'), by(sub_exp)
    quietly egen long   __ntu   = total((treat==1) * `uf'), by(sub_exp)
    quietly bysort sub_exp: keep if _n == 1
    keep sub_exp __mD __mC __ntu __nobs __ntobs
    sort sub_exp
    mkmat sub_exp __mD __mC __ntu __nobs __ntobs, matrix(MM)
    restore

    * ---- 3. per-cohort ATT / SE (Q-weighted) and pooled corrective fit -------
    * run last so e() holds the pooled Q-weighted (target) model afterwards
    _stacked_reg `depvar', bygroup nodisplay cluster(`cluster') ref(`ref') ///
        level(`level') model(`model') fe(`fe') unitvar(`unitvar') ///
        timevar(`timevar') covariates(`covariates')
    matrix GA = r(group_att)              // cols: sub_exp att se lb ub weight
    local twfe_corr = r(att)
    local corr_se   = r(att_se)
    local ngrp = rowsof(GA)

    * ---- 4. weights, shares, divergence D, p-values --------------------------
    local TD = 0
    local SS = 0
    local totobs   = 0
    local totntobs = 0
    forvalues r = 1/`ngrp' {
        local mD = MM[`r',2]
        local mC = MM[`r',3]
        if `mD' > 0 & `mC' > 0 {
            local TD = `TD' + `mD'
            local SS = `SS' + `mD'*`mC'/(`mD'+`mC')
        }
        local totobs   = `totobs'   + MM[`r',5]
        local totntobs = `totntobs' + MM[`r',6]
    }

    tempname T
    local D      = 0
    local maxgap = -1
    local topgap = .
    local thetaS = 0
    local thetaQ = 0
    local sumtu  = 0
    forvalues r = 1/`ngrp' {
        local g   = MM[`r',1]
        local mD  = MM[`r',2]
        local mC  = MM[`r',3]
        local ntu = MM[`r',4]
        local nob = MM[`r',5]
        local nto = MM[`r',6]
        local att = GA[`r',2]
        local se  = GA[`r',3]
        local wcorr = `mD'/`TD'
        local wprec = (`mD'*`mC'/(`mD'+`mC'))/`SS'
        local wdiff = `wprec' - `wcorr'
        local gap   = abs(`wdiff')
        local D     = `D' + `gap'
        if `gap' > `maxgap' {
            local maxgap = `gap'
            local topgap = `g'
        }
        local obsh = `nob'/`totobs'
        local tsh  = `nto'/`totntobs'
        local pval = 2*normal(-abs(`att'/`se'))
        local thetaS = `thetaS' + `wprec'*`att'
        local thetaQ = `thetaQ' + `wcorr'*`att'
        local sumtu  = `sumtu' + `ntu'
        matrix `T' = nullmat(`T') \ ///
            (`g', `nob', `obsh', `ntu', `tsh', `wprec', `wcorr', `wdiff', `att', `se', `pval')
    }
    if `ngrp' < 2 {
        local D = .
        local topgap = .
    }
    matrix colnames `T' = sub_exp n_obs obs_share n_treated_units ///
        treated_obs_share w_precision w_corrective w_diff att se p_value

    local ppval = 2*normal(-abs(`twfe_corr'/`corr_se'))

    * ---- 5. display ----------------------------------------------------------
    * widen the line just for this table (restored below) so the 11 columns
    * do not wrap on an 80-column terminal
    local _ls = c(linesize)
    if `_ls' < 114 set linesize 114
    local modlab = cond("`model'"=="att", "static ATT", "event study")
    display as text ""
    display as text "Stacked DiD summary by timing group (`modlab', fe(`fe'))"
    display as text "Outcome: `depvar'   |   weight basis: `wbasis'"
    display as text "{hline 112}"
    display as text %9s "group" %10s "N obs" %9s "obs shr" %9s "N trt" ///
        %9s "trt shr" %10s "precis wt" %10s "correc wt" %9s "wS-wT" ///
        %10s "ATT" %10s "SE" %9s "p-val"
    display as text "{hline 112}"
    forvalues r = 1/`ngrp' {
        display as result %9.0g `T'[`r',1] %10.0f `T'[`r',2] %9.4f `T'[`r',3] ///
            %9.0f `T'[`r',4] %9.4f `T'[`r',5] %10.4f `T'[`r',6] %10.4f `T'[`r',7] ///
            %9.4f `T'[`r',8] %10.4f `T'[`r',9] %10.4f `T'[`r',10] %9.4f `T'[`r',11]
    }
    display as text "{hline 112}"
    display as text %9s "Total" as result %10.0f `totobs' %9.4f 1 ///
        %9.0f `sumtu' %9.4f 1 %10.4f 1 %10.4f 1 %9.4f 0 ///
        %10.4f `twfe_corr' %10.4f `corr_se' %9.4f `ppval'
    display as text "{hline 112}"

    * ---- design divergence D and the D-gap -----------------------------------
    display as text ""
    display as text "Design divergence (from adoption dates alone; `dsym' = `wbasis' mass):"
    display as text "  S_a = (`dsym'_a^D * `dsym'_a^C) / (`dsym'_a^D + `dsym'_a^C)      [precision mass of sub-experiment a]"
    display as text "  precision  weight  w_a^S = S_a / sum_b S_b"
    display as text "  corrective weight  w_a^T = `dsym'_a^D / sum_b `dsym'_b^D"
    display as text "  D = sum_a |w_a^S - w_a^T| = " as result %9.4f `D'
    if `topgap' < . {
        display as text "  D-gap (largest single-cohort gap): cohort " as result ///
            %6.0g `topgap' as text ", |w^S - w^T| = " as result %9.4f `maxgap'
    }

    * ---- precision-weighted aggregate == raw-mass stacked TWFE ---------------
    local pdiff = `thetaS' - `twfe_prec'
    local ptag = cond(abs(`pdiff')/max(1,abs(`twfe_prec')) < 1e-5, ///
        "match", "diff " + string(`pdiff', "%9.2g"))
    display as text ""
    display as text "Precision-weighted aggregate (what the UNWEIGHTED / raw-mass stacked TWFE reports):"
    display as text "  theta_S = sum_a w_a^S * ATT_a          = " as result %10.5f `thetaS'
    display as text "  raw-mass stacked TWFE coefficient       = " as result %10.5f `twfe_prec' ///
        as text "   [`ptag']"

    * ---- corrective-weighted aggregate == Q-weighted stacked TWFE -----------
    local qdiff = `thetaQ' - `twfe_corr'
    local qtag = cond(abs(`qdiff')/max(1,abs(`twfe_corr')) < 1e-5, ///
        "match", "diff " + string(`qdiff', "%9.2g"))
    display as text ""
    display as text "Corrective-weighted aggregate (the target ATT):"
    display as text "  theta_Q = sum_a w_a^T * ATT_a          = " as result %10.5f `thetaQ'
    display as text "  Q-weighted stacked TWFE coefficient     = " as result %10.5f `twfe_corr' ///
        as text "   [`qtag']"
    if `_ls' < 114 set linesize `_ls'

    * ---- returns -------------------------------------------------------------
    return matrix summary        = `T'
    return scalar D              = `D'
    return scalar d_gap          = `maxgap'
    return scalar d_gap_cohort   = `topgap'
    return scalar att            = `twfe_corr'
    return scalar att_se         = `corr_se'
    return scalar theta_precision  = `thetaS'
    return scalar theta_corrective = `thetaQ'
    return scalar twfe_precision   = `twfe_prec'
    return scalar twfe_corrective  = `twfe_corr'
    return scalar n_groups       = `ngrp'
    return local  weighttype "`weighttype'"
    return local  fe "`fe'"
    return local  model "`model'"
end

* ---- raw design mass per observation ----------------------------------------
* Each unit-period carries its unit's effective mass (the Q-weight before the
* control-side correction). Reduces to 1 under weighttype(unit_weights).
program define _stacked_summary_basewt
    version 16
    syntax , Gen(string) WEIGHTtype(string) ///
        [ POPvar(string) WEIGHTvar(string) Unit(string) ]

    if "`weighttype'" == "unit_weights" {
        if "`weightvar'" != "" {
            quietly egen double `gen' = total(`weightvar'), by(sub_exp `unit')
        }
        else {
            quietly gen double `gen' = 1
        }
    }
    else if inlist("`weighttype'", "population_between", "pop_constant") {
        quietly egen double `gen' = max(`popvar'), by(sub_exp `unit')
    }
    else if inlist("`weighttype'", "pop_total_periods", "pop_period_specific") {
        quietly egen double `gen' = total(`popvar'), by(sub_exp `unit')
    }
    else if "`weighttype'" == "sample_share" {
        quietly bysort sub_exp `unit': gen double `gen' = _N
    }
    else {
        quietly gen double `gen' = 1
    }
end
