*! version 0.1.0  02jul2026
*! stacked reg: weighted stacked event-study regression
*! Model: depvar ~ treat + event-time dummies + treat x event-time dummies
*! [ + covariates ], weighted by q_weight (aweights), mirroring the R
*! stackreg() call fixest::feols(y ~ treat * i(event_time, ref), weights).
*! Engine: reghdfe when installed or when absorb() is given; else regress.
program define _stacked_reg, rclass
    version 16

    syntax anything(name=depvar id="depvar") [, CLuster(string) REF(integer -1) ///
        COVariates(varlist numeric fv) ABSorb(string) Level(cilevel) NODisplay DUCK ///
        MODel(string) FE(string) UNITvar(string) TIMEvar(string) BYGROUP]

    * normalize model()/fe()
    if inlist("`model'", "", "eventstudy", "event_study", "es") local model "eventstudy"
    else if "`model'" != "att" {
        display as error "model() must be eventstudy or att"
        exit 198
    }
    if inlist("`fe'", "", "saturated", "sat") local fe "saturated"
    else if inlist("`fe'", "interacted", "int") local fe "interacted"
    else {
        display as error "fe() must be saturated or interacted"
        exit 198
    }

    * Per-timing-group estimation: one fit per sub-experiment plus the
    * pooled fit and each cohort's aggregation weight (treated Q-weight share)
    if "`bygroup'" != "" {
        _stacked_reg_bygroup `depvar', cluster(`cluster') ref(`ref') ///
            level(`level') `nodisplay' `duck' model(`model') fe(`fe') ///
            unitvar(`unitvar') timevar(`timevar') covariates(`covariates')
        return add
        exit
    }

    * DuckDB-backed stack: exact compressed-cell WLS (see stacked build, parquet())
    if "`duck'" != "" {
        _stacked_reg_duck `depvar', cluster(`cluster') ref(`ref') ///
            level(`level') `nodisplay' covariates(`covariates') absorb(`absorb') ///
            model(`model') fe(`fe')
        return add
        exit
    }

    confirm numeric variable `depvar'
    if "`cluster'" != "" confirm variable `cluster'

    * ---- checks ---------------------------------------------------------------
    foreach v in treat event_time q_weight post {
        capture confirm variable `v', exact
        if _rc {
            display as error "variable `v' not found; run stacked build first"
            exit 111
        }
    }

    * ---- interacted fixed effects: unit#sub_exp and time#sub_exp ---------------
    if "`fe'" == "interacted" {
        if "`absorb'" != "" {
            display as error "specify either fe(interacted) or absorb(), not both"
            exit 198
        }
        capture which reghdfe
        if _rc {
            display as error "fe(interacted) requires reghdfe; install it with: ssc install reghdfe"
            exit 199
        }
        if "`unitvar'" == "" local unitvar : char _dta[stacked_unit]
        if "`timevar'" == "" local timevar : char _dta[stacked_time]
        if "`unitvar'" == "" | "`timevar'" == "" {
            display as error "fe(interacted) needs the unit and time variables;"
            display as error "specify unitvar() and timevar() (stacked build records them automatically)"
            exit 198
        }
        confirm variable `unitvar'
        confirm variable `timevar'
        * factor interactions need numeric variables; group string ids
        capture confirm string variable `unitvar'
        if !_rc {
            tempvar ugrp
            quietly egen long `ugrp' = group(`unitvar')
            local unitvar `ugrp'
        }
        capture confirm string variable `timevar'
        if !_rc {
            tempvar tgrp
            quietly egen long `tgrp' = group(`timevar')
            local timevar `tgrp'
        }
        local absorb "`unitvar'#sub_exp `timevar'#sub_exp"
    }

    * ---- regressors -------------------------------------------------------------
    local postterms ""
    local n_post = 0
    local etimes ""

    if "`model'" == "att" {
        capture drop _sdatt
        quietly gen byte _sdatt = treat * post
        if "`fe'" == "interacted" local rhs "_sdatt"
        else                      local rhs "treat post _sdatt"
    }
    else {
        quietly levelsof event_time, local(etimes)
        local has_ref : list posof "`ref'" in etimes
        if `has_ref' == 0 {
            display as error "reference period `ref' not found in data; available event times: `etimes'"
            exit 198
        }

        capture drop _sdet_*
        capture drop _sdtet_*
        local etterms ""
        local ttterms ""
        foreach e of local etimes {
            if `e' == `ref' continue
            if `e' < 0 local sfx "m`=abs(`e')'"
            else       local sfx "`e'"
            quietly gen byte _sdet_`sfx'  = (event_time == `e')
            quietly gen byte _sdtet_`sfx' = treat * (event_time == `e')
            local etterms "`etterms' _sdet_`sfx'"
            local ttterms "`ttterms' _sdtet_`sfx'"
            if `e' >= 0 {
                local postterms "`postterms' _b[_sdtet_`sfx']"
                local ++n_post
            }
        }
        * interacted FEs absorb the event-time levels and the treat main effect
        if "`fe'" == "interacted" local rhs "`ttterms'"
        else                      local rhs "treat `etterms' `ttterms'"
    }
    local rhs "`rhs' `covariates'"

    * ---- engine ----------------------------------------------------------------
    local vceopt ""
    if "`cluster'" != "" local vceopt "vce(cluster `cluster')"

    capture which reghdfe
    local has_hdfe = (_rc == 0)

    if "`absorb'" != "" {
        if !`has_hdfe' {
            display as error "absorb() requires reghdfe; install it with: ssc install reghdfe"
            exit 199
        }
        reghdfe `depvar' `rhs' [aw = q_weight], absorb(`absorb') `vceopt' level(`level')
    }
    else if `has_hdfe' {
        reghdfe `depvar' `rhs' [aw = q_weight], noabsorb `vceopt' level(`level')
    }
    else {
        regress `depvar' `rhs' [aw = q_weight], `vceopt' level(`level')
    }

    * ---- treatment-effect summary ------------------------------------------------
    if "`model'" == "att" {
        quietly lincom _sdatt, level(`level')
        local att    = r(estimate)
        local att_se = r(se)
        local att_lb = r(lb)
        local att_ub = r(ub)
        local n_post = .
        local attlab "ATT (treat x post)"
    }
    else if `n_post' > 0 {
        local expr : subinstr local postterms " " " + ", all
        local expr = strtrim("`expr'")
        if substr("`expr'", 1, 1) == "+" local expr = substr("`expr'", 2, .)
        quietly lincom (`expr') / `n_post', level(`level')
        local att    = r(estimate)
        local att_se = r(se)
        local att_lb = r(lb)
        local att_ub = r(ub)
        local attlab "Average post-period ATT (event time >= 0, `n_post' periods)"
    }
    else {
        local att = .
        local att_se = .
        local att_lb = .
        local att_ub = .
        local attlab "ATT"
    }

    * stash plot metadata inside e() so stacked plot works later
    mata: st_global("e(stacked_model)", "`model'")
    if "`model'" == "eventstudy" {
        mata: st_global("e(stacked_ref)", "`ref'")
        mata: st_global("e(stacked_etimes)", "`etimes'")
    }
    else {
        mata: st_global("e(stacked_ref)", "")
        mata: st_global("e(stacked_etimes)", "")
    }
    mata: st_numscalar("e(stacked_att)", `att')
    mata: st_numscalar("e(stacked_att_se)", `att_se')

    if "`nodisplay'" == "" {
        display as text ""
        display as text "`attlab':"
        display as text "  estimate = " as result %10.6g `att' ///
            as text "   se = " as result %10.6g `att_se' ///
            as text "   [`level'% CI: " as result %9.6g `att_lb' ///
            as text ", " as result %9.6g `att_ub' as text "]"
    }

    return scalar att    = `att'
    return scalar att_se = `att_se'
    return scalar att_lb = `att_lb'
    return scalar att_ub = `att_ub'
    return scalar n_post = `n_post'
    return scalar ref    = `ref'
    return local  model "`model'"
    return local  fe "`fe'"
    return local  etimes "`etimes'"
end

* ---- DuckDB-backed stackreg: exact compressed-cell WLS -----------------------
* With no covariates the model is saturated in (treat, event_time), so cells
* grouped by [cluster x] treat x event_time carrying (sum w, sum w*y,
* sum w*y^2, n) reproduce the full-data WLS exactly. Cluster CR0 is identical
* on cells and rows; only the small-sample scalings must use the TRUE row
* count, which we re-apply below. Mirrors the R package's .stackreg_duck().
* Architecture follows Grant McDermott's dbreg (github.com/grantmcdermott/
* dbreg); the compression approach is developed formally in Lal, Fischer &
* Wardrop (2024), arXiv:2410.09952.
program define _stacked_reg_duck, rclass
    version 17
    syntax anything(name=depvar id="depvar") [, CLuster(string) REF(integer -1) ///
        Level(cilevel) NODisplay COVariates(string) ABSorb(string) MODel(string) ///
        FE(string) GROUPFILTER(string)]

    if "`model'" == "" local model "eventstudy"
    if "`fe'" == "interacted" {
        _stacked_reg_duck_int `depvar', cluster(`cluster') ref(`ref') ///
            level(`level') `nodisplay' covariates(`covariates') model(`model')
        return add
        exit
    }
    if "$STACKDID_DUCK_TABLE" == "" {
        display as error "no DuckDB-backed stack found; run stacked build, parquet(...) first"
        exit 301
    }
    if "`covariates'" != "" {
        display as error "covariates() are not supported with duck (they break the exact cell compression)"
        exit 198
    }
    if "`absorb'" != "" {
        display as error "absorb() is not supported with duck"
        exit 198
    }
    local table "$STACKDID_DUCK_TABLE"
    local etimes "$STACKDID_DUCK_ETIMES"

    if "`model'" == "eventstudy" {
        local has_ref : list posof "`ref'" in etimes
        if `has_ref' == 0 {
            display as error "reference period `ref' not found in the duck stack; available event times: `etimes'"
            exit 198
        }
    }

    * column checks (numeric probes; jdbc load cannot read VARCHAR)
    preserve
    foreach v in `depvar' `cluster' {
        quietly jdbc load, exec("SELECT CAST(COUNT(*) AS DOUBLE) AS found FROM (DESCRIBE `table') WHERE column_name = '`v''") clear
        if found[1] == 0 {
            display as error "column `v' not found in the duck stack"
            exit 111
        }
    }
    restore

    * cluster comes back as a dense numeric id so string cluster columns work
    * despite jdbc load's inability to read VARCHAR results. Rows with a
    * missing cluster are removed (a NULL group must not become its own
    * cluster or count toward N), matching regress/reghdfe behavior.
    local clsel ""
    local clgrp ""
    local clfilter ""
    if "`cluster'" != "" {
        local clsel "CAST(DENSE_RANK() OVER (ORDER BY `cluster') AS DOUBLE) AS sd_cl, "
        local clgrp "`cluster', "
        local clfilter " AND `cluster' IS NOT NULL"
        preserve
        quietly jdbc load, exec("SELECT CAST(COUNT(*) AS DOUBLE) AS n FROM `table' WHERE `cluster' IS NULL AND `depvar' IS NOT NULL AND q_weight IS NOT NULL AND q_weight <> 0") clear
        local n_cl_na = n[1]
        restore
        if `n_cl_na' > 0 {
            display as text "note: " as result %9.0fc `n_cl_na' ///
                as text " observation(s) with missing `cluster' (cluster) removed"
        }
    }

    preserve

    * one cell per [cluster x] treat x event_time; WHERE mirrors the weighted
    * regression dropping missing-outcome/-weight and zero-weight rows
    quietly jdbc load, exec("SELECT `clsel'CAST(treat AS DOUBLE) AS treat, CAST(event_time AS DOUBLE) AS event_time, CAST(SUM(q_weight) AS DOUBLE) AS cell_w, CAST(SUM(q_weight * `depvar') AS DOUBLE) AS cell_wy, CAST(SUM(q_weight * `depvar' * `depvar') AS DOUBLE) AS cell_wy2, CAST(COUNT(*) AS DOUBLE) AS cell_n FROM `table' WHERE `depvar' IS NOT NULL AND q_weight IS NOT NULL AND q_weight <> 0`clfilter'`groupfilter' GROUP BY `clgrp'treat, event_time") clear

    quietly gen double cell_ybar = cell_wy / cell_w
    quietly summarize cell_n, meanonly
    local N_true = r(sum)

    local clvar ""
    if "`cluster'" != "" local clvar "sd_cl"

    * regressors: the cells are grouped by treat x event_time, which is finer
    * than any design that is a function of those two, so the same cells
    * support both the event study and the static treat x post model exactly
    local postterms ""
    local n_post = 0
    if "`model'" == "att" {
        quietly gen byte post   = (event_time >= 0)
        quietly gen byte _sdatt = treat * post
        local rhs "treat post _sdatt"
    }
    else {
        local etterms ""
        local ttterms ""
        foreach e of local etimes {
            if `e' == `ref' continue
            if `e' < 0 local sfx "m`=abs(`e')'"
            else       local sfx "`e'"
            quietly gen byte _sdet_`sfx'  = (event_time == `e')
            quietly gen byte _sdtet_`sfx' = treat * (event_time == `e')
            local etterms "`etterms' _sdet_`sfx'"
            local ttterms "`ttterms' _sdtet_`sfx'"
            if `e' >= 0 {
                local postterms "`postterms' _b[_sdtet_`sfx']"
                local ++n_post
            }
        }
        local rhs "treat `etterms' `ttterms'"
    }

    if "`clvar'" != "" {
        quietly regress cell_ybar `rhs' [aw = cell_w], ///
            vce(cluster `clvar') level(`level')
    }
    else {
        quietly regress cell_ybar `rhs' [aw = cell_w], level(`level')
    }

    * ---- exact variance corrections (cells -> true rows) -----------------------
    * Rank deficiency does not break the compression: regress omits the same
    * collinear terms on the cells as it would on the full rows (identical
    * design space), and the corrections below use the estimated rank.
    local K = e(rank)
    local N_cells = e(N)
    local n_params = wordcount("`rhs'") + 1
    if `K' < `n_params' {
        display as text "note: " as result `n_params' - `K' ///
            as text " collinear term(s) omitted (handled exactly; see the regression output)"
    }
    tempname bb Vc
    matrix `bb' = e(b)
    if "`clvar'" != "" {
        * Stata: V = CR0 * (N-1)/(N-K) * G/(G-1); CR0 is identical on cells
        * and rows, so rescale the N-factor with the true row count.
        * df_r for clustered inference stays G-1.
        matrix `Vc' = e(V) * ((`N_true' - 1) / (`N_true' - `K')) ///
                           / ((`N_cells' - 1) / (`N_cells' - `K'))
        local dfr = e(df_r)
    }
    else {
        * iid: without a cluster the cells exactly saturate the model
        * (N_cells == K, zero residuals), so the cell fit's V cannot be
        * rescaled. Compute V = sigma2_true * (X'WX)^{-1} directly; the true
        * weighted RSS is recovered from sum(w*y^2) via
        *   sum_i w_i e_i^2 = wy2 - 2*yhat*wy + yhat^2*w   per cell
        mata: _stacked_duck_iidV("`bb'", "`Vc'", `N_true')
        local dfr = `N_true' - `Kused'
    }

    * repost the corrected results as the active estimates
    _stacked_duck_post, b(`bb') v(`Vc') depname(`depvar') ///
        obs(`N_true') dfr(`dfr')

    if "`nodisplay'" == "" {
        ereturn display, level(`level')
    }

    * ---- treatment-effect summary (delta method) --------------------------------
    if "`model'" == "att" {
        quietly lincom _sdatt, level(`level')
        local att    = r(estimate)
        local att_se = r(se)
        local att_lb = r(lb)
        local att_ub = r(ub)
        local n_post = .
    }
    else if `n_post' > 0 {
        local expr : subinstr local postterms " " " + ", all
        local expr = strtrim("`expr'")
        if substr("`expr'", 1, 1) == "+" local expr = substr("`expr'", 2, .)
        quietly lincom (`expr') / `n_post', level(`level')
        local att    = r(estimate)
        local att_se = r(se)
        local att_lb = r(lb)
        local att_ub = r(ub)
    }
    else {
        local att = .
        local att_se = .
        local att_lb = .
        local att_ub = .
    }

    mata: st_global("e(stacked_model)", "`model'")
    if "`model'" == "eventstudy" {
        mata: st_global("e(stacked_ref)", "`ref'")
        mata: st_global("e(stacked_etimes)", "`etimes'")
    }
    else {
        mata: st_global("e(stacked_ref)", "")
        mata: st_global("e(stacked_etimes)", "")
    }
    mata: st_numscalar("e(stacked_att)", `att')
    mata: st_numscalar("e(stacked_att_se)", `att_se')

    if "`nodisplay'" == "" {
        display as text ""
        display as text "(estimated from " as result %14.0fc `N_true' ///
            as text " rows compressed to " as result `N_cells' as text " cells inside DuckDB)"
        display as text "Average post-period ATT (event time >= 0, `n_post' periods):"
        display as text "  estimate = " as result %10.6g `att' ///
            as text "   se = " as result %10.6g `att_se' ///
            as text "   [`level'% CI: " as result %9.6g `att_lb' ///
            as text ", " as result %9.6g `att_ub' as text "]"
    }

    restore

    return scalar att    = `att'
    return scalar att_se = `att_se'
    return scalar att_lb = `att_lb'
    return scalar att_ub = `att_ub'
    return scalar n_post = `n_post'
    return scalar ref    = `ref'
    return local  etimes "`etimes'"
end

* ---- post corrected (b, V) as the active e() results --------------------------
program define _stacked_duck_post, eclass
    version 17
    syntax , B(name) V(name) DEPname(string) OBS(real) DFR(real)
    tempname bb VV
    matrix `bb' = `b'
    matrix `VV' = `v'
    ereturn post `bb' `VV', depname(`depname') obs(`= `obs'')
    ereturn scalar df_r = `dfr'
    ereturn local vcetype ""
    ereturn local cmd "stacked"
end

* ---- per-timing-group driver ---------------------------------------------------
program define _stacked_reg_bygroup, rclass
    version 16
    syntax anything(name=depvar id="depvar") [, CLuster(string) REF(integer -1) ///
        Level(cilevel) NODisplay DUCK MODel(string) FE(string) ///
        UNITvar(string) TIMEvar(string) COVariates(string)]

    * cohort list and aggregation weights (treated Q-weight shares)
    if "`duck'" != "" {
        preserve
        quietly jdbc load, exec("SELECT CAST(sub_exp AS DOUBLE) AS sub_exp, CAST(SUM(q_weight) AS DOUBLE) AS w FROM $STACKDID_DUCK_TABLE WHERE treat = 1 GROUP BY sub_exp ORDER BY sub_exp") clear
        mkmat sub_exp w, matrix(__sdgw)
        restore
    }
    else {
        capture confirm variable sub_exp
        if _rc {
            display as error "variable sub_exp not found; run stacked build first"
            exit 111
        }
        preserve
        quietly keep if treat == 1
        collapse (sum) w = q_weight, by(sub_exp)
        sort sub_exp
        mkmat sub_exp w, matrix(__sdgw)
        restore
    }
    local ngrp = rowsof(__sdgw)
    local wtot = 0
    forvalues r = 1/`ngrp' {
        local wtot = `wtot' + __sdgw[`r', 2]
    }

    tempname GA GC
    local havecoefs = 0
    forvalues r = 1/`ngrp' {
        local g = __sdgw[`r', 1]
        local wg = __sdgw[`r', 2] / `wtot'

        if "`duck'" != "" {
            _stacked_reg_duck `depvar', cluster(`cluster') ref(`ref') ///
                level(`level') nodisplay model(`model') ///
                groupfilter(" AND sub_exp = `g'")
        }
        else {
            preserve
            quietly keep if sub_exp == `g'
            _stacked_reg `depvar', cluster(`cluster') ref(`ref') ///
                level(`level') nodisplay model(`model') fe(`fe') ///
                unitvar(`unitvar') timevar(`timevar') covariates(`covariates')
            restore
        }
        matrix `GA' = nullmat(`GA') \ ///
            (`g', r(att), r(att_se), r(att_lb), r(att_ub), `wg')

        * per-cohort event-study coefficients for the plot
        if "`model'" != "att" {
            local etimes "`r(etimes)'"
            foreach e of local etimes {
                if `e' == `ref' {
                    matrix `GC' = nullmat(`GC') \ (`g', `e', 0, ., `wg')
                    continue
                }
                if `e' < 0 local sfx "m`=abs(`e')'"
                else       local sfx "`e'"
                matrix `GC' = nullmat(`GC') \ ///
                    (`g', `e', _b[_sdtet_`sfx'], _se[_sdtet_`sfx'], `wg')
            }
            local havecoefs = 1
        }
    }

    * pooled fit last, so e() holds the pooled model afterwards
    if "`duck'" != "" {
        _stacked_reg_duck `depvar', cluster(`cluster') ref(`ref') ///
            level(`level') nodisplay model(`model')
    }
    else {
        _stacked_reg `depvar', cluster(`cluster') ref(`ref') ///
            level(`level') nodisplay model(`model') fe(`fe') ///
            unitvar(`unitvar') timevar(`timevar') covariates(`covariates')
    }
    local p_att    = r(att)
    local p_att_se = r(att_se)

    matrix colnames `GA' = sub_exp att se lb ub weight
    matrix STACKDID_BG_ATT = `GA'
    global STACKDID_BG_MODEL "`model'"
    global STACKDID_BG_REF "`ref'"
    if `havecoefs' {
        matrix colnames `GC' = sub_exp event_time b se weight
        matrix STACKDID_BG_COEFS = `GC'
    }
    else {
        capture matrix drop STACKDID_BG_COEFS
    }

    * display: cohort table + aggregation identity
    if "`nodisplay'" == "" {
        display as text ""
        display as text "ATT by timing group (weights = treated Q-weight shares)"
        display as text "{hline 64}"
        display as text %12s "sub_exp" %12s "att" %12s "se" %12s "weight"
        display as text "{hline 64}"
        local wsum = 0
        forvalues r = 1/`ngrp' {
            display as result %12.0g `GA'[`r',1] %12.6g `GA'[`r',2] ///
                %12.6g `GA'[`r',3] %12.4f `GA'[`r',6]
            local wsum = `wsum' + `GA'[`r',2] * `GA'[`r',6]
        }
        display as text "{hline 64}"
        display as text "pooled: " as result %10.6g `p_att' ///
            as text " (se " as result %9.6g `p_att_se' ///
            as text ");  weighted sum of cohort ATTs: " as result %10.6g `wsum'
    }

    return matrix group_att = `GA', copy
    return scalar att    = `p_att'
    return scalar att_se = `p_att_se'
    return scalar n_groups = `ngrp'
end

* ---- duck fe(interacted): FWL demeaning inside DuckDB --------------------------
* The interacted specification absorbs unit#sub_exp and time#sub_exp fixed
* effects. Unit-level FEs would defeat compression, but with balanced windows
* and q-weights constant within (unit, sub_exp) -- guaranteed by trimming for
* the standard weight types -- the FWL projection on the unit FEs is plain
* within-(unit, sub_exp) demeaning of the outcome, done in SQL. The demeaned
* regression compresses to [cluster x] sub_exp x treat x event_time cells;
* regressing the demeaned cell means on treat + treat#event interactions +
* event#sub_exp dummies reproduces the row-level reghdfe coefficients exactly
* (the added directions are orthogonal in balanced windows). Cluster SEs are
* rescaled to reghdfe's row-level dof convention (nested unit FEs excluded).
* Mirrors the R package's .stackreg_duck_interacted().
program define _stacked_reg_duck_int, rclass
    version 17
    syntax anything(name=depvar id="depvar") [, CLuster(string) REF(integer -1) ///
        Level(cilevel) NODisplay COVariates(string) MODel(string)]

    if "$STACKDID_DUCK_TABLE" == "" {
        display as error "no DuckDB-backed stack found; run stacked build, parquet(...) first"
        exit 301
    }
    if "`covariates'" != "" {
        display as error "covariates() are not supported with duck"
        exit 198
    }
    if "`cluster'" == "" {
        display as error "fe(interacted) with duck requires cluster(); group-level clustering is the standard for stacked designs"
        exit 198
    }
    local table "$STACKDID_DUCK_TABLE"
    local etimes "$STACKDID_DUCK_ETIMES"
    local unit "$STACKDID_DUCK_UNIT"
    if "`unit'" == "" {
        display as error "duck stack does not record the unit variable; rebuild with this version of stacked"
        exit 301
    }
    local n_et : word count `etimes'

    preserve

    * guards: q_weight constant within (unit, sub_exp); unit nested in cluster;
    * balanced windows after missing-data drops
    quietly jdbc load, exec("SELECT CAST(COUNT(*) AS DOUBLE) AS bad FROM (SELECT `unit', sub_exp FROM `table' GROUP BY `unit', sub_exp HAVING COUNT(DISTINCT q_weight) > 1)") clear
    if bad[1] > 0 {
        display as error "fe(interacted) with duck requires q_weights constant within unit x sub-experiment (not satisfied, e.g. period-specific population weights)"
        exit 459
    }
    quietly jdbc load, exec("SELECT CAST(COUNT(*) AS DOUBLE) AS bad FROM (SELECT `unit' FROM `table' GROUP BY `unit' HAVING COUNT(DISTINCT `cluster') > 1)") clear
    if bad[1] > 0 {
        display as error "fe(interacted) with duck requires units nested within clusters"
        exit 459
    }
    quietly jdbc load, exec("SELECT CAST(COUNT(*) AS DOUBLE) AS bad FROM (SELECT `unit', sub_exp FROM `table' WHERE `depvar' IS NOT NULL AND q_weight IS NOT NULL AND q_weight <> 0 GROUP BY `unit', sub_exp HAVING COUNT(*) <> `n_et')") clear
    if bad[1] > 0 {
        display as error "fe(interacted) with duck requires balanced windows (no missing outcomes inside the kappa window)"
        exit 459
    }

    * demeaned cells: FWL projection on unit#sub_exp fixed effects in SQL
    quietly jdbc load, exec("WITH dm AS (SELECT CAST(DENSE_RANK() OVER (ORDER BY `cluster') AS DOUBLE) AS sd_cl, sub_exp, treat, event_time, q_weight, `depvar' - AVG(`depvar') OVER (PARTITION BY `unit', sub_exp) AS ydm FROM `table' WHERE `depvar' IS NOT NULL AND q_weight IS NOT NULL AND q_weight <> 0 AND `cluster' IS NOT NULL) SELECT sd_cl, CAST(sub_exp AS DOUBLE) AS sub_exp, CAST(treat AS DOUBLE) AS treat, CAST(event_time AS DOUBLE) AS event_time, CAST(SUM(q_weight) AS DOUBLE) AS cell_w, CAST(SUM(q_weight * ydm) AS DOUBLE) AS cell_wy, CAST(SUM(q_weight * ydm * ydm) AS DOUBLE) AS cell_wy2, CAST(COUNT(*) AS DOUBLE) AS cell_n FROM dm GROUP BY sd_cl, sub_exp, treat, event_time") clear

    quietly gen double cell_ybar = cell_wy / cell_w
    quietly summarize cell_n, meanonly
    local N_true = r(sum)
    quietly egen long _sdesub = group(sub_exp event_time)
    quietly tab _sdesub
    local n_esub = r(r)
    quietly tab sub_exp
    local n_sub = r(r)

    * design: treat + raw treat#event interactions + esub dummies (the raw
    * span equals the demeaned span once treat is included; extra directions
    * are orthogonal in balanced windows)
    local postterms ""
    local n_post = 0
    local n_ints = 0
    if "`model'" == "att" {
        quietly gen byte post   = (event_time >= 0)
        quietly gen byte _sdatt = treat * post
        local rhs "treat _sdatt"
        local n_ints = 1
    }
    else {
        local ttterms ""
        foreach e of local etimes {
            if `e' == `ref' continue
            if `e' < 0 local sfx "m`=abs(`e')'"
            else       local sfx "`e'"
            quietly gen byte _sdtet_`sfx' = treat * (event_time == `e')
            local ttterms "`ttterms' _sdtet_`sfx'"
            if `e' >= 0 {
                local postterms "`postterms' _b[_sdtet_`sfx']"
                local ++n_post
            }
            local ++n_ints
        }
        local rhs "treat `ttterms'"
    }

    quietly regress cell_ybar `rhs' i._sdesub [aw = cell_w], ///
        vce(cluster sd_cl) level(`level')

    * CR0 is identical on cells and rows (and invariant to the aweight
    * normalization); rescale to the row-level engine convention:
    * K_target counts the interaction coefficients plus the FULL size of
    * the event#sub_exp fixed effect, with the cluster-nested unit#sub_exp
    * effect excluded entirely. reghdfe (Stata rows) and fixest (R rows)
    * agree on this convention here, and it matches the R duck path
    * exactly (certified cross-language via the golden numbers).
    * count parameters directly: e(rank) is unreliable under vce(cluster)
    local K_cells = 0
    local _allnm : colnames e(b)
    foreach nm of local _allnm {
        _ms_parse_parts `nm'
        if !r(omit) local ++K_cells
    }
    local K_target = `n_ints' + `n_esub'
    local N_cells = e(N)
    tempname bb Vc
    matrix `bb' = e(b)
    matrix `Vc' = e(V) * ((`N_true' - 1) / (`N_true' - `K_target')) ///
                       / ((`N_cells' - 1) / (`N_cells' - `K_cells'))
    local dfr = e(df_r)

    _stacked_duck_post, b(`bb') v(`Vc') depname(`depvar') ///
        obs(`N_true') dfr(`dfr')

    if "`nodisplay'" == "" {
        ereturn display, level(`level')
    }

    * ---- treatment-effect summary --------------------------------------------------
    if "`model'" == "att" {
        quietly lincom _sdatt, level(`level')
        local att    = r(estimate)
        local att_se = r(se)
        local att_lb = r(lb)
        local att_ub = r(ub)
        local n_post = .
    }
    else if `n_post' > 0 {
        local expr : subinstr local postterms " " " + ", all
        local expr = strtrim("`expr'")
        if substr("`expr'", 1, 1) == "+" local expr = substr("`expr'", 2, .)
        quietly lincom (`expr') / `n_post', level(`level')
        local att    = r(estimate)
        local att_se = r(se)
        local att_lb = r(lb)
        local att_ub = r(ub)
    }
    else {
        local att = .
        local att_se = .
        local att_lb = .
        local att_ub = .
    }

    mata: st_global("e(stacked_model)", "`model'")
    mata: st_global("e(stacked_fe)", "interacted")
    if "`model'" == "eventstudy" {
        mata: st_global("e(stacked_ref)", "`ref'")
        mata: st_global("e(stacked_etimes)", "`etimes'")
    }
    mata: st_numscalar("e(stacked_att)", `att')
    mata: st_numscalar("e(stacked_att_se)", `att_se')

    if "`nodisplay'" == "" {
        display as text ""
        display as text "(fe(interacted) via in-database FWL demeaning: " ///
            as result %12.0fc `N_true' as text " rows compressed to " ///
            as result `N_cells' as text " cells)"
        display as text "Average post-period ATT:  estimate = " as result %10.6g `att' ///
            as text "   se = " as result %10.6g `att_se'
    }

    restore

    return scalar att    = `att'
    return scalar att_se = `att_se'
    return scalar att_lb = `att_lb'
    return scalar att_ub = `att_ub'
    return scalar n_post = `n_post'
    return scalar ref    = `ref'
    return local  etimes "`etimes'"
end

* ---- Mata: exact iid V for the duck cell regression ---------------------------
mata:
void _stacked_duck_iidV(string scalar bname, string scalar vname,
                         real scalar Ntrue)
{
    real matrix X, XtWX, bread, V
    real colvector w, wy, wy2, b, yhat
    string matrix stripe
    real scalar k, n, j, K, rss
    string scalar nm

    stripe = st_matrixcolstripe(bname)
    k = rows(stripe)
    n = st_nobs()
    X = J(n, k, 1)
    for (j = 1; j <= k; j++) {
        nm = stripe[j, 2]
        if (nm == "_cons") continue
        if (substr(nm, 1, 2) == "o.") {
            X[., j] = J(n, 1, 0)      // omitted term
            continue
        }
        X[., j] = st_data(., nm)
    }
    w   = st_data(., "cell_w")
    wy  = st_data(., "cell_wy")
    wy2 = st_data(., "cell_wy2")
    b   = st_matrix(bname)'

    yhat = X * b
    rss  = sum(wy2) - 2 * sum(yhat :* wy) + sum((yhat :^ 2) :* w)

    XtWX  = cross(X, w, X)
    bread = invsym(XtWX)
    K = k - diag0cnt(bread)

    V = (rss / (Ntrue - K)) :* bread
    st_matrix(vname, V)
    st_matrixcolstripe(vname, stripe)
    st_matrixrowstripe(vname, stripe)
    st_local("Kused", strofreal(K))
}
end
