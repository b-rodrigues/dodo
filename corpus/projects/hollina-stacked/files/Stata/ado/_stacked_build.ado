*! version 0.1.0  02jul2026
*! stacked build: construct the stacked dataset with Q-weights
*! Replaces the data in memory with the stacked dataset.
program define _stacked_build, rclass
    version 16

    * parquet(): DuckDB-backed path -- the stack is built inside DuckDB and
    * never enters Stata memory. Variable options become column names.
    syntax [anything], [ Time(string) Unit(string) Adopt(string)        ///
          KPRE(integer 3) KPOST(integer 2)                              ///
          CONTROLtype(string) NYThorizon(integer -1)                    ///
          WEIGHTvar(string) DATAtype(string)                            ///
          WEIGHTtype(string) POPvar(string) REPLACE                     ///
          PARQUET(string) TABLE(name) ]

    if `"`parquet'"' != "" {
        _stacked_build_duck, time(`time') unit(`unit') adopt(`adopt')  ///
            kpre(`kpre') kpost(`kpost') controltype(`controltype')      ///
            nythorizon(`nythorizon') weightvar(`weightvar')             ///
            datatype(`datatype') weighttype(`weighttype')               ///
            popvar(`popvar') parquet(`"`parquet'"') table(`table')
        return add
        exit
    }

    * in-memory path: validate the variable arguments properly
    foreach o in time unit adopt {
        if "``o''" == "" {
            display as error "option `o'() required"
            exit 198
        }
        confirm variable ``o''
    }
    confirm numeric variable `time' `adopt'
    if "`weightvar'" != "" confirm numeric variable `weightvar'
    if "`popvar'"    != "" confirm numeric variable `popvar'

    * ---- validate arguments -------------------------------------------------
    if `kpre' < 0 | `kpost' < 0 {
        display as error "kpre() and kpost() must be non-negative integers"
        exit 198
    }

    if "`controltype'" == "" local controltype "both"
    if !inlist("`controltype'", "both", "never_treated", "not_yet_treated", ///
               "never", "notyet") {
        display as error "controltype() must be both, never_treated, or not_yet_treated"
        exit 198
    }
    if "`controltype'" == "never"  local controltype "never_treated"
    if "`controltype'" == "notyet" local controltype "not_yet_treated"

    if `nythorizon' != -1 {
        if "`controltype'" == "never_treated" {
            display as error "nythorizon() only applies when controltype() is both or not_yet_treated"
            exit 198
        }
        if `nythorizon' < 1 {
            display as error "nythorizon() must be a positive integer"
            exit 198
        }
    }

    if "`datatype'" == "" local datatype "panel"
    if "`datatype'" == "rcs" local datatype "repeated_cross_section"
    if !inlist("`datatype'", "panel", "repeated_cross_section") {
        display as error "datatype() must be panel or repeated_cross_section (rcs)"
        exit 198
    }

    if "`weighttype'" == "" local weighttype "unit_weights"
    * deprecated aliases, mapped silently (as in the R package)
    if "`weighttype'" == "att"              local weighttype "unit_weights"
    if "`weighttype'" == "pop_time_varying" local weighttype "pop_total_periods"
    if !inlist("`weighttype'", "unit_weights", "population_between",      ///
               "pop_constant", "pop_total_periods", "pop_period_specific", ///
               "sample_share") {
        display as error "invalid weighttype(): `weighttype'"
        exit 198
    }

    local poptypes "population_between pop_constant pop_total_periods pop_period_specific"
    if strpos(" `poptypes' ", " `weighttype' ") {
        if "`popvar'" == "" {
            display as error "popvar() is required when weighttype(`weighttype')"
            exit 198
        }
        if "`weighttype'" == "pop_constant" {
            tempvar sdp
            quietly bysort `unit' (`popvar'): gen double `sdp' = ///
                (`popvar'[1] != `popvar'[_N])
            quietly count if `sdp'
            if r(N) > 0 {
                display as error "population variable `popvar' varies over time within units;"
                display as error "use weighttype(pop_total_periods) or weighttype(pop_period_specific) for time-varying populations"
                exit 459
            }
            drop `sdp'
        }
    }

    * ---- variable-name conflicts -------------------------------------------
    local conflicts ""
    foreach v in sub_exp event_time treat post q_weight {
        capture confirm variable `v', exact
        if _rc == 0 local conflicts "`conflicts' `v'"
    }
    if "`conflicts'" != "" {
        if "`replace'" == "" {
            display as error "variable name conflicts detected; the following variables already exist:"
            display as error "  `conflicts'"
            display as error "rename them, or specify the replace option to overwrite"
            exit 110
        }
        drop `conflicts'
    }

    * ---- adoption must be constant within unit ------------------------------
    tempvar chk
    quietly bysort `unit' (`adopt'): gen double `chk' = ///
        (`adopt'[1] != `adopt'[_N])
    quietly count if `chk'
    if r(N) > 0 {
        display as error "adoption variable `adopt' varies within unit; a unit-constant adoption time is required"
        exit 459
    }
    drop `chk'

    * ---- feasible adoption cohorts ------------------------------------------
    quietly summarize `time', meanonly
    local tmin = r(min)
    local tmax = r(max)

    quietly levelsof `adopt', local(adoptions)
    if "`adoptions'" == "" {
        display as error "no treatment adoption times found in data; all values of `adopt' are missing"
        exit 2000
    }

    local feasible ""
    foreach a of local adoptions {
        if (`a' - `kpre' >= `tmin') & (`a' + `kpost' <= `tmax') {
            local feasible "`feasible' `a'"
        }
    }
    local feasible : list clean feasible
    local n_sub : word count `feasible'
    if `n_sub' == 0 {
        display as error "no feasible sub-experiments with kpre=`kpre', kpost=`kpost'"
        display as error "data time range: `tmin' to `tmax'; adoption times: `adoptions'"
        display as error "try smaller kappa values"
        exit 2000
    }

    * ---- build sub-experiments and stack ------------------------------------
    tempfile base stack
    quietly save `base'

    local first = 1
    foreach focal of local feasible {
        quietly use `base', clear
        quietly keep if `time' >= `focal' - `kpre' & `time' <= `focal' + `kpost'

        quietly gen byte treat = (`adopt' == `focal') if !missing(`adopt')
        quietly replace treat = 0 if missing(treat)

        tempvar ctrl
        if "`controltype'" == "never_treated" {
            quietly gen byte `ctrl' = missing(`adopt')
        }
        else {
            local nyt "(!missing(`adopt') & `adopt' > `focal' + `kpost'"
            if `nythorizon' != -1 {
                local nyt "`nyt' & `adopt' <= `focal' + `kpost' + `nythorizon'"
            }
            local nyt "`nyt')"
            if "`controltype'" == "not_yet_treated" {
                quietly gen byte `ctrl' = `nyt'
            }
            else {
                quietly gen byte `ctrl' = missing(`adopt') | `nyt'
            }
        }

        quietly keep if treat == 1 | `ctrl' == 1
        quietly drop `ctrl'

        quietly gen double sub_exp    = `focal'
        quietly gen double event_time = `time' - `focal'
        quietly gen byte   post       = (`time' >= `focal')

        if `first' {
            quietly save `stack'
            local first = 0
        }
        else {
            quietly append using `stack'
            quietly save `stack', replace
        }
    }
    quietly use `stack', clear

    * ---- drop unidentified sub-experiments -----------------------------------
    * Sub-experiments lacking treated or control units carry no identifying
    * variation (their rows are absorbed by the interacted fixed effects), but
    * if kept they would still receive Q-target mass, silently shifting the
    * Q-weighted aggregate toward unidentified cohorts. Drop them BEFORE the
    * Q-weights are computed. (Mirrors build_stack() in the R package.)
    local n_unident 0
    tempvar nt nc
    quietly egen double `nt' = total(treat), by(sub_exp)
    quietly egen double `nc' = total(1 - treat), by(sub_exp)
    quietly levelsof sub_exp if `nt' == 0 | `nc' == 0, local(unidentified)
    if "`unidentified'" != "" {
        quietly drop if `nt' == 0 | `nc' == 0
        if _N == 0 {
            display as error "no sub-experiment has both treated and control units (controltype = `controltype')"
            if "`controltype'" == "both" ///
                display as error "no usable control units exist at these kappas"
            else ///
                display as error "try controltype(both) or a smaller kpost()"
            exit 2000
        }
        local feasible : list feasible - unidentified
        local n_sub : word count `feasible'
        local n_unident : word count `unidentified'
        display as error "warning: dropped `n_unident' unidentified sub-experiment(s) without both treated and control units: `unidentified'"
        display as error "their event-time effects are not identified, and keeping them would assign Q-weight mass to cohorts that contribute no information"
    }
    quietly drop `nt' `nc'

    * ---- Q-weights -----------------------------------------------------------
    * Effective row weight for the share computations (survey weights or 1)
    tempvar w
    if "`weightvar'" != "" quietly gen double `w' = `weightvar'
    else                   quietly gen double `w' = 1

    if "`datatype'" == "panel" {
        _stacked_qw_panel, w(`w') weighttype(`weighttype') ///
            popvar(`popvar') unit(`unit')
    }
    else {
        _stacked_qw_rcs, w(`w') weighttype(`weighttype') ///
            popvar(`popvar') unit(`unit')
    }
    drop `w'

    label variable sub_exp    "Sub-experiment (focal adoption time)"
    label variable event_time "Event time relative to adoption"
    label variable treat      "Treated in this sub-experiment"
    label variable post       "Post-treatment period"
    label variable q_weight   "Stacked DiD Q-weight"

    * remember the panel identifiers so stacked reg, fe(interacted) can
    * build the unit#sub_exp and time#sub_exp fixed effects automatically
    char _dta[stacked_unit] `unit'
    char _dta[stacked_time] `time'

    * remember the weighting basis so stacked summary can recast the
    * precision/corrective weights and D on the same masses (populations,
    * survey weights, ...) that were used to build the Q-weights
    char _dta[stacked_weighttype] `weighttype'
    char _dta[stacked_popvar]     `popvar'
    char _dta[stacked_weightvar]  `weightvar'
    char _dta[stacked_datatype]   `datatype'

    * ---- report --------------------------------------------------------------
    quietly count
    local n_obs = r(N)
    quietly count if treat == 1
    local n_treated = r(N)
    local n_control = `n_obs' - `n_treated'

    display as text ""
    display as text "Stacked dataset built ({bf:`n_sub'} sub-experiments)"
    display as text "  observations: " as result %12.0fc `n_obs'
    display as text "  treated:      " as result %12.0fc `n_treated'
    display as text "  control:      " as result %12.0fc `n_control'
    display as text "  event time:   " as result "-`kpre' to `kpost'"
    display as text "  adoption times: " as result "`feasible'"

    return scalar n_obs     = `n_obs'
    return scalar n_treated = `n_treated'
    return scalar n_control = `n_control'
    return scalar n_sub_exp = `n_sub'
    return scalar n_unidentified_sub_exp = `n_unident'
    return local  adoption_times "`feasible'"
    return local  controltype "`controltype'"
    return local  datatype "`datatype'"
    return local  weighttype "`weighttype'"
end

* ---- panel Q-weights (no event-time adjustment) ------------------------------
program define _stacked_qw_panel
    version 16
    syntax , W(varname numeric) WEIGHTtype(string) [ POPvar(varname numeric) Unit(varname) ]

    tempvar st_t st_c sb_t sb_c num_sh ctl_sh

    * control share denominators (counts, always w-based)
    quietly egen double `st_t' = total(treat * `w')
    quietly egen double `st_c' = total((1 - treat) * `w')
    quietly egen double `sb_t' = total(treat * `w'), by(sub_exp)
    quietly egen double `sb_c' = total((1 - treat) * `w'), by(sub_exp)

    quietly gen double `ctl_sh' = `sb_c' / `st_c'

    if "`weighttype'" == "unit_weights" {
        quietly gen double `num_sh' = `sb_t' / `st_t'
    }
    else if "`weighttype'" == "population_between" {
        tempvar stp sbp
        quietly egen double `stp' = total(treat * `w' * `popvar')
        quietly egen double `sbp' = total(treat * `w' * `popvar'), by(sub_exp)
        quietly gen double `num_sh' = `sbp' / `stp'
    }
    else if inlist("`weighttype'", "pop_constant", "pop_total_periods", "pop_period_specific") {
        * full population weighting: effective shares on both sides
        tempvar set sec sbt sbc
        quietly egen double `set' = total(treat * `w' * `popvar')
        quietly egen double `sec' = total((1 - treat) * `w' * `popvar')
        quietly egen double `sbt' = total(treat * `w' * `popvar'), by(sub_exp)
        quietly egen double `sbc' = total((1 - treat) * `w' * `popvar'), by(sub_exp)
        quietly gen double `num_sh' = `sbt' / `set'
        quietly replace `ctl_sh'   = `sbc' / `sec'
    }
    else if "`weighttype'" == "sample_share" {
        tempvar stn sbn
        quietly egen double `stn' = total(`w')
        quietly egen double `sbn' = total(`w'), by(sub_exp)
        quietly gen double `num_sh' = `sbn' / `stn'
    }

    quietly gen double q_weight = `w'
    quietly replace q_weight = `w' * `num_sh' / `ctl_sh' if treat == 0

    * row-level population multipliers (treated and control alike)
    if inlist("`weighttype'", "pop_constant", "pop_period_specific") {
        quietly replace q_weight = q_weight * `popvar'
    }
    else if "`weighttype'" == "pop_total_periods" {
        tempvar pti
        quietly egen double `pti' = total(`popvar'), by(`unit' sub_exp)
        quietly replace q_weight = q_weight * `pti'
    }
end

* ---- repeated cross-section Q-weights (event-time adjustment) ----------------
program define _stacked_qw_rcs
    version 16
    syntax , W(varname numeric) WEIGHTtype(string) [ POPvar(varname numeric) Unit(varname) ]

    tempvar st_t st_c sb_t sb_c ste_t ste_c sbe_t sbe_c num_sh et_t_sh et_c_sh

    quietly egen double `st_t' = total(treat * `w')
    quietly egen double `st_c' = total((1 - treat) * `w')
    quietly egen double `sb_t' = total(treat * `w'), by(sub_exp)
    quietly egen double `sb_c' = total((1 - treat) * `w'), by(sub_exp)

    * event-time level counts (composition adjustment)
    quietly egen double `ste_t' = total(treat * `w'), by(event_time)
    quietly egen double `ste_c' = total((1 - treat) * `w'), by(event_time)
    quietly egen double `sbe_t' = total(treat * `w'), by(sub_exp event_time)
    quietly egen double `sbe_c' = total((1 - treat) * `w'), by(sub_exp event_time)

    quietly gen double `et_t_sh' = `sbe_t' / `ste_t'
    quietly gen double `et_c_sh' = `sbe_c' / `ste_c'

    if "`weighttype'" == "unit_weights" {
        quietly gen double `num_sh' = `sb_t' / `st_t'
    }
    else if inlist("`weighttype'", "population_between", "pop_constant", "pop_period_specific") {
        tempvar stp sbp
        quietly egen double `stp' = total(treat * `w' * `popvar')
        quietly egen double `sbp' = total(treat * `w' * `popvar'), by(sub_exp)
        quietly gen double `num_sh' = `sbp' / `stp'
    }
    else if "`weighttype'" == "pop_total_periods" {
        tempvar pti stp sbp
        quietly egen double `pti' = total(`popvar'), by(`unit' sub_exp)
        quietly egen double `stp' = total(treat * `w' * `pti')
        quietly egen double `sbp' = total(treat * `w' * `pti'), by(sub_exp)
        quietly gen double `num_sh' = `sbp' / `stp'
    }
    else if "`weighttype'" == "sample_share" {
        tempvar stn sbn
        quietly egen double `stn' = total(`w')
        quietly egen double `sbn' = total(`w'), by(sub_exp)
        quietly gen double `num_sh' = `sbn' / `stn'
    }

    * both treated and control get the event-time composition adjustment
    quietly gen double q_weight = `num_sh' / `et_t_sh' if treat == 1
    quietly replace   q_weight = `num_sh' / `et_c_sh' if treat == 0

    * multiply by survey weight (w = 1 when none, so harmless)
    quietly replace q_weight = `w' * q_weight

    * period-specific population multipliers
    if inlist("`weighttype'", "pop_constant", "pop_period_specific") {
        quietly replace q_weight = q_weight * `popvar'
    }
    else if "`weighttype'" == "pop_total_periods" {
        tempvar pti2
        quietly egen double `pti2' = total(`popvar'), by(`unit' sub_exp)
        quietly replace q_weight = q_weight * `pti2'
    }
end

* ---- DuckDB (parquet) build: the stack never enters Stata memory -------------
program define _stacked_build_duck, rclass
    version 17
    syntax , Time(name) Unit(name) Adopt(name) KPRE(integer) KPOST(integer) ///
        PARQUET(string) [ CONTROLtype(string) NYThorizon(integer -1)        ///
        WEIGHTvar(name) DATAtype(string) WEIGHTtype(string) POPvar(name)    ///
        TABLE(name) ]

    if "`controltype'" == "" local controltype "both"
    if "`controltype'" == "never"  local controltype "never_treated"
    if "`controltype'" == "notyet" local controltype "not_yet_treated"
    if "`datatype'" == "" local datatype "panel"
    if "`datatype'" == "rcs" local datatype "repeated_cross_section"
    if "`datatype'" != "panel" {
        display as error "datatype(`datatype') is not yet supported with parquet(); only panel data for now"
        exit 198
    }
    if "`weighttype'" == "" local weighttype "unit_weights"
    if "`weighttype'" == "att"              local weighttype "unit_weights"
    if "`weighttype'" == "pop_time_varying" local weighttype "pop_total_periods"
    local poptypes "population_between pop_constant pop_total_periods pop_period_specific"
    if strpos(" `poptypes' ", " `weighttype' ") & "`popvar'" == "" {
        display as error "popvar() is required when weighttype(`weighttype')"
        exit 198
    }
    if "`table'" == "" local table "stacked_stack"
    if `kpre' < 0 | `kpost' < 0 {
        display as error "kpre() and kpost() must be non-negative integers"
        exit 198
    }

    _stacked_duckutil ensureconnect
    _stacked_duckutil checks, parquet(`"`parquet'"') time(`time') unit(`unit') ///
        adopt(`adopt') popvar(`popvar') weightvar(`weightvar') weighttype(`weighttype')
    _stacked_duckutil basesql, parquet(`"`parquet'"') time(`time') adopt(`adopt')
    local base "`r(base)'"

    * feasibility check (same error text as the in-memory path)
    preserve
    quietly jdbc load, exec("SELECT CAST(COUNT(*) AS DOUBLE) AS n_adopt, CAST(SUM(CASE WHEN a - `kpre' >= tmin AND a + `kpost' <= tmax THEN 1 ELSE 0 END) AS DOUBLE) AS n_feas FROM (SELECT DISTINCT `adopt' AS a FROM (`base') WHERE `adopt' IS NOT NULL), (SELECT MIN(`time') AS tmin, MAX(`time') AS tmax FROM (`base'))") clear
    if n_adopt[1] == 0 {
        display as error "no treatment adoption times found in data; all values of `adopt' are missing"
        exit 2000
    }
    if n_feas[1] == 0 {
        display as error "no feasible sub-experiments with kpre=`kpre', kpost=`kpost'; try smaller kappa values"
        exit 2000
    }
    local n_sub = n_feas[1]
    restore

    _stacked_duckutil ctrlpred, controltype(`controltype') a("b.`adopt'") ///
        focal("c.focal") kq(`kpost') nythorizon(`nythorizon')
    local ctrl "`r(pred)'"

    local wexpr ""
    if "`weightvar'" != "" local wexpr "s.`weightvar'"
    local pexpr ""
    if "`popvar'" != "" local pexpr "s.`popvar'"
    _stacked_duckutil qwexpr, weighttype(`weighttype') w(`wexpr') pop(`pexpr') unit(`unit')
    local qw "`r(expr)'"

    * sub_ok keeps identified sub-experiments only: cohorts lacking treated
    * or control units carry no identifying variation but would still receive
    * Q-target mass (mirrors the in-memory path and the R package)
    jdbc exec "CREATE OR REPLACE TABLE `table' AS WITH base AS (`base'), cohorts AS (SELECT DISTINCT `adopt' AS focal FROM base WHERE `adopt' IS NOT NULL AND `adopt' - `kpre' >= (SELECT MIN(`time') FROM base) AND `adopt' + `kpost' <= (SELECT MAX(`time') FROM base)), sub AS (SELECT b.*, c.focal AS sub_exp, b.`time' - c.focal AS event_time, CASE WHEN b.`adopt' = c.focal THEN 1 ELSE 0 END AS treat, CASE WHEN b.`time' >= c.focal THEN 1 ELSE 0 END AS post FROM base b JOIN cohorts c ON b.`time' BETWEEN c.focal - `kpre' AND c.focal + `kpost' AND (b.`adopt' = c.focal OR `ctrl')), sub_ok AS (SELECT * FROM sub WHERE sub_exp IN (SELECT sub_exp FROM sub GROUP BY sub_exp HAVING SUM(treat) > 0 AND SUM(1 - treat) > 0)) SELECT s.*, `qw' AS q_weight FROM sub_ok s"

    * metadata (only tiny summaries cross into Stata)
    preserve
    quietly jdbc load, exec("SELECT CAST(COUNT(*) AS DOUBLE) AS n, CAST(SUM(treat) AS DOUBLE) AS nt, CAST(COUNT(DISTINCT sub_exp) AS DOUBLE) AS nk FROM `table'") clear
    local n_obs     = n[1]
    local n_treated = nt[1]
    local n_control = `n_obs' - `n_treated'
    local n_kept    = nk[1]
    restore

    local n_unident = `n_sub' - `n_kept'
    if `n_kept' == 0 {
        jdbc exec "DROP TABLE IF EXISTS `table'"
        display as error "no sub-experiment has both treated and control units (controltype = `controltype')"
        if "`controltype'" == "both" ///
            display as error "no usable control units exist at these kappas"
        else ///
            display as error "try controltype(both) or a smaller kpost()"
        exit 2000
    }
    if `n_unident' > 0 {
        display as error "warning: dropped `n_unident' unidentified sub-experiment(s) without both treated and control units"
        display as error "their event-time effects are not identified, and keeping them would assign Q-weight mass to cohorts that contribute no information"
        local n_sub = `n_kept'
    }

    preserve
    quietly jdbc load, exec("SELECT DISTINCT CAST(event_time AS DOUBLE) AS et FROM `table' ORDER BY 1") clear
    local etimes ""
    forvalues i = 1/`= _N' {
        local etimes "`etimes' `= string(et[`i'], "%12.0g")'"
    }
    local etimes : list clean etimes
    restore

    global STACKDID_DUCK_TABLE  "`table'"
    global STACKDID_DUCK_ETIMES "`etimes'"
    global STACKDID_DUCK_UNIT   "`unit'"

    display as text ""
    display as text "DuckDB-backed stacked dataset built in table " as result "`table'"
    display as text "  source:       " as result `"`parquet'"'
    display as text "  observations: " as result %14.0fc `n_obs'
    display as text "  treated:      " as result %14.0fc `n_treated'
    display as text "  control:      " as result %14.0fc `n_control'
    display as text "  sub-experiments: " as result `n_sub'
    display as text "  event time:   " as result "-`kpre' to `kpost'"
    display as text "the data in Stata memory were not touched; use stacked reg, duck"

    return scalar n_obs     = `n_obs'
    return scalar n_treated = `n_treated'
    return scalar n_control = `n_control'
    return scalar n_sub_exp = `n_sub'
    return scalar n_unidentified_sub_exp = `n_unident'
    return local  duck_table "`table'"
    return local  etimes "`etimes'"
end
