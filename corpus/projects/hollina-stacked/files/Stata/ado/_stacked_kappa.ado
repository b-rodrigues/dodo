*! version 0.2.0  06jul2026
*! stacked kappa: sample-size trade-offs across kappa choices
*! With screen: adds the design divergence D = sum_a |w_a^S - w_a^T| between
*! precision weights and target (treated-share) weights, computed from the
*! design alone under the requested weight-type masses and balancing.
*! Leaves the data in memory untouched.
program define _stacked_kappa, rclass
    version 16

    syntax , Time(string) Unit(string) Adopt(string) ///
        [ KPRE(numlist integer >=0 sort) KPOST(numlist integer >=0 sort) ///
          CONTROLtype(string) NYThorizon(integer -1) PARQUET(string) ///
          SCREEN WEIGHTtype(string) POPvar(string) WEIGHTvar(string) ///
          BALance(string) ]

    if "`kpre'"  == "" local kpre  "0 1 2 3 4 5"
    if "`kpost'" == "" local kpost "0 1 2 3 4 5"

    if "`controltype'" == "" local controltype "both"
    if "`controltype'" == "never"  local controltype "never_treated"
    if "`controltype'" == "notyet" local controltype "not_yet_treated"
    if !inlist("`controltype'", "both", "never_treated", "not_yet_treated") {
        display as error "controltype() must be both, never_treated, or not_yet_treated"
        exit 198
    }

    * ---- design-screen options ---------------------------------------------------
    if "`weighttype'" == "" local weighttype "unit_weights"
    if "`balance'" == ""    local balance "as_is"
    if "`screen'" != "" {
        if !inlist("`weighttype'", "unit_weights", "population_between", ///
                   "pop_constant", "pop_total_periods", "pop_period_specific", ///
                   "sample_share") {
            display as error "weighttype() must be unit_weights, population_between, pop_constant, pop_total_periods, pop_period_specific, or sample_share"
            exit 198
        }
        if !inlist("`balance'", "as_is", "complete_window") {
            display as error "balance() must be as_is or complete_window"
            exit 198
        }
        local poptypes "population_between pop_constant pop_total_periods pop_period_specific"
        if `: list weighttype in poptypes' & "`popvar'" == "" {
            display as error "weighttype(`weighttype') requires popvar()"
            exit 198
        }
        if "`weightvar'" != "" & "`weighttype'" != "unit_weights" {
            display as error "weightvar() can only be combined with weighttype(unit_weights)"
            exit 198
        }
    }

    * DuckDB (parquet) path: counting happens inside DuckDB
    if `"`parquet'"' != "" {
        _stacked_kappa_duck, time(`time') unit(`unit') adopt(`adopt') ///
            kpre(`kpre') kpost(`kpost') controltype(`controltype')     ///
            nythorizon(`nythorizon') parquet(`"`parquet'"') `screen'   ///
            weighttype(`weighttype') popvar(`popvar')                  ///
            weightvar(`weightvar') balance(`balance')
        return add
        exit
    }
    confirm numeric variable `time' `adopt'
    confirm variable `unit'
    if "`screen'" != "" {
        if "`popvar'" != ""    confirm numeric variable `popvar'
        if "`weightvar'" != "" confirm numeric variable `weightvar'
    }

    quietly summarize `time', meanonly
    local tmin = r(min)
    local tmax = r(max)

    quietly levelsof `adopt', local(adoptions)
    if "`adoptions'" == "" {
        display as error "no treatment adoption times found in data"
        exit 2000
    }

    tempname T S CW
    local nrows = 0
    local has_cw = 0

    foreach kp of local kpre {
        foreach kq of local kpost {

            local feasible ""
            foreach a of local adoptions {
                if (`a' - `kp' >= `tmin') & (`a' + `kq' <= `tmax') {
                    local feasible "`feasible' `a'"
                }
            }
            local feasible : list clean feasible
            local nsub : word count `feasible'
            local n_e = `kp' + `kq' + 1

            if `nsub' == 0 {
                matrix `T' = nullmat(`T') \ ///
                    (`kp', `kq', 0, 0, `n_e', 0, 0, 0, 0, 0, 0, 0)
                if "`screen'" != "" {
                    matrix `S' = nullmat(`S') \ (., 0, 0, ., ., .)
                }
                local ++nrows
                local adopt_`nrows' ""
                continue
            }

            * accumulate per-event-time counts across cohorts, and n_obs
            forvalues i = 1/`n_e' {
                local tcnt`i' = 0
                local ccnt`i' = 0
            }
            local n_obs = 0
            local cidx = 0
            local identified ""
            local n_unident = 0

            foreach focal of local feasible {
                * control predicate for this focal time
                if "`controltype'" == "never_treated" {
                    local ctrl "missing(`adopt')"
                }
                else {
                    local nyt "(!missing(`adopt') & `adopt' > `focal' + `kq'"
                    if `nythorizon' != -1 {
                        local nyt "`nyt' & `adopt' <= `focal' + `kq' + `nythorizon'"
                    }
                    local nyt "`nyt')"
                    if "`controltype'" == "not_yet_treated" local ctrl "`nyt'"
                    else local ctrl "(missing(`adopt') | `nyt')"
                }

                * skip unidentified sub-experiments (no treated or no control
                * rows in the window), mirroring stacked build and the R
                * package, which drop them before computing Q-weights
                quietly count if `time' >= `focal' - `kp' & `time' <= `focal' + `kq' ///
                    & `adopt' == `focal' & !missing(`adopt')
                local n_tr = r(N)
                quietly count if `time' >= `focal' - `kp' & `time' <= `focal' + `kq' ///
                    & `ctrl'
                local n_cr = r(N)
                if `n_tr' == 0 | `n_cr' == 0 {
                    local ++n_unident
                    continue
                }
                local identified "`identified' `focal'"

                * n_obs: any row in the window for treated/control units
                * (treated and control predicates are mutually exclusive)
                local n_obs = `n_obs' + `n_tr' + `n_cr'

                * per-event-time exact counts
                forvalues i = 1/`n_e' {
                    local e = `i' - `kp' - 1
                    quietly count if `time' == `focal' + `e' ///
                        & `adopt' == `focal' & !missing(`adopt')
                    local tcnt`i' = `tcnt`i'' + r(N)
                    quietly count if `time' == `focal' + `e' & `ctrl'
                    local ccnt`i' = `ccnt`i'' + r(N)
                }

                * design-screen masses for this cohort
                if "`screen'" != "" {
                    local ++cidx
                    _stacked_kappa_mass, time(`time') unit(`unit') adopt(`adopt') ///
                        focal(`focal') kp(`kp') kq(`kq') ne(`n_e') ctrl(`ctrl')    ///
                        weighttype(`weighttype') popvar(`popvar')                  ///
                        weightvar(`weightvar') balance(`balance')
                    local mD_`cidx' = r(m_treated)
                    local mC_`cidx' = r(m_control)
                    local fo_`cidx' = `focal'
                }
            }

            * identified cohorts only from here on
            local feasible : list clean identified
            local nsub : word count `feasible'

            * totals, means, sds over the event-time grid (zeros included)
            local tt = 0
            local cc = 0
            local tss = 0
            local css = 0
            forvalues i = 1/`n_e' {
                local tt  = `tt'  + `tcnt`i''
                local cc  = `cc'  + `ccnt`i''
                local tss = `tss' + `tcnt`i''^2
                local css = `css' + `ccnt`i''^2
            }
            local avg_t = `tt' / `n_e'
            local avg_c = `cc' / `n_e'
            if `n_e' > 1 {
                local sd_t = sqrt((`tss' - `n_e' * `avg_t'^2) / (`n_e' - 1))
                local sd_c = sqrt((`css' - `n_e' * `avg_c'^2) / (`n_e' - 1))
            }
            else {
                local sd_t = 0
                local sd_c = 0
            }

            matrix `T' = nullmat(`T') \ ///
                (`kp', `kq', `nsub', `n_unident', `n_e', `n_obs', `tt', `cc', ///
                 round(`avg_t', .01), round(`avg_c', .01), ///
                 round(`sd_t', .01), round(`sd_c', .01))
            local ++nrows
            local adopt_`nrows' "`feasible'"

            * ---- assemble D for this cell -----------------------------------------
            if "`screen'" != "" {
                local TD = 0
                local SS = 0
                local nvalid = 0
                * unidentified cohorts never reach the mass screen, but they
                * are still feasible cohorts excluded from D
                local ndrop = `n_unident'
                forvalues c = 1/`nsub' {
                    if `mD_`c'' > 0 & `mC_`c'' > 0 {
                        local ++nvalid
                        local TD = `TD' + `mD_`c''
                        local SS = `SS' + `mD_`c'' * `mC_`c'' / (`mD_`c'' + `mC_`c'')
                    }
                    else local ++ndrop
                }
                local D = .
                local mincm = .
                local maxts = .
                local topgap = .
                if `nvalid' >= 1 {
                    local D = 0
                    local maxgap = -1
                    forvalues c = 1/`nsub' {
                        if `mD_`c'' > 0 & `mC_`c'' > 0 {
                            local wT = `mD_`c'' / `TD'
                            local wS = (`mD_`c'' * `mC_`c'' / (`mD_`c'' + `mC_`c'')) / `SS'
                            local gap = abs(`wS' - `wT')
                            local D = `D' + `gap'
                            if missing(`mincm') | `mC_`c'' < `mincm' local mincm = `mC_`c''
                            if missing(`maxts') | `wT' > `maxts'     local maxts = `wT'
                            if `gap' > `maxgap' {
                                local maxgap = `gap'
                                local topgap = `fo_`c''
                            }
                            matrix `CW' = nullmat(`CW') \ ///
                                (`kp', `kq', `fo_`c'', `mD_`c'', `mC_`c'', `wT', `wS')
                            local has_cw = 1
                        }
                        else {
                            matrix `CW' = nullmat(`CW') \ ///
                                (`kp', `kq', `fo_`c'', `mD_`c'', `mC_`c'', ., .)
                            local has_cw = 1
                        }
                    }
                    if `nvalid' < 2 {
                        local D = .
                        local topgap = .
                    }
                }
                matrix `S' = nullmat(`S') \ ///
                    (`D', `nvalid', `ndrop', `mincm', `maxts', `topgap')
            }
        }
    }

    matrix colnames `T' = kappa_pre kappa_post n_sub_exp n_unidentified_sub_exp ///
        n_event_times n_obs treated control avg_treated avg_control ///
        sd_treated sd_control
    if "`screen'" != "" {
        matrix colnames `S' = D n_valid_sub_exp n_dropped_sub_exp ///
            min_control_mass max_treated_share top_gap_cohort
        matrix `T' = `T', `S'
    }

    * ---- display ---------------------------------------------------------------
    display as text ""
    display as text "Kappa trade-offs (controltype: `controltype')"
    if "`screen'" != "" {
        display as text "Design screen: weighttype(`weighttype') balance(`balance')"
    }
    local hl = cond("`screen'" != "", 118, 100)
    display as text "{hline `hl'}"
    display as text %6s "kpre" %7s "kpost" %7s "n_sub" %8s "n_unid" %9s "n_etime" ///
        %9s "n_obs" %9s "treated" %9s "control" %9s "avg_trt" ///
        %9s "avg_ctl" %8s "sd_trt" %8s "sd_ctl" _continue
    if "`screen'" != "" display as text %8s "D" %6s "valid" _continue
    display as text ""
    display as text "{hline `hl'}"
    forvalues r = 1/`nrows' {
        display as result %6.0f `T'[`r',1] %7.0f `T'[`r',2] %7.0f `T'[`r',3] ///
            %8.0f `T'[`r',4] ///
            %9.0f `T'[`r',5] %9.0f `T'[`r',6] %9.0f `T'[`r',7] %9.0f `T'[`r',8] ///
            %9.2f `T'[`r',9] %9.2f `T'[`r',10] %8.2f `T'[`r',11] %8.2f `T'[`r',12] _continue
        if "`screen'" != "" display as result %8.3f `T'[`r',13] %6.0f `T'[`r',14] _continue
        display ""
    }
    display as text "{hline `hl'}"

    return matrix table = `T'
    if "`screen'" != "" & `has_cw' {
        matrix colnames `CW' = kappa_pre kappa_post focal m_treated ///
            m_control w_target w_precision
        return matrix cohort_weights = `CW'
    }
    forvalues r = 1/`nrows' {
        return local adoption_times_`r' "`adopt_`r''"
    }
end

* ---- per-cohort treated/control masses for the design screen -----------------
* Masses follow the weight type: unit counts (unit_weights), survey-weight sums
* (weightvar), unit-constant population (pop_constant/population_between),
* window person-period population sums (pop_total_periods/pop_period_specific),
* or observation counts (sample_share). balance(complete_window) restricts to
* units observed at all kp+kq+1 event times.
program define _stacked_kappa_mass, rclass
    version 16
    syntax , Time(string) Unit(string) Adopt(string) Focal(real) ///
        KP(integer) KQ(integer) NE(integer) CTRL(string)         ///
        WEIGHTtype(string) BALance(string) [ POPvar(string) WEIGHTvar(string) ]

    tempvar inw full
    quietly gen byte `inw' = `time' >= `focal' - `kp' & `time' <= `focal' + `kq' ///
        & ((`adopt' == `focal' & !missing(`adopt')) | `ctrl')

    if "`balance'" == "complete_window" {
        tempvar ttag ntimes
        quietly egen byte `ttag' = tag(`unit' `time') if `inw' == 1
        quietly egen `ntimes' = total(cond(`ttag' == 1, 1, 0)), by(`unit')
        quietly gen byte `full' = `inw' == 1 & `ntimes' == `ne'
    }
    else {
        quietly gen byte `full' = `inw' == 1
    }

    local treated "(`adopt' == `focal' & !missing(`adopt'))"

    if inlist("`weighttype'", "unit_weights", "pop_constant", "population_between") ///
        & "`weightvar'" == "" {
        * unit-level masses: one contribution per distinct unit in the window
        tempvar utag
        quietly egen byte `utag' = tag(`unit') if `full' == 1
        if "`weighttype'" == "unit_weights" {
            quietly count if `utag' == 1 & `treated'
            return scalar m_treated = r(N)
            quietly count if `utag' == 1 & !`treated'
            return scalar m_control = r(N)
        }
        else {
            quietly summarize `popvar' if `utag' == 1 & `treated', meanonly
            return scalar m_treated = cond(r(N) > 0, r(sum), 0)
            quietly summarize `popvar' if `utag' == 1 & !`treated', meanonly
            return scalar m_control = cond(r(N) > 0, r(sum), 0)
        }
    }
    else {
        * row-level masses summed over the window
        if "`weightvar'" != ""                        local mv "`weightvar'"
        else if "`weighttype'" == "sample_share"      local mv ""
        else                                          local mv "`popvar'"
        if "`mv'" == "" {
            quietly count if `full' == 1 & `treated'
            return scalar m_treated = r(N)
            quietly count if `full' == 1 & !`treated'
            return scalar m_control = r(N)
        }
        else {
            quietly summarize `mv' if `full' == 1 & `treated', meanonly
            return scalar m_treated = cond(r(N) > 0, r(sum), 0)
            quietly summarize `mv' if `full' == 1 & !`treated', meanonly
            return scalar m_control = cond(r(N) > 0, r(sum), 0)
        }
    }
end

* ---- DuckDB (parquet) kappa: grouped queries instead of nested loops ---------
program define _stacked_kappa_duck, rclass
    version 17
    syntax , Time(name) Unit(name) Adopt(name) KPRE(numlist) KPOST(numlist) ///
        PARQUET(string) [ CONTROLtype(string) NYThorizon(integer -1)        ///
        SCREEN WEIGHTtype(string) POPvar(string) WEIGHTvar(string)          ///
        BALance(string) ]

    _stacked_duckutil ensureconnect
    _stacked_duckutil checks, parquet(`"`parquet'"') time(`time') unit(`unit') adopt(`adopt')
    _stacked_duckutil basesql, parquet(`"`parquet'"') time(`time') adopt(`adopt')
    local base "`r(base)'"

    * kappa grid as a VALUES list (small)
    local vals ""
    foreach kp of local kpre {
        foreach kq of local kpost {
            local vals "`vals', (`kp', `kq')"
        }
    }
    local vals = substr("`vals'", 3, .)

    jdbc exec "CREATE OR REPLACE TABLE sd_kt_grid AS SELECT * FROM (VALUES `vals') t(kp, kq)"
    jdbc exec "CREATE OR REPLACE TABLE sd_kt_cohorts AS SELECT g.kp, g.kq, f.focal FROM sd_kt_grid g CROSS JOIN (SELECT DISTINCT `adopt' AS focal FROM (`base') WHERE `adopt' IS NOT NULL) f, (SELECT MIN(`time') AS tmin, MAX(`time') AS tmax FROM (`base')) b WHERE f.focal - g.kp >= b.tmin AND f.focal + g.kq <= b.tmax"

    _stacked_duckutil ctrlpred, controltype(`controltype') a("b.a") ///
        focal("et.focal") kq("et.kq") nythorizon(`nythorizon')
    local ctrl_et "`r(pred)'"
    _stacked_duckutil ctrlpred, controltype(`controltype') a("b.a") ///
        focal("c.focal") kq("c.kq") nythorizon(`nythorizon')
    local ctrl_co "`r(pred)'"

    * keep identified cohorts only (both treated and control rows in the
    * window), mirroring the in-memory path and the R package; the flag table
    * also supplies the per-(kp,kq) unidentified counts
    jdbc exec "CREATE OR REPLACE TABLE sd_kt_idflag AS SELECT c.kp, c.kq, c.focal, CASE WHEN COALESCE(SUM(CASE WHEN b.a = c.focal THEN 1 ELSE 0 END), 0) > 0 AND COALESCE(SUM(CASE WHEN `ctrl_co' THEN 1 ELSE 0 END), 0) > 0 THEN 1 ELSE 0 END AS identified FROM sd_kt_cohorts c LEFT JOIN (SELECT `time' AS t, `adopt' AS a FROM (`base')) b ON b.t BETWEEN c.focal - c.kp AND c.focal + c.kq GROUP BY 1, 2, 3"
    jdbc exec "CREATE OR REPLACE TABLE sd_kt_cohorts AS SELECT kp, kq, focal FROM sd_kt_idflag WHERE identified = 1"
    jdbc exec "CREATE OR REPLACE TABLE sd_kt_etimes AS SELECT kp, kq, focal, unnest(range(CAST(-kp AS BIGINT), CAST(kq + 1 AS BIGINT))) AS e FROM sd_kt_cohorts"

    preserve

    * per-(kp,kq) unidentified-cohort counts
    quietly jdbc load, exec("SELECT kp, kq, CAST(SUM(1 - identified) AS DOUBLE) AS n_unident FROM sd_kt_idflag GROUP BY kp, kq") clear
    tempfile unid
    quietly save `unid'

    * per-(kappa, event-time) exact-time counts, summed over cohorts;
    * LEFT JOIN keeps empty event times as zeros (they enter avg/sd)
    quietly jdbc load, exec("WITH base AS (SELECT `time' AS t, `adopt' AS a FROM (`base')) SELECT et.kp, et.kq, CAST(et.e AS DOUBLE) AS e, CAST(COALESCE(SUM(CASE WHEN b.a = et.focal THEN 1 ELSE 0 END), 0) AS DOUBLE) AS n_treat, CAST(COALESCE(SUM(CASE WHEN `ctrl_et' THEN 1 ELSE 0 END), 0) AS DOUBLE) AS n_ctrl FROM sd_kt_etimes et LEFT JOIN base b ON b.t = et.focal + et.e GROUP BY et.kp, et.kq, et.e") clear
    tempfile perp
    quietly save `perp'

    * n_obs uses the range filter (any time value inside the window counts)
    quietly jdbc load, exec("WITH base AS (SELECT `time' AS t, `adopt' AS a FROM (`base')) SELECT c.kp, c.kq, CAST(COUNT(b.t) AS DOUBLE) AS n_obs FROM sd_kt_cohorts c LEFT JOIN base b ON b.t BETWEEN c.focal - c.kp AND c.focal + c.kq AND (b.a = c.focal OR `ctrl_co') GROUP BY c.kp, c.kq") clear
    tempfile nobs
    quietly save `nobs'

    * cohorts (numeric only: jdbc load cannot read VARCHAR results);
    * adoption-time strings are assembled in Stata below
    quietly jdbc load, exec("SELECT kp, kq, CAST(focal AS DOUBLE) AS focal FROM sd_kt_cohorts ORDER BY kp, kq, focal") clear
    tempfile cohraw
    quietly save `cohraw'
    quietly {
        gen times = string(focal, "%12.0g")
        bysort kp kq (focal): replace times = times[_n-1] + " " + times if _n > 1
        by kp kq: keep if _n == _N
        gen double n_sub = .
        tempfile coh
        save `coh'
        use `cohraw', clear
        collapse (count) n_sub2 = focal, by(kp kq)
        merge 1:1 kp kq using `coh', nogenerate
        replace n_sub = n_sub2
        drop n_sub2 focal
        save `coh', replace
    }

    * ---- design-screen masses: one extra grouped aggregation ---------------------
    if "`screen'" != "" {
        local bcols "`time' AS t, `adopt' AS a, `unit' AS u"
        if "`popvar'" != ""    local bcols "`bcols', `popvar' AS p"
        if "`weightvar'" != "" local bcols "`bcols', `weightvar' AS w"

        if "`weighttype'" == "unit_weights" & "`weightvar'" == "" local mass "1.0"
        else if "`weightvar'" != ""                               local mass "SUM(CAST(b.w AS DOUBLE))"
        else if inlist("`weighttype'", "pop_constant", "population_between") ///
                                                                  local mass "MAX(CAST(b.p AS DOUBLE))"
        else if "`weighttype'" == "sample_share"                  local mass "CAST(COUNT(*) AS DOUBLE)"
        else                                                      local mass "SUM(CAST(b.p AS DOUBLE))"

        local balw ""
        if "`balance'" == "complete_window" local balw "WHERE n_times = kp + kq + 1"

        quietly jdbc load, exec("WITH base AS (SELECT `bcols' FROM (`base')), per_unit AS (SELECT c.kp, c.kq, c.focal, b.u, MAX(CASE WHEN b.a = c.focal THEN 1 ELSE 0 END) AS is_treat, COUNT(DISTINCT b.t) AS n_times, `mass' AS mass FROM sd_kt_cohorts c JOIN base b ON b.t BETWEEN c.focal - c.kp AND c.focal + c.kq AND (b.a = c.focal OR `ctrl_co') GROUP BY 1, 2, 3, 4) SELECT kp, kq, CAST(focal AS DOUBLE) AS focal, SUM(CASE WHEN is_treat = 1 THEN mass ELSE 0 END) AS m_treated, SUM(CASE WHEN is_treat = 0 THEN mass ELSE 0 END) AS m_control FROM per_unit `balw' GROUP BY 1, 2, 3") clear
        quietly {
            * cohorts absent from the join carry zero mass (dropped cohorts)
            merge 1:1 kp kq focal using `cohraw', nogenerate
            replace m_treated = 0 if missing(m_treated)
            replace m_control = 0 if missing(m_control)
            sort kp kq focal
            gen byte valid = m_treated > 0 & m_control > 0
            gen double s_raw = m_treated * m_control / (m_treated + m_control) if valid
            bysort kp kq: egen double TD = total(cond(valid, m_treated, 0))
            bysort kp kq: egen double SS = total(cond(valid, s_raw, 0))
            gen double w_target = m_treated / TD if valid
            gen double w_precision = s_raw / SS if valid
            gen double gap = abs(w_precision - w_target) if valid
        }
        tempname CW
        mkmat kp kq focal m_treated m_control w_target w_precision, matrix(`CW')
        matrix colnames `CW' = kappa_pre kappa_post focal m_treated ///
            m_control w_target w_precision
        quietly {
            bysort kp kq: egen double Dsum = total(gap)
            bysort kp kq: egen double nvalid = total(valid)
            bysort kp kq: egen double ndrop = total(1 - valid)
            bysort kp kq: egen double mincm = min(cond(valid, m_control, .))
            bysort kp kq: egen double maxts = max(w_target)
            bysort kp kq: egen double maxgap = max(gap)
            gen double topgap0 = focal if valid & abs(gap - maxgap) < 1e-12
            bysort kp kq: egen double topgap = min(topgap0)
            replace Dsum = . if nvalid < 2
            replace topgap = . if nvalid < 2
            by kp kq: keep if _n == 1
            keep kp kq Dsum nvalid ndrop mincm maxts topgap
            tempfile scr
            save `scr'
        }
    }

    * assemble per-(kp,kq) rows (tiny data from here on)
    use `perp', clear
    collapse (sum) tt = n_treat cc = n_ctrl ///
             (mean) avg_t = n_treat avg_c = n_ctrl ///
             (sd) sd_t = n_treat sd_c = n_ctrl ///
             (count) n_e = n_treat, by(kp kq)
    quietly replace sd_t = 0 if missing(sd_t)
    quietly replace sd_c = 0 if missing(sd_c)
    quietly merge 1:1 kp kq using `nobs', nogenerate
    quietly merge 1:1 kp kq using `coh',  nogenerate
    quietly merge 1:1 kp kq using `unid', nogenerate
    if "`screen'" != "" {
        quietly merge 1:1 kp kq using `scr', nogenerate
    }

    * add infeasible combos as zero rows
    quietly {
        tempfile have
        save `have'
        clear
        set obs 0
        gen double kp = .
        gen double kq = .
        foreach a of local kpre {
            foreach b of local kpost {
                set obs `= _N + 1'
                replace kp = `a' in `= _N'
                replace kq = `b' in `= _N'
            }
        }
        merge 1:1 kp kq using `have', nogenerate
        foreach v in tt cc avg_t avg_c sd_t sd_c n_obs n_sub n_unident {
            replace `v' = 0 if missing(`v')
        }
        replace n_e = kp + kq + 1 if missing(n_e)
        replace times = "" if missing(times)
        if "`screen'" != "" {
            replace nvalid = 0 if missing(nvalid)
            replace ndrop = 0 if missing(ndrop)
            * unidentified cohorts never reach the mass screen, but they are
            * still feasible cohorts excluded from D
            replace ndrop = ndrop + n_unident
        }
    }
    sort kp kq

    tempname T
    local nrows = _N
    forvalues r = 1/`nrows' {
        if "`screen'" != "" {
            matrix `T' = nullmat(`T') \ ///
                (kp[`r'], kq[`r'], n_sub[`r'], n_unident[`r'], n_e[`r'], n_obs[`r'], ///
                 tt[`r'], cc[`r'], round(avg_t[`r'], .01), round(avg_c[`r'], .01), ///
                 round(sd_t[`r'], .01), round(sd_c[`r'], .01), ///
                 Dsum[`r'], nvalid[`r'], ndrop[`r'], mincm[`r'], ///
                 maxts[`r'], topgap[`r'])
        }
        else {
            matrix `T' = nullmat(`T') \ ///
                (kp[`r'], kq[`r'], n_sub[`r'], n_unident[`r'], n_e[`r'], n_obs[`r'], ///
                 tt[`r'], cc[`r'], round(avg_t[`r'], .01), round(avg_c[`r'], .01), ///
                 round(sd_t[`r'], .01), round(sd_c[`r'], .01))
        }
        local adopt_`r' = times[`r']
    }
    if "`screen'" != "" {
        matrix colnames `T' = kappa_pre kappa_post n_sub_exp ///
            n_unidentified_sub_exp n_event_times ///
            n_obs treated control avg_treated avg_control sd_treated sd_control ///
            D n_valid_sub_exp n_dropped_sub_exp min_control_mass ///
            max_treated_share top_gap_cohort
    }
    else {
        matrix colnames `T' = kappa_pre kappa_post n_sub_exp ///
            n_unidentified_sub_exp n_event_times ///
            n_obs treated control avg_treated avg_control sd_treated sd_control
    }

    restore

    display as text ""
    display as text "Kappa trade-offs from parquet via DuckDB (controltype: `controltype')"
    if "`screen'" != "" {
        display as text "Design screen: weighttype(`weighttype') balance(`balance')"
    }
    local hl = cond("`screen'" != "", 118, 100)
    display as text "{hline `hl'}"
    display as text %6s "kpre" %7s "kpost" %7s "n_sub" %8s "n_unid" %9s "n_etime" ///
        %9s "n_obs" %9s "treated" %9s "control" %9s "avg_trt" ///
        %9s "avg_ctl" %8s "sd_trt" %8s "sd_ctl" _continue
    if "`screen'" != "" display as text %8s "D" %6s "valid" _continue
    display as text ""
    display as text "{hline `hl'}"
    forvalues r = 1/`nrows' {
        display as result %6.0f `T'[`r',1] %7.0f `T'[`r',2] %7.0f `T'[`r',3] ///
            %8.0f `T'[`r',4] ///
            %9.0f `T'[`r',5] %9.0f `T'[`r',6] %9.0f `T'[`r',7] %9.0f `T'[`r',8] ///
            %9.2f `T'[`r',9] %9.2f `T'[`r',10] %8.2f `T'[`r',11] %8.2f `T'[`r',12] _continue
        if "`screen'" != "" display as result %8.3f `T'[`r',13] %6.0f `T'[`r',14] _continue
        display ""
    }
    display as text "{hline `hl'}"

    return matrix table = `T'
    if "`screen'" != "" {
        return matrix cohort_weights = `CW'
    }
    forvalues r = 1/`nrows' {
        return local adoption_times_`r' "`adopt_`r''"
    }
end
