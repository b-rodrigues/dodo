*! version 0.1.0  02jul2026
*! stacked levels: Q-weighted mean outcome by event time and treatment status
*! Leaves the data in memory untouched; optionally plots the two series.
program define _stacked_levels, rclass
    version 16

    syntax anything(name=depvar id="depvar") [, WEIGHTvar(string) PLOT ///
        Title(string) name(string asis) DUCK BYGROUP * ]

    * Per-timing-group means with cohort aggregation weights
    if "`bygroup'" != "" {
        _stacked_levels_bygroup `depvar', weightvar(`weightvar') `plot' `duck' ///
            title(`title')
        return add
        exit
    }

    * DuckDB-backed stack: one grouped query
    if "`duck'" != "" {
        _stacked_levels_duck `depvar', weightvar(`weightvar')
        return add
        exit
    }

    confirm numeric variable `depvar'
    if "`weightvar'" == "" local weightvar "q_weight"

    foreach v in event_time treat `weightvar' {
        capture confirm variable `v', exact
        if _rc {
            display as error "variable `v' not found; run stacked build first"
            exit 111
        }
    }

    preserve

    quietly keep if !missing(`depvar') & !missing(`weightvar')
    collapse (mean) mean_out = `depvar' [aw = `weightvar'], by(event_time treat)

    quietly reshape wide mean_out, i(event_time) j(treat)
    capture rename mean_out1 treat_mean
    capture rename mean_out0 control_mean
    capture confirm variable treat_mean
    if _rc quietly gen double treat_mean = .
    capture confirm variable control_mean
    if _rc quietly gen double control_mean = .
    sort event_time

    display as text ""
    display as text "Q-weighted mean `depvar' by event time"
    display as text "{hline 46}"
    display as text %12s "event_time" %16s "treated" %16s "control"
    display as text "{hline 46}"
    forvalues i = 1/`= _N' {
        display as result %12.0g event_time[`i'] ///
            %16.6g treat_mean[`i'] %16.6g control_mean[`i']
    }
    display as text "{hline 46}"

    mkmat event_time treat_mean control_mean, matrix(__sdlv)
    matrix colnames __sdlv = event_time treat_mean control_mean

    if "`plot'" != "" {
        if `"`title'"' == "" local title "Q-weighted mean levels: `depvar'"
        local nameopt ""
        if `"`name'"' != "" local nameopt name(`name')
        twoway (connected treat_mean event_time, mcolor(magenta) lcolor(magenta)) ///
               (connected control_mean event_time, mcolor(navy) lcolor(navy)), ///
            xline(-0.5, lpattern(dash) lcolor(gs10)) ///
            title(`"`title'"') xtitle("Event time") ytitle("`depvar'") ///
            legend(order(1 "Treatment" 2 "Control") pos(6) rows(1)) ///
            `nameopt' `options'
    }

    restore

    return matrix levels = __sdlv
end

* ---- DuckDB-backed levels: one grouped query --------------------------------
program define _stacked_levels_duck, rclass
    version 17
    syntax anything(name=depvar id="depvar") [, WEIGHTvar(name) ]

    if "$STACKDID_DUCK_TABLE" == "" {
        display as error "no DuckDB-backed stack found; run stacked build, parquet(...) first"
        exit 301
    }
    if "`weightvar'" == "" local weightvar "q_weight"
    local table "$STACKDID_DUCK_TABLE"

    preserve
    quietly jdbc load, exec("SELECT CAST(event_time AS DOUBLE) AS event_time, CAST(SUM(CASE WHEN treat = 1 THEN `weightvar' * `depvar' END) / SUM(CASE WHEN treat = 1 THEN `weightvar' END) AS DOUBLE) AS treat_mean, CAST(SUM(CASE WHEN treat = 0 THEN `weightvar' * `depvar' END) / SUM(CASE WHEN treat = 0 THEN `weightvar' END) AS DOUBLE) AS control_mean FROM `table' WHERE `depvar' IS NOT NULL AND `weightvar' IS NOT NULL GROUP BY event_time ORDER BY event_time") clear

    display as text ""
    display as text "Q-weighted mean `depvar' by event time (DuckDB)"
    display as text "{hline 46}"
    display as text %12s "event_time" %16s "treated" %16s "control"
    display as text "{hline 46}"
    forvalues i = 1/`= _N' {
        display as result %12.0g event_time[`i'] ///
            %16.6g treat_mean[`i'] %16.6g control_mean[`i']
    }
    display as text "{hline 46}"

    mkmat event_time treat_mean control_mean, matrix(__sdlv)
    matrix colnames __sdlv = event_time treat_mean control_mean
    restore

    return matrix levels = __sdlv
end

* ---- per-timing-group levels ---------------------------------------------------
program define _stacked_levels_bygroup, rclass
    version 16
    syntax anything(name=depvar id="depvar") [, WEIGHTvar(string) PLOT DUCK ///
        Title(string)]
    if "`weightvar'" == "" local weightvar "q_weight"

    preserve
    if "`duck'" != "" {
        quietly jdbc load, exec("SELECT CAST(sub_exp AS DOUBLE) AS sub_exp, CAST(event_time AS DOUBLE) AS event_time, CAST(SUM(CASE WHEN treat = 1 THEN `weightvar' * `depvar' END) / SUM(CASE WHEN treat = 1 THEN `weightvar' END) AS DOUBLE) AS treat_mean, CAST(SUM(CASE WHEN treat = 0 THEN `weightvar' * `depvar' END) / SUM(CASE WHEN treat = 0 THEN `weightvar' END) AS DOUBLE) AS control_mean FROM $STACKDID_DUCK_TABLE WHERE `depvar' IS NOT NULL AND `weightvar' IS NOT NULL GROUP BY sub_exp, event_time ORDER BY sub_exp, event_time") clear
        tempfile lv
        quietly save `lv'
        quietly jdbc load, exec("SELECT CAST(sub_exp AS DOUBLE) AS sub_exp, CAST(SUM(q_weight) AS DOUBLE) AS gw FROM $STACKDID_DUCK_TABLE WHERE treat = 1 GROUP BY sub_exp") clear
        quietly summarize gw
        quietly replace gw = gw / r(sum)
        quietly merge 1:m sub_exp using `lv', nogenerate
    }
    else {
        * cohort weights into a matrix first (the reshape below drops
        * non-key variables, and we are already inside a preserve)
        tempvar tw
        tempname GWm
        quietly gen double `tw' = q_weight * (treat == 1)
        quietly summarize `tw'
        local wtot = r(sum)
        quietly levelsof sub_exp, local(__subs)
        foreach g of local __subs {
            quietly summarize `tw' if sub_exp == `g'
            matrix `GWm' = nullmat(`GWm') \ (`g', r(sum) / `wtot')
        }
        quietly keep if !missing(`depvar') & !missing(`weightvar')
        collapse (mean) mean_out = `depvar' [aw = `weightvar'], ///
            by(sub_exp event_time treat)
        quietly reshape wide mean_out, i(sub_exp event_time) j(treat)
        quietly gen double gw = .
        forvalues r = 1/`= rowsof(`GWm')' {
            quietly replace gw = `GWm'[`r', 2] if sub_exp == `GWm'[`r', 1]
        }
        capture rename mean_out1 treat_mean
        capture rename mean_out0 control_mean
        capture confirm variable treat_mean
        if _rc quietly gen double treat_mean = .
        capture confirm variable control_mean
        if _rc quietly gen double control_mean = .
    }
    sort sub_exp event_time

    display as text ""
    display as text "Q-weighted mean `depvar' by event time and timing group"
    display as text "{hline 64}"
    display as text %10s "sub_exp" %8s "weight" %12s "event_time" ///
        %14s "treated" %14s "control"
    display as text "{hline 64}"
    forvalues i = 1/`= _N' {
        display as result %10.0g sub_exp[`i'] %8.3f gw[`i'] ///
            %12.0g event_time[`i'] %14.6g treat_mean[`i'] ///
            %14.6g control_mean[`i']
    }
    display as text "{hline 64}"

    mkmat sub_exp gw event_time treat_mean control_mean, matrix(__sdlvg)
    matrix colnames __sdlvg = sub_exp weight event_time treat_mean control_mean

    if "`plot'" != "" {
        if `"`title'"' == "" local title "Q-weighted mean `depvar' by timing group"
        quietly gen str20 panel = "Cohort " + string(sub_exp) + ///
            " (w=" + string(round(gw, .01)) + ")"
        twoway (connected treat_mean event_time, mcolor(magenta) lcolor(magenta)) ///
               (connected control_mean event_time, mcolor(navy) lcolor(navy)), ///
            by(panel, title(`"`title'"') note("")) ///
            xline(-0.5, lpattern(dash) lcolor(gs10)) ///
            xtitle("Event time") ytitle("`depvar'") ///
            legend(order(1 "Treatment" 2 "Control") pos(6) rows(1))
    }
    restore

    return matrix levels_bygroup = __sdlvg, copy
end
