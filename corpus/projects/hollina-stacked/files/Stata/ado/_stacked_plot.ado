*! version 0.2.0  10jul2026
*! stacked plot: event-study plot from the last stacked reg
*! Reads coefficients/vcov from e(), so run stacked reg first.
*! House style: highlight "230 65 115" for the estimates, black marker
*! outlines, dashed treatment line, long-dash ATT reference line. Requests
*! the Roboto font for the session when available (a missing face falls back
*! to the system default); set global STACKDID_FONT to another face, or to
*! "off" to leave the session font setting untouched.
program define _stacked_plot, rclass
    version 16

    syntax [, Title(string) XTITLE(string) YTITLE(string) Level(cilevel) ///
        NOATT name(string asis) BYGROUP COMBINE(string) * ]

    * ---- font: ask for Roboto, never require it ------------------------------
    if `"$STACKDID_FONT"' != "off" {
        local face "Roboto"
        if `"$STACKDID_FONT"' != "" local face `"$STACKDID_FONT"'
        capture quietly graph set window fontface "`face'"
    }

    * Per-timing-group displays from the last stacked reg, bygroup
    if "`bygroup'" != "" {
        _stacked_plot_bygroup, title(`title') xtitle(`xtitle') ///
            ytitle(`ytitle') level(`level') combine(`combine') ///
            name(`name') `options'
        exit
    }

    if "`e(stacked_model)'" == "att" {
        display as error "the last stacked reg used model(att), which has no event-study coefficients to plot;"
        display as error "re-run stacked reg with model(eventstudy) (the default)"
        exit 301
    }
    if "`e(stacked_ref)'" == "" {
        display as error "no stacked reg results found; run stacked reg first"
        exit 301
    }
    local ref = `e(stacked_ref)'
    local etimes "`e(stacked_etimes)'"

    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local z = invnormal(1 - (100 - `level') / 200)

    * collect event-time interaction estimates, adding the zero reference row
    preserve
    quietly clear
    local n_et : word count `etimes'
    quietly set obs `n_et'
    quietly gen double et  = .
    quietly gen double est = .
    quietly gen double se  = .

    local i = 0
    foreach e of local etimes {
        local ++i
        quietly replace et = `e' in `i'
        if `e' == `ref' {
            quietly replace est = 0 in `i'
            continue
        }
        if `e' < 0 local sfx "m`=abs(`e')'"
        else       local sfx "`e'"
        local col = colnumb(`b', "_sdtet_`sfx'")
        if `col' == . {
            display as error "coefficient _sdtet_`sfx' not found in e(b)"
            exit 111
        }
        quietly replace est = `b'[1, `col'] in `i'
        quietly replace se  = sqrt(`V'[`col', `col']) in `i'
    }

    quietly gen double lb = est - `z' * se
    quietly gen double ub = est + `z' * se
    sort et

    if `"`title'"'  == "" local title "Stacked DiD event study"
    if `"`xtitle'"' == "" local xtitle "Event time"
    if `"`ytitle'"' == "" local ytitle "Estimate"

    local attnote ""
    local attline ""
    if "`noatt'" == "" & e(stacked_att) < . {
        local attnote note("Avg post ATT = `: display %9.4g e(stacked_att)' (se `: display %9.4g e(stacked_att_se)')")
        local attline yline(`= e(stacked_att)', lpattern(longdash) lcolor("230 65 115"))
    }
    local nameopt ""
    if `"`name'"' != "" local nameopt name(`name')

    twoway (rspike ub lb et, lcolor("230 65 115")) ///
           (scatter est et if !missing(se), msymbol(O) ///
                mfcolor("230 65 115") mlcolor(black) mlwidth(thin)) ///
           (scatter est et if missing(se), msymbol(Oh) mlcolor(black)), ///
        yline(0, lpattern(solid) lcolor(gs11)) `attline' ///
        xline(`= `ref' + 0.5', lpattern(dash) lcolor(black)) ///
        title(`"`title'"') xtitle(`"`xtitle'"') ytitle(`"`ytitle'"') ///
        legend(off) `attnote' `nameopt' `options'

    restore
end

* ---- per-timing-group plots -----------------------------------------------------
program define _stacked_plot_bygroup
    version 16
    syntax [, Title(string) XTITLE(string) YTITLE(string) Level(cilevel) ///
        COMBINE(string) name(string asis) * ]

    capture confirm matrix STACKDID_BG_ATT
    if _rc {
        display as error "no by-group results found; run stacked reg, bygroup first"
        exit 301
    }
    if "`combine'" == "" local combine "overlay"
    local z = invnormal(1 - (100 - `level') / 200)
    local nameopt ""
    if `"`name'"' != "" local nameopt name(`name')

    * ---- ATT model: cohort coefficient plot -------------------------------------
    if "$STACKDID_BG_MODEL" == "att" | "`combine'" == "att" {
        preserve
        quietly clear
        quietly svmat double STACKDID_BG_ATT, names(col)
        if `"`title'"'  == "" local title "ATT by timing group (marker size = weight)"
        if `"`xtitle'"' == "" local xtitle "Timing group (adoption time)"
        if `"`ytitle'"' == "" local ytitle "ATT"
        local pooled = e(stacked_att)
        twoway (rspike ub lb sub_exp, lcolor(gs8)) ///
               (scatter att sub_exp [w = weight], msymbol(O) ///
                    mfcolor("230 65 115%70") mlcolor(black) mlwidth(thin)), ///
            yline(0, lpattern(solid) lcolor(gs11)) ///
            yline(`pooled', lpattern(longdash) lcolor(black)) ///
            title(`"`title'"') xtitle(`"`xtitle'"') ytitle(`"`ytitle'"') ///
            xlabel(, valuelabel) legend(off) ///
            note("dashed line: pooled ATT = `: display %9.4g `pooled''") ///
            `nameopt' `options'
        restore
        exit
    }

    * ---- event-study model ---------------------------------------------------------
    capture confirm matrix STACKDID_BG_COEFS
    if _rc {
        display as error "no by-group event-study coefficients stored"
        exit 301
    }
    preserve
    quietly clear
    quietly svmat double STACKDID_BG_COEFS, names(col)
    quietly gen double lb = b - `z' * se
    quietly gen double ub = b + `z' * se
    quietly replace lb = 0 if missing(se)
    quietly replace ub = 0 if missing(se)
    if `"`title'"'  == "" local title "Event study by timing group"
    if `"`xtitle'"' == "" local xtitle "Event time"
    if `"`ytitle'"' == "" local ytitle "Estimate"

    if "`combine'" == "facet" {
        quietly gen str24 panel = "Cohort " + string(sub_exp) + ///
            " (w=" + string(round(weight, .01)) + ")"
        twoway (rspike ub lb event_time, lcolor("230 65 115")) ///
               (scatter b event_time, msymbol(O) ///
                    mfcolor("230 65 115") mlcolor(black) mlwidth(thin)), ///
            by(panel, title(`"`title'"') note("")) ///
            yline(0, lpattern(solid) lcolor(gs11)) ///
            xtitle(`"`xtitle'"') ytitle(`"`ytitle'"') legend(off) ///
            `nameopt' `options'
    }
    else {
        * overlay: one series per cohort, marker size scaled by weight,
        * cohorts dodged around each event time
        quietly levelsof sub_exp, local(groups)
        local ng : word count `groups'
        * house palette: highlight first, neutral grey second, then distinct
        local palette `""230 65 115" "gs7" "navy" "forest_green" "dkorange" "purple""'
        local npal : word count `palette'
        local i = 0
        local layers ""
        local legend ""
        foreach g of local groups {
            local ++i
            local c : word `= mod(`i' - 1, `npal') + 1' of `palette'
            quietly summarize weight if sub_exp == float(`g'), meanonly
            local msz = 0.6 + 1.8 * sqrt(r(mean))
            local off = (`i' - (`ng' + 1) / 2) * 0.12
            tempvar x`i'
            quietly gen double `x`i'' = event_time + `off'
            local layers "`layers' (rspike ub lb `x`i'' if sub_exp == float(`g'), lcolor(gs10))"
            local layers `"`layers' (scatter b `x`i'' if sub_exp == float(`g'), msize(*`msz') msymbol(O) mfcolor("`c'") mlcolor(black) mlwidth(thin))"'
            local legend `"`legend' `= 2 * `i'' "Cohort `g'""'
        }
        twoway `layers', ///
            yline(0, lpattern(solid) lcolor(gs11)) ///
            title(`"`title'"') xtitle(`"`xtitle'"') ytitle(`"`ytitle'"') ///
            legend(order(`legend') pos(6) rows(1)) ///
            note("marker size scaled by cohort weight") ///
            `nameopt' `options'
    }
    restore
end
