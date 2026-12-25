*! version 1.0.0  13mar2026
*! contdid_plot_es: Event study plot for contdid
*!
*! UNOFFICIAL Stata translation of the R package contdid by
*! Callaway, Goodman-Bacon & Sant'Anna (2024).
*! "Difference-in-Differences with a Continuous Treatment"
*! arXiv: 2107.02637
*!
*! Author: Sebastian F. Johansson, BI Norwegian Business School
*! DISCLAIMER: This is an unofficial community implementation.
*! It is not affiliated with or endorsed by the original authors.
*! Use at your own risk.

cap program drop contdid_plot_es
program define contdid_plot_es
    syntax , [ATT ACRT TItle(string) SAVing(string) SCHeme(string) ///
        MColor(string) MSymbol(string) MSize(string) ///
        CIColor(string) CIWidth(string) ///
        XTItle(string) YTItle(string) ///
        NOYline NOXline ///
        LEGend(string asis) ///
        GRaphopts(string asis) ]

    * Default: plot ATT unless ACRT specified
    local plot_acrt = ("`acrt'" != "")

    * Defaults
    if "`scheme'"  == "" local scheme  "s1mono"
    if "`title'"   == "" local title   ""
    if "`mcolor'"  == "" local mcolor  "navy"
    if "`msymbol'" == "" local msymbol "D"
    if "`msize'"   == "" local msize   "medium"
    if "`cicolor'" == "" local cicolor "`mcolor'"
    if "`ciwidth'" == "" local ciwidth "medthick"
    if "`xtitle'"  == "" local xtitle  "Period"

    if "`ytitle'"  == "" {
        if `plot_acrt' {
            local ytitle "Overall ACRT"
        }
        else {
            local ytitle "Overall ATT"
        }
    }

    local baseperiod = e(baseperiod)
    local gval = e(gval)

    tempname P
    mat `P' = e(period_results)

    preserve
    clear
    qui svmat `P', names(col)

    * Add the base period as a row with zero effect
    local np1 = _N + 1
    qui set obs `np1'
    qui replace period = `baseperiod' in `np1'
    qui replace att = 0 in `np1'
    qui replace se_att = 0 in `np1'
    qui replace ci_lo_att = 0 in `np1'
    qui replace ci_hi_att = 0 in `np1'
    qui replace acrt = 0 in `np1'
    qui replace se_acrt = 0 in `np1'
    qui replace ci_lo_acrt = 0 in `np1'
    qui replace ci_hi_acrt = 0 in `np1'
    sort period

    * Select which variable to plot
    if `plot_acrt' {
        local est_var "acrt"
        local ci_lo_var "ci_lo_acrt"
        local ci_hi_var "ci_hi_acrt"
    }
    else {
        local est_var "att"
        local ci_lo_var "ci_lo_att"
        local ci_hi_var "ci_hi_att"
    }

    * Zero line
    local zeroline ""
    if "`noyline'" == "" {
        local zeroline `"yline(0, lcolor(gs8) lpattern(dash))"'
    }

    * Treatment line
    local treatline ""
    if "`noxline'" == "" {
        local treat_x = (`baseperiod' + `gval') / 2
        local treatline `"xline(`treat_x', lcolor(cranberry) lpattern(dash))"'
    }

    * Legend
    if `"`legend'"' == "" {
        local legend_opt `"legend(off)"'
    }
    else {
        local legend_opt `"legend(`legend')"'
    }

    twoway (rcap `ci_lo_var' `ci_hi_var' period, lcolor(`cicolor'%60) lwidth(`ciwidth')) ///
           (scatter `est_var' period, mcolor(`mcolor') msymbol(`msymbol') msize(`msize')), ///
        xtitle("`xtitle'") ytitle("`ytitle'") ///
        `zeroline' `treatline' ///
        `legend_opt' ///
        title("`title'") scheme(`scheme') ///
        xlabel(, angle(0)) `graphopts'

    if "`saving'" != "" {
        graph export "`saving'", replace
    }

    restore
end
