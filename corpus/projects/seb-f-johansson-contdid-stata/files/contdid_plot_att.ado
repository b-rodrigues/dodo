*! version 1.0.0  13mar2026
*! contdid_plot_att: ATT dose-response plot for contdid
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

cap program drop contdid_plot_att
program define contdid_plot_att
    syntax [, TItle(string) SAVing(string) SCHeme(string) ///
        LColor(string) LWidth(string) LPattern(string) ///
        CIColor(string) CILWidth(string) CIPattern(string) ///
        UBColor(string) ///
        CIType(string) ///
        NOUBand NOCi ///
        XTItle(string) YTItle(string) ///
        YLine(string) NOYline ///
        LEGend(string asis) ///
        GRaphopts(string asis) ]

    * Defaults
    if "`scheme'"  == "" local scheme  "s1mono"
    if "`title'"   == "" local title   ""
    if "`lcolor'"  == "" local lcolor  "navy"
    if "`lwidth'"  == "" local lwidth  "medthick"
    if "`lpattern'" == "" local lpattern "solid"
    if "`cicolor'" == "" local cicolor "`lcolor'"
    if "`ubcolor'" == "" local ubcolor "`lcolor'"
    if "`citype'"  == "" local citype  "area"
    if "`xtitle'"  == "" local xtitle  "Dose"
    if "`ytitle'"  == "" {
        if e(nocomp) == 1 {
            local ytitle "ATT(d) - ATT(d{subscript:min})"
        }
        else {
            local ytitle "ATT(d)"
        }
    }

    tempname M
    mat `M' = e(att_dose)

    preserve
    clear
    qui svmat `M', names(col)

    * Build CI layers
    local ci_layer ""
    local ub_layer ""
    local leg_ci ""
    local leg_ub ""

    if "`nouband'" == "" {
        if "`citype'" == "area" {
            local ub_layer `"(rarea ub_lo ub_hi dose, color(`ubcolor'%15) lwidth(none))"'
        }
        else {
            local ub_layer `"(rline ub_lo ub_hi dose, lcolor(`ubcolor'%40) lwidth(thin) lpattern(dash))"'
        }
        local leg_ub `"1 "95% uniform band""'
    }

    if "`noci'" == "" {
        if "`citype'" == "area" {
            local ci_layer `"(rarea ci_lo ci_hi dose, color(`cicolor'%30) lwidth(none))"'
        }
        else if "`citype'" == "line" {
            local ci_layer `"(rline ci_lo ci_hi dose, lcolor(`cicolor'%60) lwidth(thin) lpattern(shortdash))"'
        }
        else if "`citype'" == "rline" {
            local ci_layer `"(rline ci_lo ci_hi dose, lcolor(`cicolor'%60) lwidth(`cilwidth') lpattern(`cipattern'))"'
            if "`cilwidth'" == "" local ci_layer `"(rline ci_lo ci_hi dose, lcolor(`cicolor'%60) lwidth(thin) lpattern(shortdash))"'
        }
        local leg_ci `"2 "95% pointwise CI""'
    }

    * Main line
    local main_layer `"(line att dose, lcolor(`lcolor') lwidth(`lwidth') lpattern(`lpattern'))"'

    * Zero line
    local zeroline ""
    if "`noyline'" == "" {
        if "`yline'" != "" {
            local zeroline `"yline(`yline')"'
        }
        else {
            local zeroline `"yline(0, lcolor(gs8) lpattern(dash))"'
        }
    }

    * Legend
    if `"`legend'"' == "" {
        local legend_opt `"legend(order(3 "ATT(d)" `leg_ci' `leg_ub') rows(1) position(6) size(small))"'
    }
    else {
        local legend_opt `"legend(`legend')"'
    }

    twoway `ub_layer' ///
           `ci_layer' ///
           `main_layer', ///
        xtitle("`xtitle'") ytitle("`ytitle'") ///
        `zeroline' ///
        `legend_opt' ///
        title("`title'") scheme(`scheme') `graphopts'

    if "`saving'" != "" {
        graph export "`saving'", replace
    }

    restore
end
