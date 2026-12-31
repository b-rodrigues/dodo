* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Inference 3: Plot all placebo gaps, including outlier RMSPE
use ../data/synth/placebo_bmprate.dta, clear

ds gap*
local gaps `r(varlist)'
local texas_gap gap48
local placebo_gaps : list gaps-texas_gap
foreach gap of local placebo_gaps {
    local lines `lines' (line `gap' year, sort lwidth(vthin) lcolor(gs11))
}
* [reduced: twoway] twoway `lines' (line gap48 year, sort lwidth(thick) lcolor(black)), ///
    yline(0, lpattern(shortdash) lcolor(black)) ///
    xline(1993, lpattern(shortdash) lcolor(black)) ///
    xtitle("Year") ytitle("Gap in Black male prisoner counts") legend(off)
