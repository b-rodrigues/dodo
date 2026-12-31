* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Exact matching on age

* Load the exact matching example data
use exact_example.dta, clear

* Average the earnings of all controls at each age
preserve
keep if treat == 0
collapse (mean) matched_earnings = earnings, by(age)
generate matched_age = age
tempfile controls_by_age
save `controls_by_age'
restore

* Attach one matched outcome to each trainee and estimate the ATT
keep if treat == 1
merge m:1 age using `controls_by_age', assert(match using) keep(match) nogen
generate double earnings_gap = earnings-matched_earnings
list unit age earnings matched_earnings earnings_gap
summarize earnings_gap // ATT = 1695

* Histogram for treated group
* [reduced: histogram] histogram age, width(2) fcolor(green%50) lcolor(green) ///
    xtitle("Age") title("Trainees") name(hist_treated, replace)

* Each trainee contributes one matched age, including when controls are tied
* [reduced: histogram] histogram matched_age, width(2) fcolor(blue%50) lcolor(blue) lwidth(medium) ///
    xtitle("Age") title("Non-Trainees") name(hist_control, replace)

* Combine the histograms
* [reduced: graph] graph combine hist_treated hist_control, ///
    title("Distribution of age") subtitle("Trainees and matched sample")
