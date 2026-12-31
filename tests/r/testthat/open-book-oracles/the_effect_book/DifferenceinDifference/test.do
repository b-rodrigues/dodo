* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Extracted from https://theeffectbook.net/ch-DifferenceinDifference.html
* --- Stata block 1 ---
use organ_donations.dta, clear

* Create treatment variable
g Treated = state == "California" & ///
  inlist(quarter, "Q32011","Q42011","Q12012")

* We will use reghdfe which must be installed with
* ssc install reghdfe
* [reduced: reghdfe] reghdfe rate Treated, a(state quarter) vce(cluster state)

* --- Stata block 2 ---
use organ_donations.dta, clear

* Use only pre-treatment data
keep if quarter_num <= 3

* Create fake treatment variables
g FakeTreat1 = state == "California" & inlist(quarter, "Q12011","Q22011")
g FakeTreat2 = state == "California" & quarter == "Q22011"

* Run the same model as before
* But with our fake treatment
* [reduced: reghdfe] reghdfe rate FakeTreat1, a(state quarter) vce(cluster state)
* [reduced: reghdfe] reghdfe rate FakeTreat2, a(state quarter) vce(cluster state)

* --- Stata block 3 ---
use organ_donations.dta, clear
g California = state == "California"

* Interact being in the treated group with Qtr, 
* using ib3 to drop the third quarter (the last one before treatment)
* [reduced: reghdfe] reghdfe rate California##ib3.quarter_num, ///
    a(state quarter_num) vce(cluster state)

* There's a way to graph this in one line using coefplot
* But it gets stubborn and tricky, so we'll just do it by hand
* Pull out the coefficients and SEs
g coef = .
g se = .
forvalues i = 1(1)6 {
    replace coef = _b[1.California#`i'.quarter_num] if quarter_num == `i'
    replace se = _se[1.California#`i'.quarter_num] if quarter_num == `i'
}

* Make confidence intervals
g ci_top = coef+1.96*se
g ci_bottom = coef - 1.96*se

* Limit ourselves to one observation per quarter
keep quarter_num coef se ci_*
duplicates drop

* Create connected scatterplot of coefficients
* with CIs included with rcap 
* and a line at 0 from function
* [reduced: twoway] twoway (sc coef quarter_num, connect(line)) ///
  (rcap ci_top ci_bottom quarter_num) ///
    (function y = 0, range(1 6)), xtitle("Quarter") ///
    caption("95% Confidence Intervals Shown")
