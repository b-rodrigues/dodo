*==============================================================================
* gravity_replication.do
* Structural gravity in Stata: replication of Chapter 1 of
*   Yotov, Piermartini, Monteiro & Larch (2016), An Advanced Guide to Trade
*   Policy Analysis: The Structural Gravity Model. WTO/UNCTAD.
*
*   Exercise 1: traditional gravity, from OLS to PPML         (4 models)
*   Exercise 2: effects of regional trade agreements (RTAs)   (7 models)
*
* Data:   data/gravity_ch1_yotov2016.dta (the same file the R script reads)
* R twin: gravity_replication.R
* Tested: Stata 16.1 with reghdfe, ppmlhdfe and estout from SSC (Dec 2026)
* Author: Edmore (Eddie) Mahembe
*==============================================================================

version 16
clear all
set more off

*------------------------------------------------------------------------------
* 0. Setup
*------------------------------------------------------------------------------
* Install the packages once, then leave these lines commented out:
* ssc install ftools,   replace
* ssc install reghdfe,  replace
* ssc install ppmlhdfe, replace
* ssc install estout,   replace
* ssc install require,  replace    // needed by reghdfe 6
* ftools, compile                  // reghdfe now compiles itself

* Work in the folder that holds data/. Opening this do-file by double-click
* starts Stata there already; otherwise edit and uncomment the next line.
* cd "C:/path/to/structural-gravity-ppml-replication"

capture mkdir "output"
capture log close
log using "output/gravity_replication_stata.log", replace text

*------------------------------------------------------------------------------
* 1. Data preparation (common to both exercises)
*------------------------------------------------------------------------------
use "data/gravity_ch1_yotov2016.dta", clear
describe, short                         // check: 99,981 obs, 17 vars

* 4-year intervals, as in the guide (Cheng and Wall, 2005)
keep if inlist(year, 1986, 1990, 1994, 1998, 2002, 2006)
                                        // check: 28,566 obs remain

gen ln_trade = ln(trade)                // missing when trade == 0 (2,463 flows)
gen ln_dist  = ln(dist)
gen byte domestic = (exporter == importer)

* Exporter-year and importer-year identifiers for the fixed effects
egen exp_year = group(exporter year)
egen imp_year = group(importer year)

count if domestic == 1                  // check: 414
summarize exp_year imp_year             // check: both run from 1 to 414

save "output/gravity_prepared.dta", replace

*==============================================================================
* EXERCISE 1: TRADITIONAL GRAVITY
*==============================================================================
use "output/gravity_prepared.dta", clear

* Output Y_it and expenditure E_jt (both include domestic sales)
bysort exporter year: egen y = total(trade)
bysort importer year: egen e = total(trade)
gen ln_y = ln(y)
gen ln_e = ln(e)

* Remoteness indexes
bysort year: egen world = total(trade)  // world output = world expenditure
gen rem_exp_part = dist / (e / world)
gen rem_imp_part = dist / (y / world)
bysort exporter year: egen rem_exp = total(rem_exp_part)
bysort importer year: egen rem_imp = total(rem_imp_part)
gen ln_rem_exp = ln(rem_exp)
gen ln_rem_imp = ln(rem_imp)

summarize ln_y ln_e ln_rem_exp ln_rem_imp

eststo clear

* (1) OLS, ignoring multilateral resistance
eststo m1: regress ln_trade ln_dist cntg lang clny ln_y ln_e ///
    if domestic == 0 & trade > 0, vce(cluster pair_id)

* (2) OLS with remoteness indexes
eststo m2: regress ln_trade ln_dist cntg lang clny ln_y ln_e ln_rem_exp ln_rem_imp ///
    if domestic == 0 & trade > 0, vce(cluster pair_id)

* (3) OLS with exporter-year and importer-year fixed effects
eststo m3: reghdfe ln_trade ln_dist cntg lang clny ///
    if domestic == 0 & trade > 0, absorb(exp_year imp_year) vce(cluster pair_id)

* (4) PPML with exporter-year and importer-year fixed effects (zeros kept)
eststo m4: ppmlhdfe trade ln_dist cntg lang clny ///
    if domestic == 0, absorb(exp_year imp_year) vce(cluster pair_id)

esttab m1 m2 m3 m4, b(3) se(3) star(+ 0.10 * 0.05 ** 0.01) ///
    keep(ln_dist cntg lang clny ln_y ln_e ln_rem_exp ln_rem_imp) ///
    mtitles("OLS" "Remoteness" "OLS FE" "PPML FE") stats(N, fmt(%9.0fc))
esttab m1 m2 m3 m4 using "output/stata_ex1_traditional_gravity.csv", replace ///
    b(3) se(3) star(+ 0.10 * 0.05 ** 0.01) ///
    keep(ln_dist cntg lang clny ln_y ln_e ln_rem_exp ln_rem_imp) ///
    mtitles("OLS" "Remoteness" "OLS FE" "PPML FE") stats(N, fmt(%9.0f))

*==============================================================================
* EXERCISE 2: EFFECTS OF REGIONAL TRADE AGREEMENTS
*==============================================================================
use "output/gravity_prepared.dta", clear

* Pair fixed effect: all domestic pairs share one category (0), so the pair FE
* also absorbs the average international border effect. pair_id starts at 1.
gen pair_fe = cond(domestic == 1, 0, pair_id)

* Home-sales fixed effect for model (3): one category per country's domestic
* sales, one shared category (0) for all international flows
egen home_id = group(exporter) if domestic == 1
replace home_id = 0 if domestic == 0

* International-border-by-year dummies for model (7); 2006 is the reference
forvalues yy = 1986(4)2002 {
    gen byte brdr_`yy' = (domestic == 0 & year == `yy')
}

* Pairs that never trade in any year carry no information under pair FE
bysort pair_id: egen pair_total = total(trade)

eststo clear

* (1) OLS, international trade only
eststo r1: reghdfe ln_trade ln_dist cntg lang clny rta ///
    if domestic == 0 & trade > 0, absorb(exp_year imp_year) vce(cluster pair_id)

* (2) PPML, international trade only
eststo r2: ppmlhdfe trade ln_dist cntg lang clny rta ///
    if domestic == 0, absorb(exp_year imp_year) vce(cluster pair_id)

* (3) PPML with domestic trade flows
eststo r3: ppmlhdfe trade ln_dist cntg lang clny rta, ///
    absorb(exp_year imp_year home_id) vce(cluster pair_id)

* (4) PPML with pair fixed effects: the three sets of fixed effects
eststo r4: ppmlhdfe trade rta if pair_total > 0, ///
    absorb(exp_year imp_year pair_fe) vce(cluster pair_id)

* (5) Reverse causality test: 4-year lead of RTA
eststo r5: ppmlhdfe trade rta rta_lead4 if pair_total > 0, ///
    absorb(exp_year imp_year pair_fe) vce(cluster pair_id)

* (6) Phasing-in effects: 4-, 8- and 12-year lags
eststo r6: ppmlhdfe trade rta rta_lag4 rta_lag8 rta_lag12 if pair_total > 0, ///
    absorb(exp_year imp_year pair_fe) vce(cluster pair_id)
lincom rta + rta_lag4 + rta_lag8 + rta_lag12
display "Total RTA effect (6): " %6.3f r(estimate) " (s.e. " %5.3f r(se) ///
    "), trade change = " %5.1f 100*(exp(r(estimate)) - 1) "%"

* (7) Globalisation: international-border-by-year dummies
eststo r7: ppmlhdfe trade rta rta_lag4 rta_lag8 rta_lag12 ///
    brdr_1986 brdr_1990 brdr_1994 brdr_1998 brdr_2002 if pair_total > 0, ///
    absorb(exp_year imp_year pair_fe) vce(cluster pair_id)
lincom rta + rta_lag4 + rta_lag8 + rta_lag12
display "Total RTA effect (7): " %6.3f r(estimate) " (s.e. " %5.3f r(se) ///
    "), trade change = " %5.1f 100*(exp(r(estimate)) - 1) "%"

esttab r1 r2 r3 r4 r5 r6 r7, b(3) se(3) star(+ 0.10 * 0.05 ** 0.01) ///
    drop(_cons, relax) ///
    mtitles("OLS" "PPML" "INTRA" "ENDG" "LEAD" "PHSNG" "GLBZN") stats(N, fmt(%9.0fc))
esttab r1 r2 r3 r4 r5 r6 r7 using "output/stata_ex2_rta_effects.csv", replace ///
    b(3) se(3) star(+ 0.10 * 0.05 ** 0.01) drop(_cons, relax) ///
    mtitles("OLS" "PPML" "INTRA" "ENDG" "LEAD" "PHSNG" "GLBZN") stats(N, fmt(%9.0f))

log close

*------------------------------------------------------------------------------
* Expected results (published values; reproduced exactly in Stata and in R)
*   Ex.1 ln_dist:  -1.002 (0.027) | -1.185 (0.031) | -1.216 (0.038) | -0.841 (0.032)
*   Ex.2 rta:      -0.004 (0.054) | 0.191 (0.066) | 0.409 (0.069) | 0.557 (0.102)
*                   0.520 (0.086) | 0.291 (0.089) | 0.116 (0.087)
*   Total RTA effect: (6) 0.993 (0.094), +170% | (7) 0.475 (0.109), +61%
*   N: 25,689 (OLS) | 28,152 (PPML intl) | 28,566 (with domestic) | 28,482 (pair FE)
*------------------------------------------------------------------------------
