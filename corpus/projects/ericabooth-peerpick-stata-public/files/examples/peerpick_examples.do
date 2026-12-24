* peerpick_examples.do -- the examples from help peerpick, runnable as a script
*
* Run from the folder that holds the example data (after -net get peerpick-,
* that is the current folder), from the examples/ folder of a repo clone
* (the data are then in ../data), or set the global below to the data folder.
*
*   do peerpick_examples.do
version 16
clear all
set more off
if "$peerpick_data" == "" {
    capture confirm file "`c(pwd)'/tx_counties.dta"
    if !_rc global peerpick_data "`c(pwd)'"
    else    global peerpick_data "`c(pwd)'/../data"
}
local data "$peerpick_data"

* ---- nearest neighbours within the same metro status -------------------
use "`data'/tx_counties.dta", clear
peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) ///
    name(county_name) strata(metro) k(10) outcome(unins)
list county_name pov hisp unins pp_dist pp_rank if inlist(pp_peer, 1, 2), noobs

* the same by name, with a graph
peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(Webb) ///
    name(county_name) strata(metro) k(10) outcome(unins) graph replace

* standardized Euclidean distance, two factors counted double, and a caliper
peerpick pov lpop hisp medage, id(fips5) focal(48479) name(county_name) ///
    distance(euclidean) weights(2 1 2 1) caliper(2) k(10) outcome(unins) replace

* ---- coarsened cells ---------------------------------------------------
peerpick pov lpop hisp, id(fips5) focal(48479) name(county_name) ///
    method(cem) bins(3) k(10) outcome(unins) replace

* ---- a typology: same rural-urban code and border status ---------------
peerpick, id(fips5) focal(48479) name(county_name) method(typology) ///
    strata(rucc border) outcome(unins) replace

* ---- propensity score: non-border counties that look like a border county
peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) ///
    name(county_name) method(pscore) group(border) k(10) outcome(unins) replace

* ---- predicted value: counties with the same expected uninsured rate ----
peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) ///
    name(county_name) method(predicted) outcome(unins) k(10) replace
display "focal residual " r(focal_resid) ", peer mean residual " r(peer_resid)

* ---- cluster membership ------------------------------------------------
peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) ///
    name(county_name) method(cluster) nclusters(6) outcome(unins) replace

* ---- entropy balancing -------------------------------------------------
peerpick pov lpop hisp medage, id(fips5) focal(48355) name(county_name) ///
    method(entropy) outcome(unins) replace
display "converged " r(converged) ", effective n " r(ess)

* ---- every method side by side, before looking at the outcome -----------
peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) ///
    name(county_name) strata(metro) k(10) replace
peerpick compare, group(border) balance
matrix list r(compare), format(%8.2f)
list county_name pp_votes if pp_votes >= 3 & pp_votes < ., noobs

* the matches: who picked whom, the peers one by one, and a file with every match
peerpick compare, group(border) grid keep matches(webb_matches.csv, replace)
describe pp_w_*
peerpick peers, values
peerpick peers, mutual

* do each method's peers predict the other counties' rates? Webb takes no part
peerpick validate, outcome(unins) k(5 10 15) group(border)

* the same with an earlier outcome path, on wide data
preserve
use "`data'/us_states.dta", clear
keep state year ur pcpi
quietly reshape wide ur pcpi, i(state) j(year)
peerpick pcpi2010, id(state) focal(TX) path(ur200? ur2010) k(8)
peerpick compare, graph
restore

* ---- a hand-picked list, given the same checks --------------------------
peerpick pov lpop hisp, id(fips5) focal(48479) name(county_name) method(list) ///
    peers(48061 48141 48215 48323) outcome(unins) replace

* ---- the checks --------------------------------------------------------
peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) ///
    name(county_name) strata(metro) k(10) outcome(unins) replace nodisplay
peerpick spec, k(5 10 15) distance(all) dropone nostrata graph
peerpick placebo, graph
peerpick stability

* ---- pruning: every unit keeps a status, the counts go to r() ----------
* small counties and multivariate outliers out; Webb itself is never pruned
peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) ///
    name(county_name) strata(metro) k(10) outcome(unins) ///
    prune(size(pop 10000) outliers) replace
matrix list r(prune)
matrix list r(status)
display "`r(prune_text)'"
display "`r(checks)'"
tabulate pp_status

* the 0.1.x distance scale: covariance over the metro stratum only
peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) ///
    name(county_name) strata(metro) k(10) outcome(unins) covariance(pool) replace

* ---- a ledger file for a dashboard, and the counts as a chart ------------
peerpick pov lpop hisp medage pct65 bach unemp, id(fips5) focal(48479) ///
    name(county_name) strata(metro) k(10) outcome(unins) ///
    prune(size(pop 10000)) ledger(webb_ledger.csv, replace) replace nodisplay
matrix S = r(status)
preserve
clear
svmat S, names(col)
local r : rownames S
generate str20 status = word("`r'", _n)
list status units, noobs
graph hbar (asis) units, over(status, sort(1) descending) ///
    title("What happened to each county") ytitle("counties")
restore
preserve
import delimited using webb_ledger.csv, clear
tabulate pp_status_text
list county_name pp_reason if pp_status == 2, noobs
restore

* ---- trajectory on the county poverty panel -----------------------------
use "`data'/tx_county_panel.dta", clear
peerpick, id(fips5) focal(48479) name(county_name) method(trajectory) ///
    time(year) outcome(pov) pre(2010 2019) k(8)
peerpick, id(fips5) focal(48479) name(county_name) method(trajectory) ///
    time(year) outcome(pov) pre(2010 2019) k(8) growth replace

* factors and the poverty path together: median income at 2019, path counted double
peerpick mhi, id(fips5) focal(48479) name(county_name) method(trajectory) ///
    time(year) outcome(pov) pre(2010 2019) k(8) pathweight(2) replace
peerpick stability

* ---- synthetic control on the state panel ------------------------------
use "`data'/us_states.dta", clear
peerpick, id(state) focal(TX) method(synth) time(year) outcome(ur) ///
    pre(2000 2009) post(2010 2024)
matrix list r(path)
list state year ur pp_w if pp_peer == 1 & year == 2009, noobs
