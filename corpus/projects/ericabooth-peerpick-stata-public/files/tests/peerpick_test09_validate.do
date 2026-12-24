* peerpick_test09_validate.do -- how well each method's peers predict the other
* units (peerpick validate), whether peers pick the focal unit in turn (peerpick
* peers, mutual), and the weight two groups share (peerpick compare). Each number
* is checked against a hand computation or against the same method called directly.
* Run from the tests/ folder (or the folder -net get peerpick- filled).
* Stops at the first failing assert.
version 16
clear all
set more off
mata: st_local("havesrc", strofreal(direxists("`c(pwd)'/../src")))
if `havesrc' adopath ++ "`c(pwd)'/../src"
local data "`c(pwd)'/../data"
capture confirm file "`data'/tx_counties.dta"
if _rc local data "`c(pwd)'"
capture log close
log using peerpick_test09_validate.log, replace text
which peerpick

mata:
// by hand: Euclidean nearest neighbors on standardized factors, every row the
// focal unit in turn; returns the k-peer means' errors (row = unit)
real colvector hand_eu(real matrix X, real colvector y, real scalar k)
{
    real matrix Z
    real colvector d, o, e
    real scalar i
    Z = (X :- mean(X)) :/ sqrt(diagonal(variance(X)))'
    e = J(rows(X), 1, .)
    for (i = 1; i <= rows(X); i++) {
        d = rowsum((Z :- Z[i, .]):^2)
        d[i] = .
        o = order(d, 1)
        e[i] = y[i] - mean(y[o[|1 \ k|]])
    }
    return(e)
}
end

* ----------------------------------------------------------------------
* A. Euclidean peers against the hand computation, two values of k at once
use "`data'/tx_counties.dta", clear
global X lpop hisp pov medage
peerpick $X, id(fips5) focal(48479) k(10) outcome(unins) nodisplay
qui datasignature
local sig0 `r(datasignature)'
peerpick validate, methods(euclidean) k(5 10) maxunits(500)
matrix V = r(validate)
matrix E = r(errors)
local nu = r(n_units)
local nn = r(n_near)
assert "`r(outcome)'" == "unins"
qui datasignature
assert "`r(datasignature)'" == "`sig0'"
preserve
qui keep if inlist(pp_status, 2, 3, 9, 11) & unins < .
assert _N == `nu'
mata: X = st_data(., "$X")
mata: y = st_data(., "unins")
mata: e5 = hand_eu(X, y, 5); e10 = hand_eu(X, y, 10)
mata: e0 = y - (sum(y) :- y) / (rows(y) - 1)
mata: V = st_matrix("V")
mata: assert(reldif(V[1, 2], sqrt(mean(e5:^2))) < 1e-8)
mata: assert(reldif(V[2, 2], sqrt(mean(e10:^2))) < 1e-8)
mata: assert(reldif(V[3, 2], sqrt(mean(e0:^2))) < 1e-8)
mata: assert(reldif(V[1, 3], sqrt(mean(e5:^2) / mean(e0:^2))) < 1e-8)
mata: assert(V[3, 3] == 1 & V[3, 5] == 0.5)
mata: assert(reldif(V[2, 5], mean(abs(e10) :< abs(e0))) < 1e-8)
restore
* near: the first nn rows, which are the units nearest to the focal unit
mata: E = st_matrix("E")
mata: assert(reldif(V[2, 4], sqrt(mean(E[|1, 2 \ `nn', 2|]:^2) / mean(E[|1, 3 \ `nn', 3|]:^2))) < 1e-8)
assert `nn' == ceil(`nu' / 4)

* ----------------------------------------------------------------------
* B. the focal unit's own outcome is not used
local v1 = V[1, 2]
gen double unins_true = unins
replace unins = 9999 if fips5 == "48479"
peerpick $X, id(fips5) focal(48479) k(10) outcome(unins) replace nodisplay
peerpick validate, methods(euclidean) k(5) maxunits(500) nodisplay
assert reldif(el(r(validate), 1, 2), `v1') < 1e-12
replace unins = . if fips5 == "48479"
peerpick $X, id(fips5) focal(48479) k(10) replace nodisplay
peerpick validate, outcome(unins) methods(euclidean) k(5) maxunits(500) nodisplay
assert reldif(el(r(validate), 1, 2), `v1') < 1e-12
replace unins = unins_true
* and maxunits() takes the units nearest to it
peerpick $X, id(fips5) focal(48479) k(10) outcome(unins) replace nodisplay
peerpick validate, methods(euclidean) k(5) maxunits(20) nodisplay
assert r(n_units) == 20 & r(n_near) == 10 & r(N_pool) == `nu'
matrix E20 = r(errors)
forvalues i = 1/20 {
    assert reldif(E20[`i', 1], E[`i', 1]) < 1e-12
}

* ----------------------------------------------------------------------
* C. the other methods against direct calls, one unit at a time
gen byte big = bach > 20
peerpick $X, id(fips5) focal(48479) k(6) strata(metro) covariance(pool) outcome(unins) replace nodisplay
peerpick validate, k(6) group(big) prior(bach) maxunits(12) nclusters(4)
matrix E = r(errors)
local un `r(units)'
local cols : colnames E
assert "`cols'" == "knn_6 euclidean_6 cem_6 pscore_6 predicted_6 cluster_0 all_candidates"
assert strpos(`"`r(not_run)'"', "synth") > 0
* units in the order of their distance from the focal unit, in SDs of all units
gen double dw = 0
foreach v of global X {
    qui summ `v' if inlist(pp_status, 1, 2, 3, 4, 9, 11)
    local s = r(sd)
    qui summ `v' if fips5 == "48479", meanonly
    replace dw = dw + ((`v' - r(mean)) / `s')^2
}
preserve
qui keep if fips5 != "48479" & metro == 1
gsort dw
local u1 = fips5[1]
local u7 = fips5[7]
assert "`u1' `u7'" == "`: word 1 of `un'' `: word 7 of `un''"
restore
* (k-means starts from rows drawn at random, so the direct call gets the same rows)
preserve
qui drop if fips5 == "48479" | unins >= .
foreach i in 1 7 {
    peerpick $X, id(fips5) focal(`u`i'') strata(metro) k(6) covariance(pool) outcome(unins) replace nodisplay
    assert reldif(r(gap), E[`i', 1]) < 1e-8
    peerpick $X, id(fips5) focal(`u`i'') strata(metro) k(6) covariance(pool) outcome(unins) distance(euclidean) replace nodisplay
    assert reldif(r(gap), E[`i', 2]) < 1e-8
    gen byte bb = big
    replace bb = 1 if fips5 == "`u`i''"
    peerpick $X, id(fips5) focal(`u`i'') strata(metro) k(6) covariance(pool) outcome(unins) method(pscore) group(bb) replace nodisplay
    assert reldif(r(gap), E[`i', 4]) < 1e-8
    drop bb
    peerpick $X, id(fips5) focal(`u`i'') strata(metro) k(6) covariance(pool) outcome(bach) method(predicted) replace nodisplay
    qui summ unins if pp_peer == 1, meanonly
    local pm = r(mean)
    qui summ unins if fips5 == "`u`i''", meanonly
    assert reldif(r(mean) - `pm', E[`i', 5]) < 1e-8
    peerpick $X, id(fips5) focal(`u`i'') strata(metro) covariance(pool) outcome(unins) method(cluster) nclusters(4) replace nodisplay
    assert reldif(r(gap), E[`i', 6]) < 1e-8
}
restore

* ----------------------------------------------------------------------
* D. wide paths, including the synthetic control and entropy balancing
use "`data'/us_states.dta", clear
qui keep if inrange(year, 2000, 2010) | year == 2024
keep state year ur pcpi
qui reshape wide ur pcpi, i(state) j(year)
gen double lpc = ln(pcpi2010)
peerpick lpc, id(state) focal(TX) path(ur200? ur2010) outcome(ur2024) k(8) nodisplay
peerpick validate, k(4 8) maxunits(15)
matrix V = r(validate)
matrix E = r(errors)
local rn : rownames V
assert "`rn'" == "knn_4 knn_8 euclidean_4 euclidean_8 cem_4 cem_8 predicted_4 predicted_8 cluster_0 path_4 path_8 growth_4 growth_8 both_4 both_8 synth_0 all_candidates"
assert V[16, 1] == 15
* the synthetic controls against the panel method on the same years
local un `r(units)'
assert `: word count `un'' == 15
preserve
qui drop if state == "TX"
keep state ur*
qui reshape long ur, i(state) j(year)
foreach i in 1 8 15 {
    local s : word `i' of `un'
    qui peerpick, id(state) focal(`s') method(synth) time(year) outcome(ur) pre(2000 2010) post(2024 2024) replace nodisplay
    assert abs(r(gap_post) - E[`i', 16]) < 1e-3
}
restore
* a path that the donors match exactly: as many donors as equations is the most the
* solver may use (one more stopped 0.2.1 with r(3200) in some row orders)
preserve
qui drop if state == "TX"
gen double r = .
set seed 11
forvalues j = 1/25 {
    qui replace r = runiform()
    sort r
    qui peerpick, id(state) focal(PA) method(knn) path(ur200? ur2010) k(8) outcome(ur2024) replace nodisplay
    qui peerpick compare, methods(synth) keep nodisplay
    assert `"`r(not_run)'"' == ""
    qui summ pp_w_synth
    assert reldif(r(sum), 1) < 1e-8 & r(min) >= 0
    foreach v of varlist ur200? ur2010 {
        qui summ `v' [aw = pp_w_synth] if pp_w_synth > 0 & pp_w_synth < .
        local m = r(mean)
        qui summ `v' if state == "PA", meanonly
        assert abs(`m' - r(mean)) < 1e-3
    }
}
restore
peerpick lpc, id(state) focal(TX) path(ur200? ur2010) outcome(ur2024) k(8) replace nodisplay
peerpick validate, methods(entropy) maxunits(10) nodisplay
assert rowsof(r(validate)) == 2

* ----------------------------------------------------------------------
* E. mutual: the same answer as one call per peer
use "`data'/tx_counties.dta", clear
peerpick $X, id(fips5) focal(48479) k(8) strata(metro) covariance(pool) outcome(unins) nodisplay
local want `r(peers)'
peerpick peers, mutual
local got `r(mutual)'
local nm = r(n_mutual)
assert `"`r(peers)'"' == "`want'"
local n 0
forvalues i = 1/8 {
    local p : word `i' of `want'
    peerpick $X, id(fips5) focal(`p') k(8) strata(metro) covariance(pool) replace nodisplay
    qui count if fips5 == "48479" & pp_peer == 1
    assert r(N) == `: word `i' of `got''
    local n = `n' + r(N)
}
assert `n' == `nm'
* it does not apply to weights fitted for one unit, nor to a propensity score
peerpick $X, id(fips5) focal(48479) method(entropy) strata(metro) replace nodisplay
capture peerpick peers, mutual
assert _rc == 198
gen byte big = bach > 20 | fips5 == "48479"
peerpick $X, id(fips5) focal(48479) method(pscore) group(big) k(5) replace nodisplay
capture peerpick peers, mutual
assert _rc == 198
peerpick peers, nodisplay
assert r(n_mutual) == .

* ----------------------------------------------------------------------
* F. shared weight: 1 for the same group, |A and B| / k for equal weights
peerpick $X, id(fips5) focal(48479) k(10) strata(metro) covariance(pool) outcome(unins) replace nodisplay
peerpick compare, methods(knn euclidean cluster) keep nodisplay
matrix C = r(compare)
assert C[1, colnumb(C, "shared")] == 1
qui count if pp_peer == 1 & pp_w_euclidean > 0 & pp_w_euclidean < .
assert reldif(C[2, colnumb(C, "shared")], r(N) / 10) < 1e-9
gen double mn = min(pp_w, pp_w_cluster) if pp_peer == 1
qui summ mn
assert reldif(C[3, colnumb(C, "shared")], r(sum)) < 1e-6

* ----------------------------------------------------------------------
* G. the messages
peerpick $X, id(fips5) focal(48479) k(10) strata(metro) replace nodisplay
capture peerpick validate
assert _rc == 198
capture peerpick validate, outcome(pov)
assert _rc == 198
capture peerpick validate, outcome(unins) methods(nearest)
assert _rc == 198
capture peerpick validate, outcome(unins) maxunits(5)
assert _rc == 198
capture peerpick validate, outcome(unins) methods(pscore)
assert _rc == 198
gen double few = unins if inlist(fips5, "48479", "48061", "48141", "48215")
capture peerpick validate, outcome(few)
assert _rc == 2001
assert _N == 254
use "`data'/us_states.dta", clear
peerpick, id(state) focal(TX) method(trajectory) time(year) outcome(ur) pre(2000 2010) k(6) nodisplay
capture peerpick validate
assert _rc == 198
global PEERPICK_last ""
capture peerpick validate
assert _rc == 301

log close
di as res "peerpick_test09: passed"
