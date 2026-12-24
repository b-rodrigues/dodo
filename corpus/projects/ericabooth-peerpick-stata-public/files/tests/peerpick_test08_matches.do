* peerpick_test08_matches.do -- the matches themselves in 0.3.0: peerpick peers,
* and the grid, keep, and matches() options of peerpick compare. Each number is
* checked against a hand computation or against the same method called directly.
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
log using peerpick_test08_matches.log, replace text
which peerpick

* ----------------------------------------------------------------------
* A. the ledger names the version of the ado file that wrote it
qui findfile peerpick.ado
tempname fh
file open `fh' using `"`r(fn)'"', read text
file read `fh' line
file close `fh'
local adov : word 3 of `line'
sysuse auto, clear
gen byte dear = price > 6000
tempfile led
peerpick mpg price weight, id(make) focal("Volvo 260") k(5) outcome(length) ledger(`led'.dta, replace)
preserve
use `led'.dta, clear
assert pp_version == "`adov'"
restore

* ----------------------------------------------------------------------
* B. peerpick peers: order, weights, distances, and the largest difference
local want `"`r(peers)'"'
local dp = r(dist_peer)
local py = r(peer_y)
assert strpos(`"`r(peer_names)'"', "Peugeot 604; ") == 1
qui datasignature
local sig0 `r(datasignature)'
peerpick peers, values
matrix T = r(table)
assert `"`r(peers)'"' == `"`want'"'
local far `r(farthest)'
qui datasignature
assert "`r(datasignature)'" == "`sig0'"
* by hand
gen double d2 = 0
gen double big = 0
gen str32 bigv = ""
foreach v in mpg price weight {
    qui summ `v'
    local sd = r(sd)
    qui summ `v' if make == "Volvo 260", meanonly
    gen double z = (`v' - r(mean)) / `sd'
    replace d2 = d2 + z^2 / 3
    replace bigv = "`v'" if abs(z) > abs(big)
    replace big = z if abs(z) > abs(big)
    drop z
}
local rms 0
local ym 0
forvalues i = 1/5 {
    local u : word `i' of `want'
    qui summ d2 if make == `"`u'"', meanonly
    assert reldif(T[`i', 4], sqrt(r(mean))) < 1e-9
    local rms = `rms' + T[`i', 2] * r(mean)
    qui summ big if make == `"`u'"', meanonly
    assert reldif(T[`i', 5], r(mean)) < 1e-9
    assert bigv == "`: word `i' of `far''" if make == `"`u'"'
    qui summ length if make == `"`u'"', meanonly
    assert T[`i', 6] == r(mean)
    local ym = `ym' + T[`i', 2] * r(mean)
    assert T[`i', 1] == `i'
}
assert reldif(sqrt(`rms'), `dp') < 1e-9
assert reldif(`ym', `py') < 1e-9

* ----------------------------------------------------------------------
* C. compare, keep: the kept weights are those of the direct calls
use "`data'/tx_counties.dta", clear
peerpick lpop hisp pov medage, id(fips5) focal(48479) k(10) strata(metro) outcome(unins) nodisplay
peerpick compare, keep grid
matrix C = r(compare)
local kept `r(kept)'
assert "`kept'" == "pp_w_euclidean pp_w_cem pp_w_cluster" | "`kept'" == "pp_w_euclidean pp_w_cem pp_w_cluster pp_w_entropy"
gen int v0 = pp_votes
gen double wbase = pp_w
egen byte nw = anycount(pp_peer), values(1)
foreach m in euclidean cem cluster {
    qui summ pp_w_`m'
    assert reldif(r(sum), 1) < 1e-9
    assert (pp_w_`m' < .) == (v0 < .)
    replace nw = nw + 1 if pp_w_`m' > 0 & pp_w_`m' < .
    gen double k_`m' = pp_w_`m'
}
assert nw == v0 if v0 < .
peerpick lpop hisp pov medage, id(fips5) focal(48479) k(10) strata(metro) outcome(unins) distance(euclidean) replace nodisplay
assert reldif(cond(pp_peer == 1, pp_w, 0), k_euclidean) < 1e-9 if k_euclidean < .
peerpick lpop hisp pov medage, id(fips5) focal(48479) strata(metro) outcome(unins) method(cluster) replace nodisplay
assert reldif(cond(pp_peer == 1, pp_w, 0), k_cluster) < 1e-9 if k_cluster < .
* a later compare without keep removes the old ones and nothing else
peerpick lpop hisp pov medage, id(fips5) focal(48479) k(10) strata(metro) replace nodisplay
peerpick compare, methods(knn euclidean) nodisplay
foreach m in euclidean cem cluster {
    capture confirm variable pp_w_`m', exact
    assert _rc
    confirm variable k_`m'
}
assert "`r(kept)'" == ""
* a variable of the user's with that name is left alone
gen pp_w_euclidean = 7
capture noisily peerpick compare, methods(euclidean) keep
assert _rc == 110
peerpick compare, methods(euclidean) nodisplay
assert pp_w_euclidean == 7
drop pp_w_euclidean

* ----------------------------------------------------------------------
* D. the file of matches agrees with the table
gen byte old = inlist(fips5, "48061", "48141", "48215")
peerpick lpop hisp pov medage, id(fips5) focal(48479) k(10) strata(metro) outcome(unins) replace nodisplay
tempfile m
peerpick compare, with(old) matches(`m'.dta, replace) nodisplay
matrix C = r(compare)
local ng = r(n_groups)
local nr = r(n_matches)
assert "`r(matches)'" != ""
capture peerpick compare, matches(`m'.dta) nodisplay
assert _rc == 602
capture peerpick compare, matches(`m'.dta, append) nodisplay
assert _rc == 198
peerpick compare, with(old) matches(`m'.csv, replace) nodisplay
gen byte isold = old
preserve
use `m'.dta, clear
assert _N == `nr'
assert pp_focal == "48479"
isid pp_groupno pp_peerno
isid pp_groupno fips5
forvalues i = 1/`ng' {
    qui count if pp_groupno == `i'
    assert r(N) == C[`i', 1]
    qui summ pp_weight if pp_groupno == `i'
    assert reldif(r(sum), 1) < 1e-9
    gen double x = pp_weight * pp_sddist^2
    qui summ x if pp_groupno == `i'
    assert reldif(sqrt(r(sum)), C[`i', 4]) < 1e-9
    replace x = pp_weight * pp_gap
    qui summ x if pp_groupno == `i'
    assert reldif(r(sum), C[`i', 7]) < 1e-6
    drop x
}
levelsof fips5 if pp_group == "old", local(o) clean
assert "`o'" == "48061 48141 48215"
import delimited using `m'.csv, clear
assert _N == `nr'
restore
assert isold == old

* ----------------------------------------------------------------------
* E. panels, the wide path, and the messages
use "`data'/us_states.dta", clear
peerpick, id(state) focal(TX) method(synth) time(year) outcome(ur) pre(2000 2010) nodisplay
assert strpos("`r(peer_names)'", "(") > 0
local kk = r(k)
local want `r(peers)'
peerpick peers
matrix T = r(table)
assert rowsof(T) == `kk' & "`r(peers)'" == "`want'"
mata: assert(abs(sum(st_matrix("T")[., 2]) - 1) < 1e-9)
peerpick, id(state) focal(TX) method(trajectory) time(year) outcome(ur) pre(2000 2010) k(6) replace nodisplay
peerpick peers, nodisplay
assert rowsof(r(table)) == 6
qui keep if inrange(year, 2000, 2010) | year == 2024
keep state year ur pcpi
qui reshape wide ur pcpi, i(state) j(year)
gen double lpc = ln(pcpi2010)
peerpick lpc, id(state) focal(TX) path(ur200? ur2010) outcome(ur2024) k(8) nodisplay
peerpick compare, grid keep nodisplay
qui summ pp_w_synth
assert reldif(r(sum), 1) < 1e-6
peerpick compare, grid
* a score the factors predict perfectly is named as the reason
sysuse auto, clear
gen byte dear = price > 6000
peerpick mpg price weight, id(make) focal("Volvo 260") k(5) nodisplay
peerpick compare, group(dear) nodisplay
assert strpos(`"`r(not_run)'"', "pscore: the logit of dear could not be fit") > 0
* no call to replay
global PEERPICK_last ""
capture peerpick peers
assert _rc == 301

log close
di as res "peerpick_test08: passed"
