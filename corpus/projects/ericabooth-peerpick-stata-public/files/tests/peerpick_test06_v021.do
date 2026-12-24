* peerpick_test06_v021.do -- what 0.2.1 changed: caliper() in every method that
* keeps the k nearest and the errors in the methods that do not, the
* weights_unused check, a ledger file that is the same on every run, the
* random-number state, weights() in the drop-one-factor runs, if/in with panel
* methods, and the specification curve.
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
log using peerpick_test06_v021.log, replace text
which peerpick

* ----------------------------------------------------------------------
* A. cross-section methods: the call without a caliper gives each
*    candidate's distance; with caliper(c) the peers must be the nearest k
*    among the candidates at or below c, and the rest get status 9
* ----------------------------------------------------------------------
sysuse auto, clear
gen byte big = weight > 3000
gen byte dear = price > 6000
local id id(make) focal("Volvo 260") outcome(length)
local c_knn       mpg price weight, `id' method(knn) k(8)
local c_cem       mpg price, `id' method(cem) bins(2) k(8)
local c_typology  mpg price weight, `id' method(typology) strata(big) k(8)
local c_pscore    mpg weight, `id' method(pscore) group(dear) k(8)
local c_predicted mpg price weight, `id' method(predicted) k(8)
foreach m in knn cem typology pscore predicted {
    foreach d in mahalanobis euclidean {
        peerpick `c_`m'' distance(`d') replace nodisplay
        local kth = r(kth_dist)
        qui gen double d0 = pp_dist
        qui gen byte s0 = pp_status
        qui summ d0 if inlist(s0, 2, 3), detail
        * a caliper between the nearest candidate and the eighth peer
        qui summ d0 if s0 == 2
        local c = (r(min) + r(max)) / 2
        assert `c' < `kth'
        qui count if inlist(s0, 2, 3) & d0 <= `c'
        local in = r(N)
        qui count if inlist(s0, 2, 3) & d0 > `c'
        local out = r(N)
        assert `in' >= 1 & `in' < 8 & `out' > 0
        peerpick `c_`m'' distance(`d') caliper(`c') replace nodisplay
        assert r(k) == `in'
        assert r(pruned_distance) == `out'
        assert pp_dist == d0 if inlist(s0, 2, 3)
        assert pp_status == 2 if inlist(s0, 2, 3) & d0 <= `c'
        assert pp_status == 9 if inlist(s0, 2, 3) & d0 > `c'
        assert pp_status == s0 if !inlist(s0, 2, 3)
        assert strpos(`"`r(note)'"', "caliper(") > 0
        assert strpos("`r(checks)'", "shortfall") > 0
        * a caliper beyond every candidate changes nothing
        peerpick `c_`m'' distance(`d') caliper(1e9) replace nodisplay
        assert r(pruned_distance) == 0
        assert pp_status == s0
        * a caliper below the nearest candidate leaves no peers
        qui summ d0 if inlist(s0, 2, 3)
        if r(min) > 0 {
            capture peerpick `c_`m'' distance(`d') caliper(`=r(min)/2') replace nodisplay
            assert _rc == 2000
        }
        drop d0 s0
    }
    di as res "caliper() in method(`m'): correct"
}

* ----------------------------------------------------------------------
* B. trajectory: levels, growth, and with factors
* ----------------------------------------------------------------------
use "`data'/tx_county_panel.dta", clear
foreach o in "" "growth" {
    peerpick, id(fips5) focal(48479) method(trajectory) time(year) outcome(pov) pre(2010 2015) k(8) `o' replace nodisplay
    qui gen double d0 = pp_dist
    qui gen byte s0 = pp_status
    bysort fips5 (year): gen byte one = _n == 1
    qui summ d0 if s0 == 2 & one
    local c = (r(min) + r(max)) / 2
    qui count if one & inlist(s0, 2, 3) & d0 <= `c'
    local in = r(N)
    qui count if one & inlist(s0, 2, 3) & d0 > `c'
    local out = r(N)
    assert `in' >= 1 & `in' < 8
    peerpick, id(fips5) focal(48479) method(trajectory) time(year) outcome(pov) pre(2010 2015) k(8) `o' caliper(`c') replace nodisplay
    assert r(k) == `in'
    assert r(pruned_distance) == `out'
    assert pp_status == 2 if inlist(s0, 2, 3) & d0 <= `c'
    assert pp_status == 9 if inlist(s0, 2, 3) & d0 > `c'
    * every row of a unit has the same status
    bysort fips5 (pp_status): assert pp_status[1] == pp_status[_N]
    * the subcommands replay the caliper
    peerpick stability, nodisplay
    peerpick spec, k(4 8) nodisplay
    drop d0 s0 one
}
* trajectory with a factor and knn with path() are the same distance, so the
* same caliper leaves the same peers
use "`data'/tx_county_panel.dta", clear
keep if inrange(year, 2010, 2015)
bysort fips5 (year): gen byte full = _N == 6
keep if full & pov < .
drop full
gen double f = mod(real(fips5), 97)
peerpick f, id(fips5) focal(48479) method(trajectory) time(year) outcome(pov) pre(2010 2015) k(8) replace nodisplay
local kth = r(kth_dist)
peerpick f, id(fips5) focal(48479) method(trajectory) time(year) outcome(pov) pre(2010 2015) k(8) caliper(`=.9*`kth'') replace nodisplay
local tr `r(peers)'
local ntr = r(k)
local ptr = r(pruned_distance)
assert `ntr' < 8
keep fips5 year pov f
reshape wide pov, i(fips5) j(year)
peerpick f, id(fips5) focal(48479) method(knn) path(pov2010-pov2015) k(8) caliper(`=.9*`kth'') replace nodisplay
assert "`r(peers)'" == "`tr'"
assert r(k) == `ntr'
assert r(pruned_distance) == `ptr'
di as res "caliper() in method(trajectory): correct"

* ----------------------------------------------------------------------
* C. methods that do not keep the k nearest refuse caliper()
* ----------------------------------------------------------------------
sysuse auto, clear
gen byte big = weight > 3000
foreach call in "mpg price weight, method(cluster) nclusters(3)" "mpg weight, method(entropy)" ///
    `"mpg weight, method(list) peers("Audi 5000" "BMW 320i")"' ", method(typology) strata(big)" ", method(cem) strata(big)" {
    capture peerpick `call' id(make) focal("Volvo 260") caliper(1) nodisplay
    assert _rc == 198
    capture drop pp_*
    peerpick `call' id(make) focal("Volvo 260") nodisplay
    drop pp_*
}
use "`data'/tx_county_panel.dta", clear
capture peerpick, id(fips5) focal(48479) method(synth) time(year) outcome(pov) pre(2010 2015) caliper(1) nodisplay
assert _rc == 198

* ----------------------------------------------------------------------
* D. weights() without a Euclidean distance on the factors is reported
* ----------------------------------------------------------------------
sysuse auto, clear
gen byte dear = price > 6000
peerpick mpg price weight, id(make) focal("Volvo 260") k(5) weights(3 1 1) nodisplay
assert strpos("`r(checks)'", "weights_unused") > 0
peerpick mpg price weight, id(make) focal("Volvo 260") k(5) weights(3 1 1) distance(euclidean) replace nodisplay
assert strpos("`r(checks)'", "weights_unused") == 0
peerpick mpg weight, id(make) focal("Volvo 260") method(pscore) group(dear) k(5) weights(3 1) distance(euclidean) replace nodisplay
assert strpos("`r(checks)'", "weights_unused") > 0
peerpick mpg price weight, id(make) focal("Volvo 260") k(5) replace nodisplay
assert strpos("`r(checks)'", "weights_unused") == 0

* ----------------------------------------------------------------------
* E. the ledger file is the same whatever the sort order of the data
* ----------------------------------------------------------------------
use "`data'/tx_counties.dta", clear
tempfile l1 l2
foreach j in 1 2 {
    set seed `j'
    gen double u = runiform()
    sort u
    drop u
    peerpick pov hisp medage, id(fips5) focal(48479) strata(metro) k(10) replace nodisplay ledger("`l`j''.dta", replace)
}
use "`l1'.dta", clear
cf _all using "`l2'.dta", all
erase "`l1'.dta"
erase "`l2'.dta"

* ----------------------------------------------------------------------
* F. no method changes the random-number state
* ----------------------------------------------------------------------
use "`data'/tx_counties.dta", clear
gen byte big = pop > 100000
local X pov hisp medage bach
set seed 20261221
local s0 = c(rngstate)
foreach m in knn cem cluster predicted entropy "pscore group(big)" "typology strata(metro)" {
    capture peerpick `X', id(fips5) focal(48479) method(`=word("`m'", 1)') `=word("`m'", 2)' outcome(unins) replace nodisplay
    assert _rc == 0
    assert c(rngstate) == "`s0'"
}

* ----------------------------------------------------------------------
* G. trajectory with factors stops when the focal unit is missing a factor
*    at the last pre period
* ----------------------------------------------------------------------
use "`data'/tx_county_panel.dta", clear
gen double lmhi = ln(mhi)
replace lmhi = . if fips5 == "48479" & year == 2019
capture peerpick lmhi, id(fips5) focal(48479) method(trajectory) time(year) outcome(pov) pre(2010 2019) k(8) nodisplay
assert _rc == 416
* a missing value in another year does not matter
replace lmhi = ln(mhi)
replace lmhi = . if fips5 == "48479" & year == 2012
peerpick lmhi, id(fips5) focal(48479) method(trajectory) time(year) outcome(pov) pre(2010 2019) k(8) nodisplay
assert r(k) == 8

* ----------------------------------------------------------------------
* H. panel methods: a call with if gives the same answer as the same call
*    after the other rows are dropped, and leaves those rows missing
* ----------------------------------------------------------------------
foreach m in trajectory synth {
    use "`data'/us_states.dta", clear
    local kopt = cond("`m'" == "trajectory", "k(6)", "")
    peerpick if year >= 2005, id(state) focal(TX) method(`m') time(year) outcome(ur) pre(2006 2015) `kopt' nodisplay
    local p1 `r(peers)'
    count if !missing(pp_peer) & year < 2005
    assert r(N) == 0
    count if !missing(pp_rank) & year < 2005
    assert r(N) == 0
    tempfile a
    keep if year >= 2005
    keep state year pp_*
    rename pp_* a_*
    save `a', replace
    use "`data'/us_states.dta", clear
    keep if year >= 2005
    peerpick, id(state) focal(TX) method(`m') time(year) outcome(ur) pre(2006 2015) `kopt' nodisplay
    assert "`r(peers)'" == "`p1'"
    merge 1:1 state year using `a', assert(match) nogen
    foreach v in peer w dist rank status {
        assert pp_`v' == a_`v'
    }
}

* ----------------------------------------------------------------------
* I. weights() is shortened with the factor list in the drop-one runs
* ----------------------------------------------------------------------
use "`data'/tx_counties.dta", clear
peerpick pov hisp medage, id(fips5) focal(48479) strata(metro) distance(euclidean) weights(3 2 1) k(10) outcome(unins) nodisplay
peerpick stability, nodisplay
assert r(n_failed) == 0
matrix D = r(dropfactor)
assert rowsof(D) == 3
peerpick pov medage, id(fips5) focal(48479) strata(metro) distance(euclidean) weights(3 1) k(10) outcome(unins) replace nodisplay
assert reldif(D[2, 1], r(gap)) < 1e-10

* ----------------------------------------------------------------------
* J. the specification curve: every run fails; nostrata and distance(all)
*    add rows only when they change the call
* ----------------------------------------------------------------------
peerpick pov hisp medage, id(fips5) focal(48479) strata(metro) k(5) caliper(1.5) outcome(unins) replace nodisplay
local base `r(peers)'
global PEERPICK_last : subinstr global PEERPICK_last "caliper(1.5)" "caliper(.0001)"
capture peerpick spec, k(5 10) nodisplay
assert _rc == 2000
peerpick pov hisp medage, id(fips5) focal(48479) k(10) outcome(unins) replace nodisplay
peerpick spec, k(5 10) nostrata nodisplay
assert r(n_spec) == 2
peerpick spec, k(5 10) distance(all) nodisplay
assert r(n_spec) == 4
peerpick pov hisp medage, id(fips5) focal(48479) strata(metro) k(10) outcome(unins) replace nodisplay
peerpick spec, k(5 10) nostrata nodisplay
assert r(n_spec) == 4
peerpick pov hisp medage, id(fips5) focal(48479) method(predicted) k(10) outcome(unins) replace nodisplay
peerpick spec, k(5 10) distance(all) nodisplay
assert r(n_spec) == 2

* ----------------------------------------------------------------------
* K. a caliper with one factor: dropping that factor fails and is counted
* ----------------------------------------------------------------------
peerpick pov, id(fips5) focal(48479) method(typology) strata(metro) k(5) caliper(2) outcome(unins) replace nodisplay
peerpick stability, nodisplay
assert r(n_failed) >= 1

* ----------------------------------------------------------------------
* L. a call that finds no peers leaves no variables behind
* ----------------------------------------------------------------------
drop pp_*
capture peerpick pov hisp medage, id(fips5) focal(48479) strata(metro) k(5) caliper(.0001) nodisplay
assert _rc == 2000
foreach v in peer w dist rank status {
    capture confirm variable pp_`v'
    assert _rc != 0
}
* the same when the method itself stops: no other unit in the focal unit's cell
capture peerpick lpop pov hisp medage bach unemp, id(fips5) focal(48479) method(cem) bins(8) k(5) nodisplay
assert _rc != 0
foreach v in peer w dist rank status {
    capture confirm variable pp_`v'
    assert _rc != 0
}

di as res "test06_v021: all checks passed"
log close
