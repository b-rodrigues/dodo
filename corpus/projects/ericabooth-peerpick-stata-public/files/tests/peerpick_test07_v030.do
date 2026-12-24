* peerpick_test07_v030.do -- what 0.3.0 added: the spread column, the distances
* of the peers' mean, a typical peer, and a typical candidate, the not_closer
* check, and peerpick compare, each against a hand computation or against the
* same method called on its own.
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
log using peerpick_test07_v030.log, replace text
which peerpick

* by hand: distances per factor from the weights in w, in SDs over all rows
* used by the call (samp), for the peers and for the candidates (cand)
capture program drop byhand
program define byhand, rclass
    syntax varlist, w(varname) samp(varname) cand(varname) focal(varname)
    local J : word count `varlist'
    local a 0
    local b 0
    local c 0
    foreach v of local varlist {
        qui summ `v' if `samp'
        local sd = r(sd)
        qui summ `v' if `focal', meanonly
        tempvar z z2
        qui gen double `z'  = (`v' - r(mean)) / `sd'
        qui gen double `z2' = `z'^2
        qui summ `z' [iw = `w'] if `w' > 0 & `w' < ., meanonly
        local a = `a' + r(mean)^2
        qui summ `z2' [iw = `w'] if `w' > 0 & `w' < ., meanonly
        local b = `b' + r(mean)
        qui summ `z2' if `cand', meanonly
        local c = `c' + r(mean)
        drop `z' `z2'
    }
    return scalar mean = sqrt(`a' / `J')
    return scalar peer = sqrt(`b' / `J')
    return scalar cand = sqrt(`c' / `J')
end

* ----------------------------------------------------------------------
* A. spread and the three distances, method by method, with a stratum
* ----------------------------------------------------------------------
use "`data'/tx_counties.dta", clear
destring fips5, replace
local X pov lpop hisp medage pct65 bach unemp
local id id(fips5) focal(48479) strata(metro) outcome(unins) replace nodisplay
gen byte foc = fips5 == 48479
foreach m in "method(knn) k(10)" "method(knn) k(10) distance(euclidean)" "method(cem) bins(2)" ///
    "method(pscore) group(border)" "method(predicted)" "method(cluster)" "method(entropy)" "method(typology) k(1)" {
    peerpick `X', `id' `m'
    local dm = r(dist_mean)
    local dp = r(dist_peer)
    local dc = r(dist_cand)
    local ck `r(checks)'
    local ess = r(ess)
    local np = r(N_pool)
    matrix B = r(balance)
    assert colsof(B) == 5
    assert "`: colnames B'" == "focal peers sample stddiff spread"
    gen byte samp = unins < .
    gen byte cand = metro == 1 & !foc & samp
    byhand `X', w(pp_w) samp(samp) cand(cand) focal(foc)
    assert reldif(`dm', r(mean)) < 1e-9
    assert reldif(`dp', r(peer)) < 1e-9
    assert reldif(`dc', r(cand)) < 1e-9
    * squared: a typical peer = the peers' mean plus the spread among the peers
    mata: B = st_matrix("B"); st_local("id2", strofreal(reldif(mean(B[., 4]:^2 + B[., 5]:^2), `dp'^2) < 1e-9))
    assert `id2' == 1
    * the check follows from the two distances
    local fire = (`dp' >= `dc') & (`ess' < `np' - 1e-6)
    assert `fire' == `: list posof "not_closer" in ck' > 0
    drop samp cand
}
* the propensity-score group for Webb County is one that the check catches
peerpick `X', `id' method(pscore) group(border)
assert strpos(" `r(checks)' ", " not_closer ") > 0
* the nearest neighbours pass, and a group of every candidate is not flagged
peerpick `X', `id' method(knn) k(10)
assert strpos(" `r(checks)' ", " not_closer ") == 0
peerpick `X', `id' method(knn) k(85)
assert r(dist_peer) == r(dist_cand) | reldif(r(dist_peer), r(dist_cand)) < 1e-12
assert strpos(" `r(checks)' ", " not_closer ") == 0
* one peer: no spread
peerpick `X', `id' method(knn) k(1)
matrix B = r(balance)
assert B[1, 5] == 0
assert reldif(r(dist_mean), r(dist_peer)) < 1e-12
* a constant factor is left out of the distances
gen byte one = 1
peerpick pov lpop, `id' k(5)
local d0 = r(dist_peer)
peerpick pov lpop one, `id' k(5)
assert reldif(r(dist_peer), `d0') < 1e-12
drop one
* no factors: nothing to measure
peerpick, id(fips5) focal(48479) method(typology) strata(metro) replace nodisplay
assert r(dist_peer) == . & r(dist_mean) == . & r(dist_cand) == .

* ----------------------------------------------------------------------
* B. compare: every row equals the same method called on its own
* ----------------------------------------------------------------------
peerpick `X', id(fips5) focal(48479) name(county_name) strata(metro) outcome(unins) k(10) replace nodisplay
local bp `r(peers)'
gen double prior0 = unins + mod(fips5, 7)
gen byte oldlist = inlist(fips5, 48141, 48061, 48215)
gen double wts = cond(fips5 == 48141, 3, cond(fips5 == 48061, 1, 0))
gen byte pp_keep = pp_peer
gen double pp_keepw = pp_w
set seed 4021
local rng0 = c(rngstate)
gen long ord0 = _n
order _all, alphabetic
qui datasignature
local sig0 `r(datasignature)'
peerpick compare, bins(2) group(border) prior(prior0) with(oldlist wts) balance
return list
assert c(rngstate) == "`rng0'"
assert ord0 == _n
assert pp_keep == pp_peer
assert pp_keepw == pp_w
matrix C = r(compare)
matrix SD = r(stddiff)
assert "`: rownames SD'" == "`X'"
assert "`: colnames SD'" == "`: rownames C'"
local rn : rownames C
assert "`rn'" == "base euclidean cem pscore predicted cluster oldlist wts all_candidates"
assert r(n_groups) == 8
assert r(n_votes) == 6
local common `r(common)'
assert strpos(`"`r(not_run)'"', "entropy: no weights") > 0
assert strpos(`"`r(not_run)'"', "synth: needs two or more path() columns") > 0
local wf `r(worst_factor)'
assert `: word count `wf'' == 9
gen int v0 = pp_votes
* the data are as they were, apart from the vote count
* (the rerun of the call puts its five variables at the end, as spec does)
drop pp_votes v0
order _all, alphabetic
qui datasignature
assert "`r(datasignature)'" == "`sig0'"
peerpick compare, bins(2) group(border) prior(prior0) with(oldlist wts) nodisplay
assert mreldif(C, r(compare)) < 1e-12
gen int v0 = pp_votes
* a second run replaces its own variable
peerpick compare, bins(2) group(border) prior(prior0) with(oldlist wts) nodisplay
assert v0 == pp_votes
drop pp_keep pp_keepw
assert C[1, 6] == 1
gen byte samp = unins < .
gen byte cand = metro == 1 & !foc & samp
gen int vh = 0
gen double w1 = 0
local i 0
foreach m in "method(knn)" "method(knn) distance(euclidean)" "method(cem) bins(2)" "method(pscore) group(border)" ///
    "method(predicted)" "method(cluster)" "method(list) peers(48141 48061 48215)" "wts" "method(knn) k(85)" {
    local ++i
    local kk = cond(strpos("`m'", "k(85)"), "", "k(10)")
    if "`m'" == "wts" qui replace w1 = wts
    else {
        local y = cond("`m'" == "method(predicted)", "prior0", "unins")
        peerpick `X', id(fips5) focal(48479) strata(metro) outcome(`y') `kk' `m' replace nodisplay
        assert C[`i', 1] == r(k)
        assert reldif(C[`i', 2], r(ess)) < 1e-9
        assert reldif(C[`i', 3], r(dist_mean)) < 1e-9
        assert reldif(C[`i', 4], r(dist_peer)) < 1e-9
        assert reldif(abs(C[`i', 5]), r(max_stddiff)) < 1e-9
        if "`y'" == "unins" {
            assert reldif(C[`i', 7], r(gap)) < 1e-9
            assert reldif(C[`i', 8], r(lb)) < 1e-9
            assert reldif(C[`i', 9], r(ub)) < 1e-9
        }
        local cur `r(peers)'
        local in : list bp & cur
        local un : list bp | cur
        assert reldif(C[`i', 6], `: word count `in'' / `: word count `un'') < 1e-9
        * the worst factor is the one with the largest standardized difference
        matrix B = r(balance)
        local v : word `i' of `wf'
        assert reldif(B[rownumb(B, "`v'"), 4], C[`i', 5]) < 1e-9
        * every standardized difference matches the call's own balance table
        matrix E = B[1..., 4] - SD[1..., `i']
        mata: assert(max(abs(st_matrix("E"))) < 1e-9)
        qui replace w1 = cond(pp_peer == 1, pp_w, 0)
        if `i' <= 6 qui replace vh = vh + (pp_peer == 1)
    }
    * distances and the gap from the weights themselves
    byhand `X', w(w1) samp(samp) cand(cand) focal(foc)
    assert reldif(C[`i', 3], r(mean)) < 1e-9
    assert reldif(C[`i', 4], r(peer)) < 1e-9
    qui summ unins [aw = w1] if w1 > 0
    local m1 = r(mean)
    qui summ unins if foc, meanonly
    assert reldif(C[`i', 7], r(mean) - `m1') < 1e-9
}
* votes: how many of the six method runs picked each unit
assert v0 == vh if samp
assert v0 == . if !samp
* r(common): the units picked by at least half of the runs, most votes first
local hc ""
gsort -vh fips5
forvalues j = 1/`=_N' {
    if vh[`j'] >= 3 & samp[`j'] local hc `hc' `=fips5[`j']'
}
assert "`hc'" == "`common'"
* and it can go straight back in as a list
peerpick `X', id(fips5) focal(48479) method(list) peers(`common') outcome(unins) replace nodisplay
assert r(k) == `: word count `common''

* ----------------------------------------------------------------------
* C. path() columns: growth, factors with the path, and synthetic control
* ----------------------------------------------------------------------
use "`data'/us_states.dta", clear
keep state year ur pcpi
reshape wide ur pcpi, i(state) j(year)
gen double lpc = ln(pcpi2010)
gen byte foc = state == "TX"
* the panel calls, for the weights and the peers they give
preserve
use "`data'/us_states.dta", clear
peerpick, id(state) focal(TX) method(synth) time(year) outcome(ur) pre(2000 2010) nodisplay
qui keep if pp_peer == 1 & year == 2010
keep state pp_w
rename pp_w wsynth
tempfile ws
qui save `ws'
use "`data'/us_states.dta", clear
peerpick, id(state) focal(TX) method(trajectory) time(year) outcome(ur) pre(2000 2010) growth k(10) nodisplay
qui keep if pp_peer == 1 & year == 2010
keep state pp_w
rename pp_w wgrow
tempfile wg
qui save `wg'
restore
qui merge 1:1 state using `ws', nogen
qui merge 1:1 state using `wg', nogen
qui replace wsynth = 0 if wsynth >= .
qui replace wgrow = 0 if wgrow >= .
sort state
* reshape puts pcpi2000 between ur2000 and ur2001, so the path is named by pattern
peerpick lpc, id(state) focal(TX) path(ur200? ur2010) outcome(ur2024) k(10) nodisplay
local bp `r(peers)'
local bd = r(dist_peer)
peerpick compare, with(wsynth wgrow)
matrix C = r(compare)
assert "`: rownames C'" == "base knn euclidean cem predicted cluster path growth synth wsynth wgrow all_candidates" | ///
    "`: rownames C'" == "base knn euclidean cem predicted cluster entropy path growth synth wsynth wgrow all_candidates"
assert strpos("`r(not_run)'", "pscore: needs group()") > 0
assert reldif(C[1, 4], `bd') < 1e-9
* votes: the call, knn, euclidean, cem, predicted, cluster, path, growth; not entropy,
* synth, or the with() groups
assert r(n_votes) == 8
* synth and growth on the wide columns give the groups of the panel methods
forvalues j = 1/9 {
    assert reldif(C[rownumb(C, "synth"), `j'], C[rownumb(C, "wsynth"), `j']) < 1e-5
    assert reldif(C[rownumb(C, "growth"), `j'], C[rownumb(C, "wgrow"), `j']) < 1e-9
}
* predicted used the last path() column as the earlier outcome
peerpick lpc, id(state) focal(TX) method(predicted) outcome(ur2010) k(10) replace nodisplay
qui summ ur2024 if pp_peer == 1, meanonly
local m1 = r(mean)
qui summ ur2024 if foc, meanonly
assert reldif(C[rownumb(C, "predicted"), 7], r(mean) - `m1') < 1e-6
* entropy with a focal unit inside the candidates' range is kept, with a mean of zero
peerpick lpc ur2010, id(state) focal(TX) k(10) replace nodisplay
peerpick compare, methods(entropy path)
matrix C = r(compare)
assert "`: rownames C'" == "base entropy all_candidates"
assert C[2, 3] < 1e-5 & C[2, 4] > .05
assert reldif(C[2, 1], 50) < 1e-12 & C[2, 2] < 50
* without outcome() there is no gap
assert C[1, 7] == . & C[3, 7] == .
capture confirm scalar r(gap_min)
assert _rc

* ----------------------------------------------------------------------
* D. what compare refuses, string ids, and graphs that keep r()
* ----------------------------------------------------------------------
capture noisily peerpick compare, methods(foo)
assert _rc == 198
gen double neg = -1
capture noisily peerpick compare, with(neg)
assert _rc == 198
drop pp_votes
gen byte pp_votes = 1
capture noisily peerpick compare
assert _rc == 110
assert pp_votes == 1
drop pp_votes
gen byte none = 0
peerpick compare, with(none) nodisplay
assert strpos("`r(not_run)'", "none: no candidate has a positive value") > 0
peerpick, id(state) focal(TX) method(list) peers(CA FL NY) replace nodisplay
capture noisily peerpick compare
assert _rc == 198
use "`data'/us_states.dta", clear
peerpick, id(state) focal(TX) method(synth) time(year) outcome(ur) pre(2000 2010) nodisplay
capture noisily peerpick compare
assert _rc == 198
* ids with spaces
sysuse auto, clear
gen byte dear = price > 6000
peerpick mpg price weight, id(make) focal("Volvo 260") k(5) outcome(length) nodisplay
peerpick compare, prior(turn) graph saving(test07_gap, replace)
assert strpos(`"`r(not_run)'"', "pscore: needs group()") > 0
matrix C = r(compare)
assert rowsof(C) == r(n_groups) + 1
local common `"`r(common)'"'
qui count if pp_votes >= max(2, ceil(r(n_votes) / 2)) & pp_votes < .
assert `: word count `common'' == r(N)
if `"`common'"' != "" {
    peerpick mpg price weight, id(make) focal("Volvo 260") method(list) peers(`common') replace nodisplay
    assert r(k) == `: word count `common''
}
peerpick mpg price weight, id(make) focal("Volvo 260") k(5) replace nodisplay
peerpick compare, graph saving(test07_similar, replace)
assert r(n_groups) >= 3
graph export test07_similar.png, replace width(1600)
* the other subcommands still replay the call after compare
peerpick stability, nodisplay
* a rule and an exclusion in the call hold for every run
gen byte bad = mpg < 14
peerpick mpg price weight, id(make) focal("Volvo 260") k(5) prune(flag(bad)) exclude("Audi 5000") replace nodisplay
peerpick compare, methods(knn euclidean cluster entropy) nodisplay
assert pp_votes == . if bad
assert pp_votes == . if make == "Audi 5000"
assert pp_votes < . if !bad & make != "Audi 5000"

log close
di as res "peerpick_test07: passed"
