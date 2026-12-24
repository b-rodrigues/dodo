* peerpick_test04_v020.do -- what 0.2.0 added: covariance(), path() and pathweight(),
* trajectory with factors, support, constant and collinear factors, shortfall,
* stability with a path, and the subcommands' skip counts.  Every distance is
* checked against a hand computation.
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
log using peerpick_test04_v020.log, replace text
which peerpick

* ----------------------------------------------------------------------
* A. the auto data: the peers peermatch 0.2.1 found, at the same distances
* ----------------------------------------------------------------------
sysuse auto, clear
peerpick mpg price weight, id(make) focal("Volvo 260") k(3)
assert r(k) == 3 & r(k_asked) == 3
assert r(N) == 74 & r(N_scope) == 74 & r(N_pool) == 73
assert "`r(covariance)'" == "sample"
local pk : word 1 of `r(peers)'
* the three peermatch twins, by name and by distance
assert pp_rank == 1 if make == "Peugeot 604"
assert pp_rank == 2 if make == "Linc. Versailles"
assert pp_rank == 3 if make == "Audi 5000"
summ pp_dist if make == "Peugeot 604", meanonly
assert reldif(r(mean), .5684520591) < 1e-7
summ pp_dist if make == "Audi 5000", meanonly
assert reldif(r(mean), 1.012689029) < 1e-7
* every candidate now keeps its distance; ranks go to the peers only
count if pp_dist < .
assert r(N) == 73
count if pp_rank < .
assert r(N) == 3
* support: the third peer against the median candidate
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) replace nodisplay
local kth = r(kth_dist)
local med = r(median_dist)
summ pp_dist if pp_peer == 1, meanonly
assert reldif(`kth', r(max)) < 1e-12
summ pp_dist if inlist(pp_status, 2, 3), detail
assert reldif(`med', r(p50)) < 1e-12
assert !strpos("`r(checks)'", "support")

* hand Mahalanobis with the sample covariance
mata:
X = st_data(., ("mpg", "price", "weight"))
f = X[selectindex(st_sdata(., "make") :== "Volvo 260"), .]
Si = invsym(variance(X))
j = selectindex(st_sdata(., "make") :== "Audi 5000")
st_numscalar("dh", sqrt((X[j, .] - f) * Si * (X[j, .] - f)'))
end
summ pp_dist if make == "Audi 5000", meanonly
assert reldif(r(mean), scalar(dh)) < 1e-10

* ----------------------------------------------------------------------
* B. covariance(sample) versus covariance(pool) under strata()
* ----------------------------------------------------------------------
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) strata(foreign) replace nodisplay
assert r(N_pool) == 21 & r(N_stratum) == 52
gen double d_sample = pp_dist
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) strata(foreign) covariance(pool) replace nodisplay
assert "`r(covariance)'" == "pool"
gen double d_pool = pp_dist
mata:
X = st_data(., ("mpg", "price", "weight"))
fo = st_data(., "foreign")
f = X[selectindex(st_sdata(., "make") :== "Volvo 260"), .]
Ss = invsym(variance(X))
Sp = invsym(variance(select(X, fo :== 1)))
j = selectindex(st_sdata(., "make") :== "BMW 320i")
st_numscalar("ds", sqrt((X[j, .] - f) * Ss * (X[j, .] - f)'))
st_numscalar("dp", sqrt((X[j, .] - f) * Sp * (X[j, .] - f)'))
end
summ d_sample if make == "BMW 320i", meanonly
assert reldif(r(mean), scalar(ds)) < 1e-10
summ d_pool if make == "BMW 320i", meanonly
assert reldif(r(mean), scalar(dp)) < 1e-10
assert abs(scalar(ds) - scalar(dp)) > 1e-6
* without strata() the two coincide
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) replace nodisplay
local s1 `"`r(peers)'"'
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) covariance(pool) replace nodisplay
assert `"`r(peers)'"' == `"`s1'"'
capture noisily peerpick mpg price, id(make) focal("Volvo 260") covariance(within) replace
assert _rc == 198
* standardized Euclidean uses the sample SD
peerpick mpg price, id(make) focal("Volvo 260") k(2) distance(euclidean) replace nodisplay
summ mpg
local sm = r(sd)
summ price
local sp = r(sd)
summ mpg if make == "Volvo 260", meanonly
local fm = r(mean)
summ price if make == "Volvo 260", meanonly
local fp = r(mean)
gen double dz = sqrt(((mpg - `fm') / `sm')^2 + ((price - `fp') / `sp')^2)
assert reldif(pp_dist, dz) < 1e-10 if pp_dist < .
drop d_sample d_pool dz

* ----------------------------------------------------------------------
* C. constant and collinear factors are named, not silently used
* ----------------------------------------------------------------------
gen konst = 5
peerpick mpg price konst, id(make) focal("Volvo 260") k(3) distance(euclidean) replace nodisplay
assert strpos("`r(checks)'", "collinear")
assert strpos(`"`r(checks_text)'"', "konst")
local p_k `"`r(peers)'"'
peerpick mpg price, id(make) focal("Volvo 260") k(3) distance(euclidean) replace nodisplay
assert `"`r(peers)'"' == `"`p_k'"'
gen double wcopy = 2 * weight
peerpick mpg price weight wcopy, id(make) focal("Volvo 260") k(3) replace nodisplay
assert strpos("`r(checks)'", "collinear")
local p_c `"`r(peers)'"'
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) replace nodisplay
assert `"`r(peers)'"' == `"`p_c'"'
drop konst wcopy

* ----------------------------------------------------------------------
* D. shortfall and support flags
* ----------------------------------------------------------------------
peerpick mpg price weight, id(make) focal("Volvo 260") k(5) caliper(0.95) replace nodisplay
assert r(k) == 2 & r(k_asked) == 5
assert strpos("`r(checks)'", "shortfall")
assert strpos(`"`r(note)'"', "nearest candidate")
assert r(pruned_distance) == 71
count if pp_status == 9
assert r(N) == 71
peerpick mpg price weight, id(make) focal("Volvo 260") k(50) replace nodisplay
assert strpos("`r(checks)'", "support")
assert r(kth_dist) > r(median_dist)
capture noisily peerpick mpg price weight, id(make) focal("Volvo 260") caliper(0) replace
assert _rc == 198
capture noisily peerpick mpg price weight, id(make) focal("Volvo 260") caliper(-3) replace
assert _rc == 198

* ----------------------------------------------------------------------
* E. path(): covariates plus the pre-period outcome path (wide data)
* ----------------------------------------------------------------------
clear
set seed 20261220
set obs 40
gen str4 uid = "s" + string(_n)
gen size = rnormal(10, 2)
gen poor = runiform()
forvalues t = 2015/2019 {
    gen y`t' = 3 + 0.4 * (`t' - 2015) * poor + rnormal(0, 0.5)
}
gen rural = mod(_n, 2)
peerpick size poor, id(uid) focal("s1") k(3) path(y2015 y2016 y2017 y2018 y2019) replace
assert "`r(path)'" == "y2015 y2016 y2017 y2018 y2019"
assert r(pathweight) == 1
assert rowsof(r(balance)) == 7
gen double dw = pp_dist
peerpick size poor, id(uid) focal("s1") k(3) path(y2015 y2016 y2017 y2018 y2019) pathweight(4) growth replace nodisplay
gen double dw4 = pp_dist
mata:
X = st_data(., ("size", "poor"))
P = st_data(., ("y2015", "y2016", "y2017", "y2018", "y2019"))
Si = invsym(variance(X))
sdp = sqrt(diagonal(variance(P)))'
G = P :- P[., 1]
sdg = sqrt(diagonal(variance(G)))'
for (j = 1; j <= cols(sdg); j++) if (sdg[j] == 0) sdg[j] = 1
dc = J(rows(X), 1, .); dp = dc; dg = dc
for (i = 1; i <= rows(X); i++) {
    dc[i] = (X[i, .] - X[1, .]) * Si * (X[i, .] - X[1, .])'
    dp[i] = rowsum(((P[i, .] - P[1, .]) :/ sdp) :^ 2)
    dg[i] = rowsum(((G[i, .] - G[1, .]) :/ sdg) :^ 2)
}
st_store(., st_addvar("double", "dh1"), sqrt(dc + dp))
st_store(., st_addvar("double", "dh4"), sqrt(dc + 4 * dg))
end
assert reldif(dw, dh1) < 1e-9 if _n > 1
assert reldif(dw4, dh4) < 1e-9 if _n > 1
* path only (no factors)
peerpick, id(uid) focal("s1") k(3) path(y2015 y2016 y2017 y2018 y2019) replace nodisplay
assert "`r(factors)'" == ""
assert r(k) == 3
capture noisily peerpick, id(uid) focal("s1") k(3) replace
assert _rc == 198
capture noisily peerpick size, id(uid) focal("s1") method(cem) path(y2015 y2016) replace
assert _rc == 198
capture noisily peerpick size, id(uid) focal("s1") path(y2015 y2016) pathweight(0) replace
assert _rc == 198

* stability with a path: drop each factor, then each block
peerpick size poor, id(uid) focal("s1") k(3) path(y2015 y2016 y2017 y2018 y2019) replace nodisplay
local base `"`r(peers)'"'
peerpick stability
matrix F = r(dropfactor)
local rn : rownames F
assert "`rn'" == "size poor covariates_only path_only"
assert r(n_failed) == 0
assert colsof(F) == 4
* the shared column counts the peers in common with the base set
peerpick size poor, id(uid) focal("s1") k(3) replace nodisplay
local cov `"`r(peers)'"'
local inter : list base & cov
assert F[3, 4] == `: word count `inter''

* ----------------------------------------------------------------------
* F. method(trajectory) with factors equals knn with path() on wide data
* ----------------------------------------------------------------------
peerpick size poor, id(uid) focal("s1") k(3) path(y2015 y2016 y2017 y2018 y2019) pathweight(2) replace nodisplay
local wide `"`r(peers)'"'
matrix Bwide = r(balance)
gen double dwide = pp_dist
keep uid size poor rural y2015-y2019 dwide
reshape long y, i(uid) j(year)
peerpick size poor, id(uid) focal("s1") k(3) method(trajectory) time(year) outcome(y) pre(2015 2019) pathweight(2) replace nodisplay
assert `"`r(peers)'"' == `"`wide'"'
assert reldif(pp_dist, dwide) < 1e-9 if pp_status != 1
* the balance table lists the factors, then the outcome at each pre period,
* with the same rows and numbers as knn with path() on the wide data
matrix Btraj = r(balance)
assert "`: rownames Btraj'" == "size poor y2015 y2016 y2017 y2018 y2019"
assert "`: rownames Btraj'" == "`: rownames Bwide'"
assert mreldif(Btraj, Bwide) < 1e-9
bysort uid (year): assert pp_status == pp_status[1]
bysort uid (year): assert pp_dist == pp_dist[1]
* the factors are read at the last pre period
replace size = size + 100 if year < 2019
peerpick size poor, id(uid) focal("s1") k(3) method(trajectory) time(year) outcome(y) pre(2015 2019) pathweight(2) replace nodisplay
assert `"`r(peers)'"' == `"`wide'"'
peerpick stability, nodisplay
matrix F = r(dropfactor)
local rn : rownames F
assert "`rn'" == "size poor covariates_only path_only"
* covariates_only on a trajectory: the factors at the last pre period alone
peerpick size poor if year == 2019, id(uid) focal("s1") k(3) replace nodisplay
local fo `"`r(peers)'"'
local inter : list wide & fo
assert F[3, 4] == `: word count `inter''
* id need be unique only within if/in; duplicates inside it still stop
capture noisily peerpick size poor if year >= 2018, id(uid) focal("s1") k(3) replace nodisplay
assert _rc == 459

* ----------------------------------------------------------------------
* G. Webb County: the 0.1.3 numbers come back with covariance(pool)
* ----------------------------------------------------------------------
use "`data'/tx_counties.dta", clear
peerpick pov lpop hisp medage, id(fips5) focal(48479) name(county_name) strata(metro) k(10) outcome(unins) covariance(pool)
local gpool = r(gap)
assert abs(r(gap) - 6.8) < 0.05
peerpick pov lpop hisp medage, id(fips5) focal(48479) name(county_name) strata(metro) k(10) outcome(unins) replace
di as res "Webb gap, sample covariance (0.2.0 default) = " %6.3f r(gap) " [" %6.3f r(lb) ", " %6.3f r(ub) "]"
di as res "Webb gap, pool covariance (0.1.3)            = " %6.3f `gpool'
assert r(N_pool) > 50
assert r(pruned_missing) == 1
assert strpos(`"`r(prune_text)'"', "unins 1")
assert r(N_scope) == 254 & r(N) == 253

* spec and stability report the runs they skip
peerpick spec, k(5 10) dropone nodisplay
assert r(n_failed) == 0
assert r(n_spec) == 10
peerpick placebo, nodisplay
assert r(n_failed) >= 0 & r(n_placebo) > 50

* ----------------------------------------------------------------------
* H. the subcommands replay only on the data of the last call
* ----------------------------------------------------------------------
sysuse auto, clear
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) outcome(rep78) nodisplay
* sorting, new variables, and changes to variables the call does not name are fine
sort price
gen junk = runiform()
replace length = length + 1
peerpick stability, nodisplay
assert r(n_failed) == 0
* changing a variable the call names stops the replay
replace mpg = mpg + 1 in 1
capture noisily peerpick stability, nodisplay
assert _rc == 459
replace mpg = mpg - 1 in 1
peerpick stability, nodisplay
* so does dropping one
drop weight
capture noisily peerpick spec, k(2 3) nodisplay
assert _rc == 459
* and loading other data
sysuse nlsw88, clear
capture noisily peerpick placebo, nodisplay
assert _rc == 459

di as res "test04_v020: all checks passed"
log close
