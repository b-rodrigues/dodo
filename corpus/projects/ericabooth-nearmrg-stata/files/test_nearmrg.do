* test_nearmrg.do -- behavioral contract for nearmrg
* run: /usr/local/bin/stata-mp -b do test_nearmrg.do ; grep for ALL TESTS PASSED
clear all
adopath ++ "`c(pwd)'"
set varabbrev off

* --- (1) basic nearest match: genmatch(), distance(), payload merged -----
* using: x in {20,30,40} with payload y
clear
input x y
20 200
30 300
40 400
end
tempfile U
save "`U'"

clear
input id x
1 10
2 22
3 34
4 47
5 100
end
nearmrg using "`U'", nearvar(x) genmatch(gm) distance(d)
sort id
assert _N == 5
assert _merge == 3
assert x == 10  & gm == 20 & d == 10 & y == 200 if id == 1
assert x == 22  & gm == 20 & d == 2  & y == 200 if id == 2
assert x == 34  & gm == 30 & d == 4  & y == 300 if id == 3
assert x == 47  & gm == 40 & d == 7  & y == 400 if id == 4
assert x == 100 & gm == 40 & d == 60 & y == 400 if id == 5

* --- (2) distance ties: default takes lower, roundup takes higher --------
clear
input x
20
30
end
tempfile U2
save "`U2'"

clear
input id x
1 25
end
nearmrg using "`U2'", nearvar(x) genmatch(gm) nokeep
assert _N == 1 & gm == 20

clear
input id x
1 25
end
nearmrg using "`U2'", nearvar(x) genmatch(gm) roundup nokeep
assert _N == 1 & gm == 30

* --- (3) lower/upper: directional match, equal value counts, no-candidate
*         observations stay unmatched -------------------------------------
clear
input id x
1 25
2 15
3 20
end
nearmrg using "`U2'", nearvar(x) genmatch(gm) lower
assert gm == 20 & _merge == 3 if id == 1
assert mi(gm)   & _merge == 1 if id == 2
assert gm == 20 & _merge == 3 if id == 3

clear
input id x
1 25
2 35
3 30
end
nearmrg using "`U2'", nearvar(x) genmatch(gm) upper
assert gm == 30 & _merge == 3 if id == 1
assert mi(gm)   & _merge == 1 if id == 2
assert gm == 30 & _merge == 3 if id == 3

* --- (4) limit(): blocks matches beyond the cap, boundary is inclusive ---
clear
input id x
1 22
2 50
3 25
end
nearmrg using "`U2'", nearvar(x) genmatch(gm) limit(5)
assert gm == 20 & _merge == 3 if id == 1
assert mi(gm)   & _merge == 1 if id == 2
assert gm == 20 & _merge == 3 if id == 3

* --- (5) two-name form nearvar(master_var=using_var) ---------------------
clear
input z y
20 200
30 300
end
tempfile U3
save "`U3'"

clear
input id x
1 22
2 29
end
nearmrg using "`U3'", nearvar(x=z) genmatch(gm) nokeep
sort id
assert _N == 2
assert x == 22 & gm == 20 & y == 200 if id == 1
assert x == 29 & gm == 30 & y == 300 if id == 2

* spaces around the '=' are accepted
clear
input id x
1 22
end
nearmrg using "`U3'", nearvar(x = z) genmatch(gm) nokeep
assert gm == 20 & y == 200

* without genmatch(), the using-side nearvar is dropped from the result
clear
input id x
1 22
end
nearmrg using "`U3'", nearvar(x=z) nokeep
assert x == 22 & y == 200
capture confirm variable z
assert _rc != 0

* --- (6) exact-match varlist: nearest is found within group only ---------
clear
input g z
1 10
1 38
2 24
2 60
end
tempfile U4
save "`U4'"

clear
input id g x
1 1 25
2 2 25
end
nearmrg g using "`U4'", nearvar(x=z) genmatch(gm) nokeep
sort id
assert gm == 38 if id == 1
assert gm == 24 if id == 2

* --- (7) using filename with spaces, passed quoted -----------------------
local sdir "`c(tmpdir)'/nearmrg test dir"
capture mkdir "`sdir'"
clear
input x y
20 200
30 300
end
save "`sdir'/using data.dta", replace
clear
input id x
1 22
end
nearmrg using "`sdir'/using data.dta", nearvar(x) genmatch(gm) nokeep
assert _N == 1 & gm == 20 & y == 200
erase "`sdir'/using data.dta"

* --- (8) sthlp examples run clean -----------------------------------------
* Example 1
sysuse auto, clear
tempfile using
preserve
keep if _n <= 10
replace price = price + 10
save "`using'"
restore
nearmrg using "`using'", nearvar(price) genmatch(p_matched) distance(diff)
quietly count if _merge == 3
assert r(N) > 0
confirm numeric variable p_matched diff

* Example 2 (master reloaded; example 1 left _merge etc. in memory)
sysuse auto, clear
nearmrg foreign using "`using'", nearvar(price) limit(50)
quietly count if _merge == 3
assert r(N) > 0

* Example 3 (adapted: other_data.dta does not ship, so an equivalent
* file with event_date is built here; command form matches the sthlp)
clear
input event_date v
100 1
200 2
end
tempfile other
save "`other'"
clear
input id date
1 150
2 250
end
nearmrg using "`other'", nearvar(date = event_date) lower
sort id
assert v == 1 & _merge == 3 if id == 1
assert v == 2 & _merge == 3 if id == 2

* --- (9) missing nearvar values never match (v3.0.2) ----------------------
* master rows with ., .a in nearvar stay unmatched under default, lower, upper
clear
input k uv w
1 10 100
1 20 200
end
tempfile U9
save "`U9'"
clear
input id k mv
1 1 .
2 1 .a
3 1 12
4 1 18
end
tempfile M9
save "`M9'"
foreach dir in "" lower upper roundup {
    use "`M9'", clear
    nearmrg k using "`U9'", nearvar(mv=uv) genmatch(gm) distance(dd) keep(master match) `dir'
    sort id
    assert _N == 4
    assert mi(gm) & mi(dd) & mi(w) & _merge == 1 if inlist(id, 1, 2)
    assert _merge == 3 if inlist(id, 3, 4)
}

* using rows with a missing nearvar are never matched, and unmatched
* master rows (limit exceeded, no lower/upper candidate) do not merge onto them
clear
input x y
20 200
30 300
. 999
.a 998
end
tempfile U10
save "`U10'"

clear
input id x
1 22
2 90
end
nearmrg using "`U10'", nearvar(x) genmatch(gm) limit(5)
sort id
assert gm == 20 & y == 200 & _merge == 3 if id == 1
assert mi(gm) & mi(y) & _merge == 1 if id == 2
assert y != 999 & y != 998

clear
input id x
1 1000000
end
nearmrg using "`U10'", nearvar(x) genmatch(gm) upper
assert mi(gm) & mi(y) & _merge == 1 if id == 1

clear
input id x
1 22
2 32
3 42
end
nearmrg using "`U10'", nearvar(x) genmatch(gm) limit(3) nokeep
assert _N == 2
assert inlist(y, 200, 300)

* a master row with a missing nearvar is not matched to a missing-key using row
clear
input id x
1 .
2 .a
3 29
end
nearmrg using "`U10'", nearvar(x) genmatch(gm) keep(master match)
sort id
assert _N == 3
assert mi(y) & _merge == 1 if inlist(id, 1, 2)
assert gm == 30 & y == 300 & _merge == 3 if id == 3

* --- (10) v3.0.3: merge's generate()/nogenerate, failure leaves data intact,
*          master-row report -------------------------------------------------
clear
input x y
20 200
30 300
40 400
end
tempfile U11
save "`U11'"
clear
input id x
1 22
2 90
end
tempfile M11
save "`M11'"
nearmrg using "`U11'", nearvar(x) genmatch(gm) nogenerate
confirm variable gm y
capture confirm variable _merge
assert _rc != 0
use "`M11'", clear
nearmrg using "`U11'", nearvar(x) genmatch(gm) generate(mm) limit(5)
sort id
assert mm == 3 if id == 1
assert mm == 1 if id == 2
capture confirm variable _merge
assert _rc != 0
use "`M11'", clear
nearmrg using "`U11'", nearvar(x) genmatch(gm) limit(5) nokeep nogenerate
assert _N == 1 & gm == 20
* generate() and nogenerate together are refused before the data change
use "`M11'", clear
capture noisily nearmrg using "`U11'", nearvar(x) generate(mm) nogenerate
assert _rc == 198
cf _all using "`M11'"
* an existing _merge is refused before the data change
use "`M11'", clear
gen _merge = 1
capture noisily nearmrg using "`U11'", nearvar(x) genmatch(gm)
assert _rc == 110
drop _merge
cf _all using "`M11'"
* a merge failure (bad passthrough option, 1:1 uniqueness) restores the data
use "`M11'", clear
capture noisily nearmrg using "`U11'", nearvar(x) genmatch(gm) distance(dd) notanoption
assert _rc != 0
cf _all using "`M11'"
clear
input id x
1 22
2 23
end
tempfile M12
save "`M12'"
capture noisily nearmrg using "`U11'", nearvar(x) genmatch(gm) type(1:1)
assert _rc != 0
cf _all using "`M12'"
* the report counts master rows only
use "`M11'", clear
nearmrg using "`U11'", nearvar(x) limit(5)
assert _N == 4

di as res "ALL TESTS PASSED"
