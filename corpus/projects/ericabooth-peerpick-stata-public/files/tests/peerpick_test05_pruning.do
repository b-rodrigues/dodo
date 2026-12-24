* peerpick_test05_pruning.do -- the pruning rules, the status variable, the counts in
* r(), the checks, and the ledger file.  Each count is checked against a
* count made by hand.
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
log using peerpick_test05_pruning.log, replace text
which peerpick
tempfile scratchdir
* a tempfile name is unique, so two Stata sessions can run this file at once
local L "`scratchdir'_d"
mkdir "`L'"

* ----------------------------------------------------------------------
* A. missing values (always applied, counted by variable)
* ----------------------------------------------------------------------
sysuse auto, clear
replace price = . in 1/2
replace mpg = . in 3
peerpick mpg price weight, id(make) focal("Volvo 260") k(3)
assert r(pruned_missing) == 3
assert r(N_scope) == 74 & r(N) == 71
assert strpos(`"`r(prune_text)'"', "3 pruned for missing values (mpg 1, price 2)")
matrix P = r(prune)
assert P[rownumb(P, "missing"), 1] == 3
count if pp_status == 5
assert r(N) == 3
* the focal unit with a missing factor stops with r(416)
replace mpg = . if make == "Volvo 260"
capture noisily peerpick mpg price weight, id(make) focal("Volvo 260") k(3) replace
assert _rc == 416

* ----------------------------------------------------------------------
* B. size() and flag()
* ----------------------------------------------------------------------
sysuse auto, clear
count if weight < 2500 & make != "Volvo 260"
local nsmall = r(N)
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) prune(size(weight 2500))
assert r(pruned_size) == `nsmall'
assert "`r(prune_rules)'" == "size(weight 2500)"
count if pp_status == 6
assert r(N) == `nsmall'
assert weight < 2500 if pp_status == 6
assert pp_peer == . if pp_status == 6
* flag(): drop every unit with a nonzero flag, keep the focal unit
count if foreign == 1 & make != "Volvo 260"
local nfor = r(N)
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) prune(flag(foreign)) replace
assert r(pruned_flag) == `nfor'
assert strpos("`r(checks)'", "focal_flag")
assert foreign == 0 if pp_peer == 1
* two rules together, counted separately (size first)
count if weight < 2500 & make != "Volvo 260"
local a = r(N)
count if weight >= 2500 & foreign == 1 & make != "Volvo 260"
local b = r(N)
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) prune(size(weight 2500) flag(foreign)) replace
assert r(pruned_size) == `a' & r(pruned_flag) == `b'
assert r(N_pruned) == `a' + `b'
* parse errors
capture noisily peerpick mpg price, id(make) focal("Volvo 260") prune(nonsense) replace
assert _rc == 198
capture noisily peerpick mpg price, id(make) focal("Volvo 260") prune(size(weight)) replace
assert _rc == 198
capture noisily peerpick mpg price, id(make) focal("Volvo 260") prune(size(weight abc)) replace
assert _rc == 198
capture noisily peerpick mpg price, id(make) focal("Volvo 260") prune(outliers(2)) replace
assert _rc == 198
capture noisily peerpick mpg price, id(make) focal("Volvo 260") prune(flag(nosuchvar)) replace
assert _rc == 111

* ----------------------------------------------------------------------
* C. outliers: flagged by default, dropped on request (Hadi test)
* ----------------------------------------------------------------------
sysuse auto, clear
hadimvo mpg price weight, generate(h_out h_d) p(.05)
count if h_out == 1 & make != "Volvo 260"
local nh = r(N)
count if h_out == 1 & make == "Volvo 260"
local fh = r(N)
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) replace
assert r(n_outliers) == `nh'
assert r(pruned_outlier) == 0
assert strpos("`r(checks)'", "outliers")
if `fh' assert strpos("`r(checks)'", "focal_outlier")
local keep_peers `"`r(peers)'"'
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) prune(outliers) replace
assert r(pruned_outlier) == `nh'
assert `"`r(peers)'"' != `"`keep_peers'"'
count if pp_status == 7
assert r(N) == `nh'
assert h_out == 1 if pp_status == 7
drop h_out h_d
hadimvo mpg price weight, generate(h_out h_d) p(.01)
count if h_out == 1 & make != "Volvo 260"
local nh01 = r(N)
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) prune(outliers(.01)) replace
assert r(pruned_outlier) == `nh01'
assert "`r(prune_rules)'" == "outliers(.01)"
* nochecks skips the default outlier test (prune(outliers) still runs it)
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) nochecks replace
assert r(n_outliers) == 0
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) nochecks prune(outliers) replace
assert r(pruned_outlier) == `nh'
drop h_out h_d

* ----------------------------------------------------------------------
* D. strata, cells, caliper, exclusions: the status counts add up
* ----------------------------------------------------------------------
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) strata(foreign) caliper(2) replace
matrix S = r(status)
mata: st_numscalar("tot", sum(st_matrix("S")))
assert scalar(tot) == r(N_scope)
assert r(N_stratum) == 52
local pd = r(pruned_distance)
count if pp_status == 9
assert r(N) == `pd'
assert pp_dist > 2 if pp_status == 9
peerpick mpg price weight, id(make) focal("Volvo 260") method(cem) bins(2) replace
matrix S = r(status)
mata: st_numscalar("tot", sum(st_matrix("S")))
assert scalar(tot) == 74
assert r(N_cell) == S[rownumb(S, "cell"), 1]
assert r(N_cell) > 0
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) exclude("Audi 5000" "Peugeot 604") replace
assert r(N_excluded) == 2
assert pp_status == 10 if inlist(make, "Audi 5000", "Peugeot 604")
* every unit in scope gets a status; units outside if/in get none
peerpick mpg price weight if rep78 < ., id(make) focal("Volvo 260") k(3) replace
assert pp_status == . if rep78 == .
assert pp_status < . if rep78 < .
label list pp_status
local l7 : label pp_status 7
assert "`l7'" == "pruned: outlier"
* a custom prefix and replace
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) generate(zz)
confirm variable zz_status
capture noisily peerpick mpg price weight, id(make) focal("Volvo 260") k(3) generate(zz)
assert _rc == 110

* ----------------------------------------------------------------------
* E. checks: sparse pool, range, weights, entropy convergence
* ----------------------------------------------------------------------
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) strata(foreign) mincell(30) replace
assert strpos("`r(checks)'", "sparse")
peerpick mpg price weight, id(make) focal("Cad. Seville") k(3) replace
assert strpos("`r(checks)'", "range")
assert strpos(`"`r(checks_text)'"', "price")
use "`data'/tx_counties.dta", clear
peerpick pov lpop hisp medage, id(fips5) focal(48479) method(entropy) replace
assert r(converged) == 0
assert strpos("`r(checks)'", "noconverge")
peerpick pov lpop medage, id(fips5) focal(48355) method(entropy) replace
assert r(converged) == 1
assert !strpos("`r(checks)'", "noconverge")

* ----------------------------------------------------------------------
* F. panels: incomplete paths are pruned and named
* ----------------------------------------------------------------------
use "`data'/tx_county_panel.dta", clear
local y pov
quietly summarize year, meanonly
local t0 = r(min)
local t1 = `t0' + 4
* knock one year out of two counties
bysort fips5 (year): gen long _u = _n == 1
gen long _c = sum(_u)
replace `y' = . if inlist(_c, 5, 9) & year == `t0' + 2
drop _u _c
peerpick, id(fips5) focal(48479) method(trajectory) time(year) outcome(`y') pre(`t0' `t1') k(5)
assert r(pruned_missing) == 2
count if pp_status == 5 & year == `t0'
assert r(N) == 2
bysort fips5 (year): assert pp_status == pp_status[1]
capture noisily peerpick, id(fips5) focal(48479) method(trajectory) time(year) outcome(`y') pre(`t0' `t1') prune(outliers) replace
assert _rc == 198

* ----------------------------------------------------------------------
* G. the ledger file: one row per unit, the same counts as r(status)
* ----------------------------------------------------------------------
sysuse auto, clear
replace price = . in 1
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) prune(size(weight 2500)) ledger("`L'/led.dta")
matrix S = r(status)
local ledf `"`r(ledger)'"'
assert `"`ledf'"' == "`L'/led.dta"
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) prune(size(weight 2500)) ledger("`L'/led.csv", replace) replace
preserve
use "`L'/led.dta", clear
assert _N == 74
foreach c in 1 2 3 5 6 {
    count if pp_status == `c'
    assert r(N) == S[`c', 1]
}
assert pp_reason == "focal unit" if pp_status == 1
assert substr(pp_reason, 1, 5) == "size:" if pp_status == 6
assert substr(pp_reason, 1, 8) == "missing:" if pp_status == 5
assert pp_rules == "size(weight 2500)"
* the version the ledger names is that of the ado file that wrote it
qui findfile peerpick.ado
tempname fhv
file open `fhv' using `"`r(fn)'"', read text
file read `fhv' line
file close `fhv'
assert pp_version == "`: word 3 of `line''"
confirm variable pp_outlier pp_outlier_dist mpg price weight pp_status_text
import delimited using "`L'/led.csv", clear varnames(1)
assert _N == 74
* the csv carries the numeric codes (the words are in pp_status_text)
confirm numeric variable pp_status
foreach c in 1 2 3 5 6 {
    count if pp_status == `c'
    assert r(N) == S[`c', 1]
}
assert pp_status_text == "peer" if pp_status == 2
assert pp_factors == "mpg price weight"
restore
* the file exists, so a second run without replace stops
capture noisily peerpick mpg price weight, id(make) focal("Volvo 260") k(3) ledger("`L'/led.dta") replace
assert _rc == 602
* a missing folder stops before any work, and leaves no variables behind
capture drop pp_*
capture noisily peerpick mpg price weight, id(make) focal("Volvo 260") k(3) ledger("`L'/nofolder_xyz/led.csv")
assert _rc == 603
capture confirm variable pp_peer
assert _rc != 0
* the subcommands replay without writing the ledger again
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) ledger("`L'/led2.dta") replace
erase "`L'/led2.dta"
peerpick stability, nodisplay
capture confirm file "`L'/led2.dta"
assert _rc == 601
* and they keep the pruning rules
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) prune(flag(foreign)) replace nodisplay
peerpick stability, nodisplay
matrix A = r(loo)
assert rowsof(A) == 3
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) prune(flag(foreign)) replace nodisplay
assert foreign == 0 if pp_peer == 1

* ---- the outlier test leaves the random-number state alone ------------------
sysuse auto, clear
set seed 4321
local s0 "`c(rngstate)'"
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) replace nodisplay
assert "`c(rngstate)'" == "`s0'"
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) prune(outliers) replace nodisplay
assert "`c(rngstate)'" == "`s0'"

* ---- r(prune_note): the counts in one line for a graph note -----------------
sysuse auto, clear
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) replace nodisplay
assert `"`r(prune_note)'"' == "3 peer(s) from 74 units; pruned: none"
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) strata(foreign) caliper(1) replace nodisplay
assert `"`r(prune_note)'"' == "1 peer(s) from 74 units; pruned: 20 beyond caliper; 52 outside stratum"
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) prune(outliers flag(foreign)) replace nodisplay
local pn `"`r(prune_note)'"'
local no = r(pruned_outlier)
local nf = r(pruned_flag)
assert `"`pn'"' == "3 peer(s) from 74 units; pruned: `nf' flag (foreign), `no' outlier(s)"
* the note goes straight into a graph
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) outcome(length) replace nodisplay graph
graph describe Graph
graph drop _all
scatter mpg weight, note(`"`pn'"')
graph drop _all

* ---- above 5,000 units the outlier test is BACON ----------------------------
* (Billor, Hadi, and Velleman 2000). The expected counts come from mvBACON in
* the R package robustX 1.2.8 (init.sel = "dUniMedian", alpha = .05) run on
* these same 5,200 rows: 28 outliers, none of them the focal unit, including
* rows 2-4 and 25 of rows 5-40.
clear
set seed 11
set obs 5200
gen long id = _n
gen x1 = rnormal()
gen x2 = rnormal() + .5*x1
replace x1 = x1 + 12 in 2/4
replace x2 = x2 - 5 in 5/40
peerpick x1 x2, id(id) focal(1) k(5) nodisplay
assert "`r(outlier_test)'" == "BACON"
assert strpos("`r(checks)'", "outlier_skipped") == 0
assert strpos(`"`r(checks_text)'"', "BACON test") > 0
assert r(n_outliers) == 28
peerpick x1 x2, id(id) focal(1) k(5) prune(outliers) replace nodisplay
assert r(pruned_outlier) == 28
assert strpos("`r(prune_text)'", "(BACON, p = .05)") > 0
assert pp_status == 7 in 2/4
qui count if pp_status == 7 in 5/40
assert r(N) == 25
* at or below 5,000 units it is the exact Hadi test
sysuse auto, clear
peerpick mpg price weight, id(make) focal("Volvo 260") k(3) nodisplay
assert "`r(outlier_test)'" == "Hadi"

di as res "test05_pruning: all checks passed"
log close
