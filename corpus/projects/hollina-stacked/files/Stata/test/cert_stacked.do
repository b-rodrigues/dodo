* Certification script for the stacked Stata package.
* Golden numbers are pinned from the R package's test suite
* (tests/testthat/test-golden-vignettes.R), so the two implementations
* certify each other. Run from the repository root:
*   stata-mp -b do test/cert_stacked.do
clear all
set more off
adopath ++ "ado"

local TOL  = 1e-6
local TOLC = 1e-4

* ============================================================================
* 1. medicaid: build counts and kappa table (introduction vignette)
* ============================================================================
use "data/medicaid", clear
stacked kappa, time(year) unit(state) adopt(adopt_year) kpre(1/4) kpost(1/4)
matrix T = r(table)
* row for kpre=3, kpost=2: (3-1)*4 + 2 = 10
assert T[10,1] == 3
assert T[10,2] == 2
assert T[10,3] == 4        // n_sub_exp
assert T[10,4] == 0        // n_unidentified_sub_exp
assert T[10,5] == 6        // n_event_times
assert T[10,6] == 600      // n_obs
assert T[10,7] == 210      // treated
assert T[10,8] == 390      // control
assert reldif(T[10,9], 35) < `TOL'
assert reldif(T[10,10], 65) < `TOL'
assert T[10,11] == 0
assert T[10,12] == 0
display as result "PASS: medicaid kappa table"

stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)
assert r(n_obs)     == 600
assert r(n_treated) == 210
assert r(n_control) == 390
assert _N == 600

* q-weight identities (unit_weights): treated weight 1; control weights
* recover total control rows
quietly count if treat == 1 & q_weight != 1
assert r(N) == 0
quietly summarize q_weight if treat == 0
assert reldif(r(sum), 390) < `TOL'
display as result "PASS: medicaid build counts and weight identities"

* ============================================================================
* 2. medicaid: average post ATT (golden from R stackreg/fixest)
* ============================================================================
stacked reg uninsured, cluster(state)
assert reldif(r(att),    -0.02187775233) < `TOL'
assert reldif(r(att_se),  0.005628133308) < `TOL'
assert r(n_post) == 3
display as result "PASS: medicaid avg post ATT matches R fixest golden"

* non-default reference period runs
use "data/medicaid", clear
stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)
stacked reg uninsured, cluster(state) ref(-2)
assert r(ref) == -2
display as result "PASS: medicaid non-default ref period"

* ============================================================================
* 3. smoke: Date variables, never-treated and both controls
* ============================================================================
use "data/smoke", clear
stacked build, time(date) unit(fips) adopt(first_smoke_day) ///
    kpre(2) kpost(4) controltype(never)
assert _N == 1421
stacked reg dietal_pm25, cluster(fips)
assert reldif(r(att),    1.383160808)  < `TOL'
assert reldif(r(att_se), 0.1540719924) < `TOL'
display as result "PASS: smoke never-treated build + ATT"

* vignette-style static DiD with high-dimensional FEs (needs reghdfe)
capture which reghdfe
if _rc == 0 {
    gen stack_treated = treat * post
    reghdfe dietal_pm25 stack_treated [aw = q_weight], ///
        absorb(fips#sub_exp date#sub_exp) vce(cluster fips)
    assert reldif(_b[stack_treated], 1.704733575) < `TOL'
    assert reldif(_se[stack_treated], 0.1082881071) < `TOL'
    display as result "PASS: smoke weighted static DiD matches R fixest golden (reghdfe)"
}
else {
    display as text "SKIP: reghdfe not installed; static-FE golden not checked"
}

use "data/smoke", clear
stacked build, time(date) unit(fips) adopt(first_smoke_day) ///
    kpre(2) kpost(4) controltype(both)
assert _N == 2471
display as result "PASS: smoke both-controls build count"

* ============================================================================
* 4. acs_micro: repeated cross-sections, with and without survey weights
* ============================================================================
use "data/acs_micro", clear
stacked build, time(year) unit(statefip) adopt(adopt_year) ///
    kpre(3) kpost(2) datatype(rcs)
assert _N == 61254
stacked reg uninsured, cluster(statefip)
assert reldif(r(att),    -0.02626785393) < `TOL'
assert reldif(r(att_se),  0.01431837312) < `TOL'
display as result "PASS: acs_micro rcs unweighted ATT"

use "data/acs_micro", clear
stacked build, time(year) unit(statefip) adopt(adopt_year) ///
    kpre(3) kpost(2) datatype(rcs) weightvar(perwt)
stacked reg uninsured, cluster(statefip)
assert reldif(r(att),    -0.04355665954) < `TOL'
assert reldif(r(att_se),  0.01874450721) < `TOL'
display as result "PASS: acs_micro rcs survey-weighted ATT"

* rcs weight identity: within event time, summed weights recover raw counts
use "data/acs_micro", clear
stacked build, time(year) unit(statefip) adopt(adopt_year) ///
    kpre(2) kpost(1) datatype(rcs)
tempvar wt nt
bysort event_time: egen double `wt' = total(q_weight * treat)
bysort event_time: egen double `nt' = total(treat)
quietly count if abs(`wt' - `nt') > 1e-6
assert r(N) == 0
display as result "PASS: rcs event-time weight identity"

* ============================================================================
* 5. pscore: cross-validated against the R-simulated stack
*    (data/pscore_stack.dta was produced by R with set.seed(123); R golden:
*     sum(q_weight_ps) = 350.0096432 on 500 rows)
* ============================================================================
use "data/pscore_stack", clear
assert _N == 500
stacked pscore, pscore(phat)
assert reldif(r(sum), 350.0096432) < `TOLC'
display as result "PASS: pscore weights match R golden"

* ============================================================================
* 6. levels and error handling
* ============================================================================
use "data/medicaid", clear
stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)
stacked levels uninsured
matrix L = r(levels)
assert rowsof(L) == 6
display as result "PASS: levels table"

* infeasible kappas must error
use "data/medicaid", clear
capture noisily stacked build, time(year) unit(state) adopt(adopt_year) ///
    kpre(50) kpost(50)
assert _rc != 0
display as result "PASS: infeasible kappa errors"

* conflicting variable names must error without replace
use "data/medicaid", clear
gen treat = 1
capture noisily stacked build, time(year) unit(state) adopt(adopt_year) ///
    kpre(2) kpost(2)
assert _rc != 0
display as result "PASS: variable conflict errors"

* bad reference period must error
use "data/medicaid", clear
stacked build, time(year) unit(state) adopt(adopt_year) kpre(2) kpost(2)
capture noisily stacked reg uninsured, ref(-10)
assert _rc != 0
display as result "PASS: bad ref period errors"

* ============================================================================
display as result ""
display as result "ALL STACKDID CERTIFICATION TESTS PASSED"

* ============================================================================
* 7. DuckDB (parquet) backend: duck path must reproduce the in-memory path
*    Requires the DuckDB JDBC jar; downloaded to test/ if not found.
* ============================================================================
capture findfile duckdb_jdbc.jar
if _rc {
    capture confirm file "test/duckdb_jdbc.jar"
    if _rc {
        display as text "downloading DuckDB JDBC driver for the duck tests ..."
        copy "https://repo1.maven.org/maven2/org/duckdb/duckdb_jdbc/1.3.2.0/duckdb_jdbc-1.3.2.0.jar" ///
            "test/duckdb_jdbc.jar"
    }
    adopath ++ "test"
}
stacked duckconnect

* --- kappa: duck vs in-memory, full matrix -----------------------------------
use "data/medicaid", clear
stacked kappa, time(year) unit(state) adopt(adopt_year) kpre(0/3) kpost(0/3)
matrix KM = r(table)
stacked kappa, time(year) unit(state) adopt(adopt_year) kpre(0/3) kpost(0/3) ///
    parquet("data/medicaid.parquet")
matrix KD = r(table)
assert mreldif(KM, KD) < 1e-10
display as result "PASS: duck kappa == in-memory kappa (medicaid, full grid)"

* --- build: counts match -------------------------------------------------------
stacked build, parquet("data/medicaid.parquet") time(year) unit(state) ///
    adopt(adopt_year) kpre(3) kpost(2)
assert r(n_obs)     == 600
assert r(n_treated) == 210
assert r(n_control) == 390
display as result "PASS: duck build counts (medicaid)"

* --- reg: clustered, iid, and non-default ref vs in-memory --------------------
use "data/medicaid", clear
stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)
stacked reg uninsured, cluster(state) nodisplay
local att_mem  = r(att)
local se_mem   = r(att_se)
stacked reg uninsured, duck cluster(state) nodisplay
assert reldif(r(att),    `att_mem') < 1e-8
assert reldif(r(att_se), `se_mem')  < 1e-8
assert reldif(r(att), -0.02187775233) < 1e-6
display as result "PASS: duck reg clustered == in-memory == R golden (medicaid)"

use "data/medicaid", clear
stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)
stacked reg uninsured, nodisplay
local att_mem = r(att)
local se_mem  = r(att_se)
stacked reg uninsured, duck nodisplay
assert reldif(r(att),    `att_mem') < 1e-8
assert reldif(r(att_se), `se_mem')  < 1e-8
display as result "PASS: duck reg iid == in-memory (medicaid)"

use "data/medicaid", clear
stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)
stacked reg uninsured, cluster(state) ref(-2) nodisplay
local att_mem = r(att)
stacked reg uninsured, duck cluster(state) ref(-2) nodisplay
assert reldif(r(att), `att_mem') < 1e-8
display as result "PASS: duck reg non-default ref == in-memory"

* --- smoke: Date columns through parquet --------------------------------------
use "data/smoke", clear
stacked build, time(date) unit(fips) adopt(first_smoke_day) ///
    kpre(2) kpost(4) controltype(never)
stacked reg dietal_pm25, cluster(fips) nodisplay
local att_mem = r(att)
local se_mem  = r(att_se)
stacked build, parquet("data/smoke.parquet") time(date) unit(fips) ///
    adopt(first_smoke_day) kpre(2) kpost(4) controltype(never)
assert r(n_obs) == 1421
stacked reg dietal_pm25, duck cluster(fips) nodisplay
assert reldif(r(att),    `att_mem') < 1e-8
assert reldif(r(att_se), `se_mem')  < 1e-8
display as result "PASS: duck smoke (Date columns) == in-memory"

* --- time-varying population weights through duck ------------------------------
* deterministic pop column added on both sides
jdbc exec "COPY (SELECT *, 1e5 * (1 + (statefip % 7) / 10.0) * (1 + 0.02 * (year - 2008)) AS pop FROM read_parquet('data/medicaid.parquet')) TO 'test/medicaid_pop.parquet' (FORMAT PARQUET)"
use "data/medicaid", clear
gen double pop = 1e5 * (1 + mod(statefip, 7) / 10) * (1 + 0.02 * (year - 2008))
stacked build, time(year) unit(state) adopt(adopt_year) kpre(2) kpost(2) ///
    weighttype(pop_period_specific) popvar(pop)
stacked reg uninsured, cluster(state) nodisplay
local att_mem = r(att)
local se_mem  = r(att_se)
stacked build, parquet("test/medicaid_pop.parquet") time(year) unit(state) ///
    adopt(adopt_year) kpre(2) kpost(2) weighttype(pop_period_specific) popvar(pop)
stacked reg uninsured, duck cluster(state) nodisplay
assert reldif(r(att),    `att_mem') < 1e-8
assert reldif(r(att_se), `se_mem')  < 1e-8
display as result "PASS: duck time-varying population weights == in-memory"

* --- levels --------------------------------------------------------------------
use "data/medicaid", clear
stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)
stacked levels uninsured
matrix LM = r(levels)
stacked build, parquet("data/medicaid.parquet") time(year) unit(state) ///
    adopt(adopt_year) kpre(3) kpost(2)
stacked levels uninsured, duck
matrix LD = r(levels)
assert mreldif(LM, LD) < 1e-10
display as result "PASS: duck levels == in-memory"

* --- unsupported combos error clearly ------------------------------------------
capture noisily stacked build, parquet("data/acs_micro.parquet") time(year) ///
    unit(statefip) adopt(adopt_year) kpre(3) kpost(2) datatype(rcs)
assert _rc != 0
capture noisily stacked reg uninsured, duck covariates(year)
assert _rc != 0
display as result "PASS: duck unsupported combos error"

stacked duckdisconnect

display as result ""
display as result "ALL DUCK BACKEND TESTS PASSED"

* ============================================================================
* 8. signflip worked example (the numbers printed in the help files)
* ============================================================================
use "data/signflip", clear
stacked kappa, time(year) unit(id) adopt(adopt_year) kpre(1/2) kpost(1/2)
matrix SF = r(table)
assert SF[3,3] == 2   // kpre=2 kpost=1: both cohorts
assert SF[4,3] == 1   // kpre=2 kpost=2: late cohort dropped
stacked build, time(year) unit(id) adopt(adopt_year) kpre(2) kpost(1)
assert _N == 56
stacked levels outcome
matrix SL = r(levels)
assert reldif(SL[3,2], 8.4) < 1e-10
assert reldif(SL[3,3], 8)   < 1e-10
stacked reg outcome, cluster(id) nodisplay
assert reldif(r(att), 2.4) < 1e-10
gen naive = treat * post
capture which reghdfe
if _rc == 0 {
    quietly reghdfe outcome naive, absorb(id#sub_exp year#sub_exp) vce(cluster id)
    assert reldif(_b[naive], -2.769231) < 1e-5
}
display as result "PASS: signflip worked example (expected +2.4, naive wrong sign)"

* ============================================================================
* 9. model()/fe() options and stacked use
* ============================================================================
stacked use smoke, clear
stacked build, time(date) unit(fips) adopt(first_smoke_day) ///
    kpre(2) kpost(4) controltype(never)
capture which reghdfe
if _rc == 0 {
    stacked reg dietal_pm25, cluster(fips) model(att) fe(interacted) nodisplay
    assert reldif(r(att),    1.704733575)  < 1e-6
    assert reldif(r(att_se), 0.1082881071) < 1e-6
    display as result "PASS: model(att) fe(interacted) matches applied-example golden"
}

stacked use signflip, clear
stacked build, time(year) unit(id) adopt(adopt_year) kpre(2) kpost(1)
stacked reg outcome, cluster(id) model(att) nodisplay
assert reldif(r(att), 2.4) < 1e-10
capture which reghdfe
if _rc == 0 {
    stacked reg outcome, cluster(id) model(att) fe(interacted) nodisplay
    assert reldif(r(att), 2.4) < 1e-10
    stacked reg outcome, cluster(id) fe(interacted) nodisplay
    assert reldif(r(att), 2.4) < 1e-8
}
display as result "PASS: signflip att/event-study under both fe options"

* plot after model(att) must error informatively
stacked reg outcome, cluster(id) model(att) nodisplay
capture noisily stacked plot
assert _rc != 0
display as result "PASS: plot after model(att) errors"

* duck: model(att) matches in-memory
stacked duckconnect
stacked use medicaid, clear
stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)
stacked reg uninsured, cluster(state) model(att) nodisplay
local att_mem = r(att)
local se_mem  = r(att_se)
stacked build, parquet("data/medicaid.parquet") time(year) unit(state) ///
    adopt(adopt_year) kpre(3) kpost(2)
stacked reg uninsured, duck cluster(state) model(att) nodisplay
assert reldif(r(att),    `att_mem') < 1e-8
assert reldif(r(att_se), `se_mem')  < 1e-8
* duck fe(interacted): FWL demeaning in SQL must match in-memory reghdfe
* (engine-relative: both sides are the reghdfe convention)
capture noisily stacked reg uninsured, duck fe(interacted)
assert _rc != 0   // requires cluster()
stacked use medicaid, clear
stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)
stacked reg uninsured, cluster(state) fe(interacted) nodisplay
local iatt_mem = r(att)
local ise_mem  = r(att_se)
local ib_mem   = _b[_sdtet_2]
local isb_mem  = _se[_sdtet_2]
stacked build, parquet("data/medicaid.parquet") time(year) unit(state) ///
    adopt(adopt_year) kpre(3) kpost(2)
stacked reg uninsured, duck cluster(state) fe(interacted) nodisplay
display as text "interacted duck vs mem: b " _b[_sdtet_2] " vs `ib_mem'; se " _se[_sdtet_2] " vs `isb_mem'"
assert reldif(_b[_sdtet_2],  `ib_mem')  < 1e-8
assert reldif(_se[_sdtet_2], `isb_mem') < 1e-8
assert reldif(r(att),    `iatt_mem') < 1e-8
assert reldif(r(att_se), `ise_mem')  < 1e-8
* att model too
stacked use medicaid, clear
stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)
stacked reg uninsured, cluster(state) fe(interacted) model(att) nodisplay
local iatt_mem = r(att)
local ise_mem  = r(att_se)
stacked build, parquet("data/medicaid.parquet") time(year) unit(state) ///
    adopt(adopt_year) kpre(3) kpost(2)
stacked reg uninsured, duck cluster(state) fe(interacted) model(att) nodisplay
assert reldif(r(att),    `iatt_mem') < 1e-8
assert reldif(r(att_se), `ise_mem')  < 1e-8
stacked duckdisconnect
display as result "PASS: duck model(att) == in-memory; duck fe(interacted) == in-memory reghdfe"

* ============================================================================
* 10. robustness: missing observations and multicollinearity
*     (deterministic missingness so Stata and DuckDB inject identical NAs)
* ============================================================================
stacked duckconnect

* messy medicaid: missing outcomes + missing cluster values
jdbc exec "COPY (SELECT state, statefip, year, adopt_year, CASE WHEN (statefip + year) % 13 = 0 THEN NULL ELSE uninsured END AS uninsured, CASE WHEN (statefip * 3 + year) % 17 = 0 THEN NULL ELSE statefip END AS clvar FROM read_parquet('data/medicaid.parquet')) TO 'test/medicaid_messy.parquet' (FORMAT PARQUET)"
stacked use medicaid, clear
quietly replace uninsured = . if mod(statefip + year, 13) == 0
quietly gen double clvar = statefip
quietly replace clvar = . if mod(statefip * 3 + year, 17) == 0
stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)
stacked reg uninsured, cluster(clvar) nodisplay
local att_mem = r(att)
local se_mem  = r(att_se)
stacked build, parquet("test/medicaid_messy.parquet") time(year) unit(state) ///
    adopt(adopt_year) kpre(3) kpost(2)
stacked reg uninsured, duck cluster(clvar) nodisplay
assert reldif(r(att),    `att_mem') < 1e-8
assert reldif(r(att_se), `se_mem')  < 1e-8
display as result "PASS: missing outcomes + missing cluster, duck == in-memory"

* all-treated design: no control units exist, so the lone sub-experiment is
* unidentified and stacked build refuses to create the degenerate stack on
* either path (previously it was built and the collinearity was left for the
* regression to stumble over)
jdbc exec "COPY (SELECT u.range AS id, y.range AS year, 4 AS adopt, u.range + y.range + 3 * (CASE WHEN y.range >= 4 THEN 1 ELSE 0 END) + 0.1 * u.range * y.range AS y FROM range(1, 7) u, range(1, 7) y) TO 'test/alltreated.parquet' (FORMAT PARQUET)"
clear
quietly set obs 36
quietly gen id = ceil(_n / 6)
quietly gen year = mod(_n - 1, 6) + 1
quietly gen adopt = 4
quietly gen double y = id + year + 3 * (year >= 4) + 0.1 * id * year
capture noisily stacked build, time(year) unit(id) adopt(adopt) kpre(1) kpost(1)
assert _rc == 2000
capture noisily stacked build, parquet("test/alltreated.parquet") time(year) unit(id) ///
    adopt(adopt) kpre(1) kpost(1)
assert _rc == 2000
display as result "PASS: all-treated design rejected at build time on both paths"

stacked duckdisconnect

* ============================================================================
* 11. by-group (per-timing-group) estimation and displays
* ============================================================================
stacked use signflip, clear
stacked build, time(year) unit(id) adopt(adopt_year) kpre(2) kpost(1)
stacked reg outcome, cluster(id) bygroup nodisplay
matrix BG = r(group_att)
assert rowsof(BG) == 2
assert reldif(BG[1,2], -20) < 1e-8       // early cohort ATT
assert reldif(BG[2,2],   8) < 1e-8       // late cohort ATT
assert reldif(BG[1,6], 0.2) < 1e-10      // weights
assert reldif(BG[2,6], 0.8) < 1e-10
assert reldif(r(att), 2.4) < 1e-8        // pooled
* aggregation identity: pooled = sum of weight x cohort ATT
assert reldif(BG[1,2]*BG[1,6] + BG[2,2]*BG[2,6], r(att)) < 1e-8
* by-group plots render (event-study overlay + facet, ATT coefplot)
stacked plot, bygroup
stacked plot, bygroup combine(facet)
stacked reg outcome, cluster(id) bygroup model(att) nodisplay
stacked plot, bygroup
display as result "PASS: signflip by-group ATTs, weights, identity, plots"

* by-group levels: deterministic cohort means
stacked use signflip, clear
stacked build, time(year) unit(id) adopt(adopt_year) kpre(2) kpost(1)
stacked levels outcome, bygroup
matrix LG = r(levels_bygroup)
* rows sorted by sub_exp, event_time: sub4 has event -2..1 (rows 1-4)
assert reldif(LG[3,4], -10) < 1e-10     // sub4, e=0, treated
assert reldif(LG[2,4],  10) < 1e-10     // sub4, e=-1, treated
assert reldif(LG[7,4],  13) < 1e-10     // sub5, e=0, treated
assert reldif(LG[1,2], 0.2) < 1e-10     // weight col
display as result "PASS: by-group levels"

* duck by-group == in-memory by-group
stacked duckconnect
stacked use medicaid, clear
stacked build, time(year) unit(state) adopt(adopt_year) kpre(2) kpost(2)
stacked reg uninsured, cluster(state) bygroup nodisplay
matrix BGM = r(group_att)
stacked build, parquet("data/medicaid.parquet") time(year) unit(state) ///
    adopt(adopt_year) kpre(2) kpost(2)
stacked reg uninsured, duck cluster(state) bygroup nodisplay
matrix BGD = r(group_att)
assert mreldif(BGM, BGD) < 1e-8
stacked levels uninsured, bygroup duck
matrix LGD = r(levels_bygroup)
stacked use medicaid, clear
stacked build, time(year) unit(state) adopt(adopt_year) kpre(2) kpost(2)
stacked levels uninsured, bygroup
matrix LGM = r(levels_bygroup)
assert mreldif(LGM, LGD) < 1e-8
stacked duckdisconnect
display as result "PASS: duck by-group == in-memory (reg + levels)"

* ==============================================================================
* Design screen (D): pinned against the R implementation
* ==============================================================================
use "data/medicaid", clear
stacked kappa, time(year) unit(state) adopt(adopt_year) kpre(2) kpost(2) screen
matrix KS = r(table)
assert reldif(KS[1, colnumb(KS, "D")], 0.3125316505) < 1e-8
assert KS[1, colnumb(KS, "n_valid_sub_exp")] == 4
assert KS[1, colnumb(KS, "n_dropped_sub_exp")] == 0
matrix CW = r(cohort_weights)
* 2014 cohort: treated share .80, precision weight .6437
local r2014 = 0
forvalues r = 1/`= rowsof(CW)' {
    if CW[`r', colnumb(CW, "focal")] == 2014 local r2014 = `r'
}
assert reldif(CW[`r2014', colnumb(CW, "w_target")], 0.8000000000) < 1e-8
assert reldif(CW[`r2014', colnumb(CW, "w_precision")], 0.6437341747) < 1e-8
display as result "PASS: screen D pinned vs R (medicaid unit weights)"

* backward compatibility: no screen -> original 12 columns
stacked kappa, time(year) unit(state) adopt(adopt_year) kpre(2) kpost(2)
matrix K0 = r(table)
assert colsof(K0) == 12
display as result "PASS: screen off leaves kappa table unchanged"

* deterministic synthetic panel (matches the R test fixture exactly)
clear
set obs 12000
gen unit = ceil(_n / 30)
gen year = mod(_n - 1, 30) + 1
gen adopt_year = .
replace adopt_year = 8  if inlist(mod(unit, 7), 1, 2, 3)
replace adopt_year = 12 if mod(unit, 7) == 4
replace adopt_year = 20 if mod(unit, 7) == 5
replace adopt_year = 25 if mod(unit, 7) == 6
gen double pop = 1000 + unit * 7 + year
drop if mod(unit, 13) == 0 & mod(year, 4) == 0
tempfile synth
save `synth'

stacked kappa, time(year) unit(unit) adopt(adopt_year) kpre(2) kpost(2) screen
matrix KS = r(table)
assert reldif(KS[1, colnumb(KS, "D")], 0.1143787095) < 1e-8
stacked kappa, time(year) unit(unit) adopt(adopt_year) kpre(2) kpost(2) ///
    screen weighttype(pop_total_periods) popvar(pop)
matrix KS = r(table)
assert reldif(KS[1, colnumb(KS, "D")], 0.1141098545) < 1e-8
stacked kappa, time(year) unit(unit) adopt(adopt_year) kpre(2) kpost(2) ///
    screen weighttype(pop_total_periods) popvar(pop) balance(complete_window)
matrix KS = r(table)
assert reldif(KS[1, colnumb(KS, "D")], 0.1144196334) < 1e-8
stacked kappa, time(year) unit(unit) adopt(adopt_year) kpre(2) kpost(2) ///
    screen weighttype(sample_share)
matrix KS = r(table)
assert reldif(KS[1, colnumb(KS, "D")], 0.1144451955) < 1e-8
display as result "PASS: screen D pinned vs R (pop masses + balancing)"

* screen option validation
capture noisily stacked kappa, time(year) unit(unit) adopt(adopt_year) ///
    kpre(2) kpost(2) screen weighttype(pop_total_periods)
assert _rc == 198
capture noisily stacked kappa, time(year) unit(unit) adopt(adopt_year) ///
    kpre(2) kpost(2) screen weighttype(sample_share) weightvar(pop)
assert _rc == 198
display as result "PASS: screen validation errors"

* --- duck screen == in-memory screen -------------------------------------------
use `synth', clear
stacked duckconnect
quietly {
    tempfile synthpq
    export delimited using "test_synth_screen.csv", replace
}
jdbc exec "CREATE OR REPLACE TABLE synth_scr AS SELECT * FROM read_csv_auto('test_synth_screen.csv')"
jdbc exec "COPY synth_scr TO 'test_synth_screen.parquet' (FORMAT PARQUET)"
foreach spec in "screen" "screen weighttype(pop_total_periods) popvar(pop)" ///
    "screen weighttype(pop_total_periods) popvar(pop) balance(complete_window)" {
    use `synth', clear
    stacked kappa, time(year) unit(unit) adopt(adopt_year) kpre(1/3) kpost(1/3) `spec'
    matrix SM = r(table)
    matrix CWM = r(cohort_weights)
    stacked kappa, time(year) unit(unit) adopt(adopt_year) kpre(1/3) kpost(1/3) ///
        `spec' parquet("test_synth_screen.parquet")
    matrix SD = r(table)
    matrix CWD = r(cohort_weights)
    assert mreldif(SM, SD) < 1e-8
    assert mreldif(CWM, CWD) < 1e-8
}
erase "test_synth_screen.csv"
erase "test_synth_screen.parquet"
stacked duckdisconnect
display as result "PASS: duck screen == in-memory screen (all weight types)"

* ============================================================================
* 12. unidentified sub-experiments dropped before Q-weights (in-memory)
* ============================================================================
clear
quietly set obs 28
quietly gen unit = ceil(_n / 7)
quietly gen year = 2009 + mod(_n - 1, 7) + 1
quietly gen adopt = cond(unit == 1, 2012, cond(unit == 2, 2014, .))
quietly gen double y = runiform()

* not_yet_treated: cohort 2012 has unit 2 (adopts 2014 > 2013) as control;
* cohort 2014 has nobody adopting after 2015 -> unidentified, dropped
stacked build, time(year) unit(unit) adopt(adopt) kpre(1) kpost(1) ///
    controltype(not_yet_treated)
assert r(n_sub_exp) == 1
assert r(n_unidentified_sub_exp) == 1
quietly levelsof sub_exp, local(kept)
assert "`kept'" == "2012"
* q-weights computed AFTER the drop: the lone control q_weight is exactly 1
quietly count if treat == 0 & reldif(q_weight, 1) > 1e-12
assert r(N) == 0
display as result "PASS: unidentified sub-experiments dropped before Q-weights"

* kappa mirrors the drop
clear
quietly set obs 28
quietly gen unit = ceil(_n / 7)
quietly gen year = 2009 + mod(_n - 1, 7) + 1
quietly gen adopt = cond(unit == 1, 2012, cond(unit == 2, 2014, .))
stacked kappa, time(year) unit(unit) adopt(adopt) kpre(1) kpost(1) ///
    controltype(not_yet_treated)
matrix TU = r(table)
assert TU[1,3] == 1     // n_sub_exp: identified only
assert TU[1,4] == 1     // n_unidentified_sub_exp
display as result "PASS: kappa counts identified sub-experiments only"

display as result _n "ALL CERT TESTS PASSED"
