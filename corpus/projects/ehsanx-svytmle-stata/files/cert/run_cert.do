* =====================================================================
* run_cert.do -- certification of the Stata svytmle against the R package
*
* Part A  R-equivalence: every fixture case (cert/fixtures, made by
*         make_fixtures.R) is re-estimated with foldvar(fold) -- the exact
*         folds the R package drew -- and every reported quantity is compared
*         with R's value (estimates, SEs, df, CIs, PO means, RR/OR, epsilon,
*         propensity range, effective V, domain counts) plus the per-row
*         out-of-fold propensity and influence functions.
* Part B  Stata-side invariants: seed reproducibility, weight-scale
*         invariance, subpop(all ones) == whole sample, SE == svy: mean of
*         the saved influence function, replay, mi-estimate compatibility.
* Part C  Error paths (if/in, not svyset, single-PSU stratum, missing values
*         in the domain, non-0/1 outcome, bad options).
*
* Usage:  do cert/run_cert.do [repo-path]   (from the repository root or from
*         cert/; the path is found automatically when omitted). In batch mode
*         the log is run_cert.log in the current directory; with a repo-path
*         argument Stata names it after the path's last folder instead.
* Output: cert/cert_results.csv and a PASS/FAIL summary; exits with error
*         459 if any check fails or if the number of checks is not the
*         expected 46 per case + 35 (Parts B and C).
* Fixtures: the repository ships the 14 simulated cases (C*). The 5 NHANES
*         cases (N*) need analytic files that are not distributed; their
*         fixtures are skipped with a message, and the results then go to
*         cert/cert_results_partial.csv so the tracked full results stay intact.
* =====================================================================
version 15
clear all
set more off
args repo
if `"`repo'"' == "" {
    capture confirm file "svytmle.ado"
    if !_rc local repo "`c(pwd)'"
    else {
        capture confirm file "../svytmle.ado"
        if !_rc local repo "`c(pwd)'/.."
    }
}
capture confirm file "`repo'/svytmle.ado"
if _rc {
    di as err "run_cert.do: svytmle.ado not found. Run from the repository root"
    di as err "or from cert/, or pass the path: do cert/run_cert.do <repo-path>"
    exit 601
}
adopath ++ "`repo'"
local fx "`repo'/cert/fixtures"
discard

tempname R
tempfile expected manifest results
postfile `R' str24 case str24 key double(r_value s_value absdiff tol) byte pass ///
    using `results', replace

* ------------------------------------------------------------ inputs
import delimited using "`fx'/expected.csv", clear varnames(1) asdouble ///
    stringcols(1 2)
save `expected'
import delimited using "`fx'/manifest.csv", clear varnames(1) stringcols(_all)
save `manifest'
local ncase = _N
local nrun 0
local skipped
local missing

* =====================================================================
* Part A: R-equivalence
* =====================================================================
forvalues i = 1/`ncase' {
    use `manifest', clear
    foreach f in case file psu strata weight outcome treatment covariates ///
        subpop nuisance gbound folds note {
        local `f' = `f'[`i']
    }
    di as txt _n "{hline 78}" _n as res "Case `case'" as txt ": `note'"
    capture confirm file "`fx'/`file'"
    if _rc {
        if substr("`case'", 1, 1) != "N" {
            di as err "  fixture `file' is missing (it ships with the repository)"
            local missing `missing' `case'
            continue
        }
        di as txt "  fixture `file' not found (NHANES; not distributed): case skipped"
        local skipped `skipped' `case'
        continue
    }
    local ++nrun

    * R's values for this case -> scalars R_<key>
    use `expected', clear
    quietly keep if case == "`case'"
    local keys
    forvalues j = 1/`=_N' {
        local k = key[`j']
        local keys `keys' `k'
        scalar R_`k' = value[`j']
    }

    use "`fx'/`file'", clear
    local stropt
    if "`strata'" != "" local stropt strata(`strata')
    quietly svyset `psu' [pw=`weight'], `stropt'
    local sp
    if "`subpop'" != "" local sp subpop(`subpop')
    svytmle `outcome', treatment(`treatment') covariates(`covariates') `sp' ///
        foldvar(fold) folds(`folds') gbound(`gbound') nuisance(`nuisance')  ///
        generate(st_) rr or

    local crit = invttail(max(1, e(df_r)), 0.025)
    scalar S_b        = _b[ATE]
    scalar S_se       = _se[ATE]
    scalar S_df       = e(df_design)
    scalar S_lcl      = _b[ATE] - `crit' * _se[ATE]
    scalar S_ucl      = _b[ATE] + `crit' * _se[ATE]
    scalar S_psi1     = _b[POmean1]
    scalar S_psi0     = _b[POmean0]
    scalar S_rr       = e(rr)
    scalar S_se_logrr = e(se_logrr)
    scalar S_rr_lo    = exp(ln(e(rr)) - `crit' * e(se_logrr))
    scalar S_rr_hi    = exp(ln(e(rr)) + `crit' * e(se_logrr))
    scalar S_or       = e(or)
    scalar S_se_logor = e(se_logor)
    scalar S_or_lo    = exp(ln(e(or)) - `crit' * e(se_logor))
    scalar S_or_hi    = exp(ln(e(or)) + `crit' * e(se_logor))
    scalar S_eps_max  = max(abs(e(eps0)), abs(e(eps1)))
    scalar S_g_min    = e(ps_min)
    scalar S_g_max    = e(ps_max)
    scalar S_V_eff    = e(V_eff)
    scalar S_n        = e(N)
    scalar S_n_domain = e(N_sub)
    scalar S_n_psu    = e(N_clust_sub)
    scalar S_n_strata = e(N_strata_sub)
    scalar S_fold_exact = e(fold_exact)
    scalar S_n_uneven = e(n_uneven)

    * the cross-fitted AIPW arm with svyaipw's own folds
    quietly svytmle `outcome', treatment(`treatment') covariates(`covariates') `sp' ///
        foldvar(fold_aipw) folds(`folds') gbound(`gbound') nuisance(`nuisance')     ///
        estimator(aipw) generate(sa_)
    local crit = invttail(max(1, e(df_r)), 0.025)
    scalar S_aipw_b     = _b[ATE]
    scalar S_aipw_se    = _se[ATE]
    scalar S_aipw_df    = e(df_design)
    scalar S_aipw_lcl   = _b[ATE] - `crit' * _se[ATE]
    scalar S_aipw_ucl   = _b[ATE] + `crit' * _se[ATE]
    scalar S_aipw_psi1  = _b[POmean1]
    scalar S_aipw_psi0  = _b[POmean0]
    scalar S_aipw_rr    = e(rr)
    scalar S_aipw_se_logrr = e(se_logrr)
    scalar S_aipw_or    = e(or)
    scalar S_aipw_se_logor = e(se_logor)
    scalar S_aipw_g_min = e(ps_min)
    scalar S_aipw_g_max = e(ps_max)
    scalar S_aipw_V_eff = e(V_eff)
    scalar S_aipw_fold_exact = e(fold_exact)
    scalar S_aipw_n_uneven = e(n_uneven)

    foreach k of local keys {
        * tolerances: counts exact; targeting epsilon relative 1e-6; else 1e-7
        local tol 1e-7
        if inlist("`k'", "df", "V_eff", "n", "n_domain", "n_psu", "n_strata") local tol 0
        if inlist("`k'", "fold_exact", "n_uneven", "aipw_df", "aipw_V_eff") local tol 0
        if inlist("`k'", "aipw_fold_exact", "aipw_n_uneven") local tol 0
        if "`k'" == "eps_max" local tol = 1e-6 * max(1, abs(scalar(R_`k')))
        local d = abs(scalar(S_`k') - scalar(R_`k'))
        local ok = (`d' <= `tol')
        post `R' ("`case'") ("`k'") (scalar(R_`k')) (scalar(S_`k')) (`d') (`tol') (`ok')
        if !`ok' di as err "  MISMATCH `k': R = " %20.0g scalar(R_`k') ///
            "  Stata = " %20.0g scalar(S_`k') "  |diff| = " %9.2e `d'
    }

    * per-row out-of-fold propensity and influence functions
    quietly gen double dg   = abs(st_g - r_g)
    quietly gen double deif = abs(st_eif - (r_eif1 - r_eif0))
    quietly summarize dg, meanonly
    local d = r(max)
    post `R' ("`case'") ("row_g") (0) (`d') (`d') (1e-7) (`d' <= 1e-7)
    quietly summarize deif, meanonly
    local d = r(max)
    post `R' ("`case'") ("row_eif") (0) (`d') (`d') (1e-6) (`d' <= 1e-6)
    quietly gen double dag   = abs(sa_g - r_ag)
    quietly gen double daeif = abs(sa_eif - r_aeif)
    quietly summarize dag, meanonly
    local d = r(max)
    post `R' ("`case'") ("aipw_row_g") (0) (`d') (`d') (1e-7) (`d' <= 1e-7)
    quietly summarize daeif, meanonly
    local d = r(max)
    post `R' ("`case'") ("aipw_row_eif") (0) (`d') (`d') (1e-6) (`d' <= 1e-6)

    * Part B (per case): SE == svy: mean of the saved influence function
    quietly replace st_eif = 0 if missing(st_eif)
    if "`psu'" == "_n" local psu
    quietly svyset `psu' [pw=`weight'], `stropt'
    if "`subpop'" != "" quietly svy, subpop(`subpop'): mean st_eif
    else quietly svy: mean st_eif
    local d = abs(_se[st_eif] - scalar(S_se))
    post `R' ("`case'") ("svy_mean_se") (scalar(S_se)) (_se[st_eif]) (`d') (1e-10) (`d' <= 1e-10)
}

* =====================================================================
* Part B: Stata-side invariants (NHANES E1 if present, else C2)
* =====================================================================
di as txt _n "{hline 78}" _n as res "Part B: invariants"
capture confirm file "`fx'/N1_nhanes_E1.dta"
if !_rc {
    local bfile N1_nhanes_E1
    local bcov "age i.sex i.race i.educ pir i.cycle i.smk i.married i.pa phq"
    local bpsu SDMVPSU
    local bstr SDMVSTRA
    local bw WTMEC_POOLED
    local bsp inpop
}
else {
    local bfile C2_nested_dom
    local bcov "age i.sex i.race inc"
    local bpsu psu
    local bstr stratum
    local bw wt
    local bsp dom
}
use "`fx'/`bfile'.dta", clear
quietly svyset `bpsu' [pw=`bw'], strata(`bstr')

* B1 seed reproducibility
quietly svytmle Y, treatment(A) covariates(`bcov') subpop(`bsp') seed(4242)
scalar b1 = _b[ATE]
scalar s1 = _se[ATE]
quietly svytmle Y, treatment(A) covariates(`bcov') subpop(`bsp') seed(4242)
local d = abs(_b[ATE] - scalar(b1)) + abs(_se[ATE] - scalar(s1))
post `R' ("B") ("seed_repro") (scalar(b1)) (_b[ATE]) (`d') (0) (`d' == 0)

* B2 weight-scale invariance (foldvar fixed)
quietly svytmle Y, treatment(A) covariates(`bcov') subpop(`bsp') foldvar(fold)
scalar b2 = _b[ATE]
scalar s2 = _se[ATE]
quietly gen double w10 = 10 * `bw'
quietly svyset `bpsu' [pw=w10], strata(`bstr')
quietly svytmle Y, treatment(A) covariates(`bcov') subpop(`bsp') foldvar(fold)
local d = abs(_b[ATE] - scalar(b2)) + abs(_se[ATE] - scalar(s2))
post `R' ("B") ("weight_scale") (scalar(b2)) (_b[ATE]) (`d') (1e-10) (`d' <= 1e-10)
quietly svyset `bpsu' [pw=`bw'], strata(`bstr')

* B3 replay and mi-estimate-style posting
svytmle
tempname bb
matrix `bb' = e(b)
local ok = ("`e(cmd)'" == "svytmle") & (e(df_r) < .) & (colsof(`bb') == 3)
post `R' ("B") ("replay_post") (1) (`ok') (1 - `ok') (0) (`ok')

* B4 subpop(all ones) == whole sample (C3b: nested ids, whole sample)
use "`fx'/C3b_nested_whole.dta", clear
quietly svyset psu [pw=wt], strata(stratum)
quietly svytmle Y, treatment(A) covariates(age i.sex i.race inc) foldvar(fold)
scalar b4 = _b[ATE]
scalar s4 = _se[ATE]
quietly gen byte one = 1
quietly svytmle Y, treatment(A) covariates(age i.sex i.race inc) foldvar(fold) subpop(one)
local d = abs(_b[ATE] - scalar(b4)) + abs(_se[ATE] - scalar(s4))
* identical up to floating-point summation order (one ulp)
post `R' ("B") ("subpop_all") (scalar(b4)) (_b[ATE]) (`d') (1e-12) (`d' <= 1e-12)

* B5 a covariate order permutation leaves the estimate unchanged (to rounding)
quietly svytmle Y, treatment(A) covariates(inc i.race i.sex age) foldvar(fold)
local d = abs(_b[ATE] - scalar(b4)) + abs(_se[ATE] - scalar(s4))
post `R' ("B") ("cov_order") (scalar(b4)) (_b[ATE]) (`d') (1e-9) (`d' <= 1e-9)


* B6 lincom works (no legacy-svy routing) and reproduces the ATE row
use "`fx'/C2_nested_dom.dta", clear
quietly svyset psu [pw=wt], strata(stratum)
quietly svytmle Y, treatment(A) covariates(age i.sex i.race inc) subpop(dom) foldvar(fold)
scalar b6 = _b[ATE]
scalar s6 = _se[ATE]
capture lincom POmean1 - POmean0
local rc = _rc
local d = cond(`rc', 1, abs(r(estimate) - scalar(b6)) + abs(r(se) - scalar(s6)) + abs(r(df) - e(df_r)))
post `R' ("B") ("lincom") (scalar(b6)) (r(estimate)) (`d') (1e-12) (`d' <= 1e-12)

* B7 predict / margins refuse cleanly; display options and noheader work
capture predict double junk
post `R' ("B") ("predict_refused") (1) (_rc != 0 & _rc != 111) (_rc == 111) (0) (_rc != 0 & _rc != 111)
capture noisily svytmle, coeflegend noheader
post `R' ("B") ("replay_diopts") (0) (_rc) (_rc) (0) (_rc == 0)

* B8 generate(..., replace) never touches an abbreviation-matching variable
quietly gen double st_gender = 7
quietly svytmle Y, treatment(A) covariates(age i.sex i.race inc) subpop(dom) foldvar(fold) generate(st_)
quietly svytmle Y, treatment(A) covariates(age i.sex i.race inc) subpop(dom) foldvar(fold) generate(st_) replace
capture confirm variable st_gender, exact
local ok = !_rc
if `ok' {
    quietly summarize st_gender, meanonly
    local ok = (r(min) == 7 & r(max) == 7)
}
post `R' ("B") ("gen_replace_safe") (1) (`ok') (1 - `ok') (0) (`ok')
* a failed run with replace must not destroy the previous generate() variables
capture svytmle Y, treatment(A) covariates(age i.sex i.race inc) subpop(dom) foldvar(fold) generate(st_) replace gbound(0.7)
capture confirm variable st_eif, exact
post `R' ("B") ("gen_kept_on_fail") (0) (_rc) (_rc) (0) (_rc == 0)

* B9 mi estimate works WITHOUT cmdok (program property mi) and pools e(b)
preserve
quietly mi set wide
quietly gen double inc_m = inc
quietly replace inc_m = . if mod(_n, 9) == 0
quietly mi register imputed inc_m
quietly mi impute regress inc_m age i.sex i.race, add(2) rseed(7)
capture mi estimate: svytmle Y, treatment(A) covariates(age i.sex i.race inc_m) subpop(dom) seed(5)
local rc = _rc
restore
post `R' ("B") ("mi_estimate") (0) (`rc') (`rc') (0) (`rc' == 0)

* B10 the same seed gives the same folds for estimator(tmle) and estimator(aipw)
use "`fx'/C2_nested_dom.dta", clear
quietly svyset psu [pw=wt], strata(stratum)
quietly svytmle Y, treatment(A) covariates(age i.sex i.race inc) subpop(dom) seed(321) generate(t_)
quietly svytmle Y, treatment(A) covariates(age i.sex i.race inc) subpop(dom) seed(321) generate(a_) estimator(aipw)
quietly count if dom & t_fold != a_fold
post `R' ("B") ("tmle_aipw_folds") (0) (r(N)) (r(N)) (0) (r(N) == 0)

* B11 strictfolds with an exactly balanced foldvar() changes nothing
use "`fx'/C5_two_psu.dta", clear
quietly svyset psu [pw=wt], strata(stratum)
quietly svytmle Y, treatment(A) covariates(age i.sex i.race inc) foldvar(fold)
scalar b11 = _b[ATE]
scalar s11 = _se[ATE]
local ex11 = e(fold_exact)
quietly svytmle Y, treatment(A) covariates(age i.sex i.race inc) foldvar(fold) strictfolds
local d = abs(_b[ATE] - scalar(b11)) + abs(_se[ATE] - scalar(s11)) + (`ex11' != 1)
post `R' ("B") ("strict_noop") (scalar(b11)) (_b[ATE]) (`d') (0) (`d' == 0)

* B12 strictfolds with random folds: folds(3) on 3 PSUs per stratum is exact
use "`fx'/C3b_nested_whole.dta", clear
quietly svyset psu [pw=wt], strata(stratum)
quietly svytmle Y, treatment(A) covariates(age i.sex i.race inc) folds(3) strictfolds seed(9) generate(z_)
local ok = (e(fold_exact) == 1) & (e(V_eff) == 3)
tempname fp
matrix `fp' = e(fold_psu)
local ok = `ok' & (`fp'[1,1] == 15) & (`fp'[1,2] == 15) & (`fp'[1,3] == 15)
post `R' ("B") ("strict_exact_draw") (1) (`ok') (1 - `ok') (0) (`ok')

* =====================================================================
* Part C: error paths (each must fail with the given return code)
* =====================================================================
di as txt _n "{hline 78}" _n as res "Part C: error paths"
use "`fx'/C2_nested_dom.dta", clear
quietly svyset psu [pw=wt], strata(stratum)
local cov "age i.sex i.race inc"
local tests ""
capture svytmle Y if dom, treatment(A) covariates(`cov')
post `R' ("C") ("if_rejected") (101) (_rc) (abs(_rc - 101)) (0) (_rc == 101)
capture svytmle Y, treatment(Y) covariates(`cov')
post `R' ("C") ("y_eq_a") (198) (_rc) (abs(_rc - 198)) (0) (_rc == 198)
capture svytmle Y, treatment(A) covariates(age A)
post `R' ("C") ("a_in_cov") (198) (_rc) (abs(_rc - 198)) (0) (_rc == 198)
capture svytmle Y, treatment(A) covariates(`cov') gbound(0.6)
post `R' ("C") ("gbound_bad") (198) (_rc) (abs(_rc - 198)) (0) (_rc == 198)
capture svytmle Y, treatment(A) covariates(`cov') nuisance(foo)
post `R' ("C") ("nuis_bad") (198) (_rc) (abs(_rc - 198)) (0) (_rc == 198)
capture svytmle Y, treatment(A) covariates(`cov') folds(1)
post `R' ("C") ("folds_bad") (198) (_rc) (abs(_rc - 198)) (0) (_rc == 198)
preserve
quietly replace age = . in 5
capture svytmle Y, treatment(A) covariates(`cov') subpop(dom)
local rc = _rc
quietly replace dom = 0 in 5
capture svytmle Y, treatment(A) covariates(`cov') subpop(dom)
local rc2 = _rc
restore
post `R' ("C") ("miss_in_dom") (416) (`rc') (abs(`rc' - 416)) (0) (`rc' == 416)
post `R' ("C") ("miss_out_dom_ok") (0) (`rc2') (`rc2') (0) (`rc2' == 0)
preserve
quietly replace Y = 2 in 5
capture svytmle Y, treatment(A) covariates(`cov')
local rc = _rc
restore
post `R' ("C") ("y_not01") (450) (`rc') (abs(`rc' - 450)) (0) (`rc' == 450)
preserve
quietly replace stratum = 99 if stratum == 2 & psu == 1
capture svytmle Y, treatment(A) covariates(`cov')
local rc = _rc
restore
post `R' ("C") ("single_psu") (460) (`rc') (abs(`rc' - 460)) (0) (`rc' == 460)
preserve
quietly replace fold = 1 if stratum == 3 & psu == 1 & _n == 2 * floor(_n / 2)
quietly replace fold = 2 if stratum == 3 & psu == 1 & _n != 2 * floor(_n / 2)
capture svytmle Y, treatment(A) covariates(`cov') subpop(dom) foldvar(fold)
local rc = _rc
restore
post `R' ("C") ("fold_not_psu") (459) (`rc') (abs(`rc' - 459)) (0) (`rc' == 459)
preserve
quietly svyset, clear
capture svytmle Y, treatment(A) covariates(`cov')
local rc = _rc
restore
post `R' ("C") ("not_svyset") (119) (`rc') (abs(`rc' - 119)) (0) (`rc' == 119)


* single-fold domain (every stratum has one domain PSU) -> error, as in R
quietly gen byte d1 = (psu == 1)
capture svytmle Y, treatment(A) covariates(`cov') subpop(d1)
post `R' ("C") ("single_fold") (459) (_rc) (abs(_rc - 459)) (0) (_rc == 459)
* subpop variable with missing values -> error
preserve
quietly replace dom = . in 7
capture svytmle Y, treatment(A) covariates(`cov') subpop(dom)
local rc = _rc
restore
post `R' ("C") ("subpop_missing") (416) (`rc') (abs(`rc' - 416)) (0) (`rc' == 416)
* a domain row with a missing weight -> error (no silent drop)
preserve
quietly replace wt = . if dom == 1 in 1/50
capture svytmle Y, treatment(A) covariates(`cov') subpop(dom)
local rc = _rc
restore
post `R' ("C") ("dom_missing_design") (416) (`rc') (abs(`rc' - 416)) (0) (`rc' == 416)
* all weights zero in the domain -> error
preserve
quietly replace wt = 0 if dom == 1
capture svytmle Y, treatment(A) covariates(`cov') subpop(dom)
local rc = _rc
restore
post `R' ("C") ("zero_wt_domain") (2000) (`rc') (abs(`rc' - 2000)) (0) (`rc' == 2000)
* svyset without a pweight -> r(101) with a specific message
preserve
quietly svyset psu, strata(stratum)
capture svytmle Y, treatment(A) covariates(`cov') subpop(dom)
local rc = _rc
restore
post `R' ("C") ("no_pweight") (101) (`rc') (abs(`rc' - 101)) (0) (`rc' == 101)
* a typo in the subpop() variable name -> Stata's own r(111)
capture svytmle Y, treatment(A) covariates(`cov') subpop(dmo)
post `R' ("C") ("subpop_typo") (111) (_rc) (abs(_rc - 111)) (0) (_rc == 111)

* strictfolds: random folds impossible (2-3 domain PSUs per stratum, V = 5)
use "`fx'/C2_nested_dom.dta", clear
quietly svyset psu [pw=wt], strata(stratum)
capture svytmle Y, treatment(A) covariates(`cov') subpop(dom) strictfolds
post `R' ("C") ("strict_auto_fail") (459) (_rc) (abs(_rc - 459)) (0) (_rc == 459)
* strictfolds: an unbalanced foldvar() is rejected (R's C2 folds are uneven)
capture svytmle Y, treatment(A) covariates(`cov') subpop(dom) foldvar(fold) strictfolds
post `R' ("C") ("strict_fv_fail") (459) (_rc) (abs(_rc - 459)) (0) (_rc == 459)
* unknown estimator
capture svytmle Y, treatment(A) covariates(`cov') subpop(dom) estimator(foo)
post `R' ("C") ("estimator_bad") (198) (_rc) (abs(_rc - 198)) (0) (_rc == 198)

* =====================================================================
* summary
* =====================================================================
postclose `R'
use `results', clear
local nskip : word count `skipped'
local nmiss : word count `missing'
if `nskip' | `nmiss' local outcsv "`repo'/cert/cert_results_partial.csv"
else local outcsv "`repo'/cert/cert_results.csv"
export delimited using "`outcsv'", replace
quietly count if !pass
local nfail = r(N)
local nexpect = 46*`nrun' + 35
di as txt _n "{hline 78}"
di as txt "Cases run: " as res `nrun' as txt " of " as res `ncase' _c
if `nskip' di as txt "  (skipped, fixtures not distributed: `skipped')"
else di
di as txt "Certification: " as res _N as txt " checks, " ///
    as res _N - `nfail' as txt " passed, " as res `nfail' as txt " failed"
if `nmiss' {
    di as err "missing shipped fixture(s): `missing'"
    di as err "CERTIFICATION FAILED"
    exit 459
}
if _N != `nexpect' {
    di as err "expected `nexpect' checks (46 per case run + 35), got " _N
    di as err "CERTIFICATION FAILED"
    exit 459
}
quietly summarize absdiff if !inlist(key, "df", "V_eff", "n", "n_domain", "n_psu", "n_strata") ///
    & !inlist(key, "fold_exact", "n_uneven", "aipw_df", "aipw_V_eff", "aipw_fold_exact",     ///
    "aipw_n_uneven") & !inlist(case, "B", "C"), meanonly
di as txt "Largest |Stata - R| over numeric R-equivalence checks: " as res %9.2e r(max)
if `nfail' {
    list case key r_value s_value absdiff tol if !pass, noobs sep(0)
    di as err "CERTIFICATION FAILED"
    exit 459
}
if `nskip' di as res "CERTIFICATION PASSED (`nrun' of `ncase' cases)"
else di as res "CERTIFICATION PASSED"
