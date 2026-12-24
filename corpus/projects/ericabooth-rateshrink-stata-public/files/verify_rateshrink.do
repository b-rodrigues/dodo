* ==========================================================================
* verify_rateshrink.do: verification of rateshrink v0.3.0, beyond the unit
* tests in test_rateshrink.do. Four parts:
*   A  the paper's example data: rateshrink against an R reference
*      (verify_rateshrink_reference.R) that fits the prior by the method of
*      moments the help file documents, by maximum likelihood with VGAM as
*      the paper's R code does (checked against method(ml) and prior()),
*      and by negative binomial maximum likelihood (checked against
*      type(ebgamma) method(ml))
*   B  simulation: recovery of a known prior, coverage of the posterior
*      intervals, and calibration of pbelow() across many draws, for
*      method(mm) and method(ml)
*   C  edge cases: clear errors or documented behavior
*   D  every example in rateshrink.sthlp, run as written
*
* Run in batch from a scratch folder. Settings come from globals, so a short
* wrapper do-file can set them and then run this file:
*   global rs_pkgroot   "<rateshrink folder>"     (default: findfile)
*   global rs_materials "<BetaBinomialPaperMaterials folder>"
*                        (default: a sibling of the rateshrink folder)
*   global rs_rscript   "<path to Rscript>"       (default: Rscript)
*   global rs_rlib      "<extra R library>"       (default: none)
*   global rs_reps      "<simulation draws>"      (default: 200)
* Part A runs Rscript through -shell- when the reference files are not yet
* in the current folder; it needs the R packages VGAM and readxl. If the
* materials or R are missing, Part A is skipped and the summary says so.
* The log ends with pass and fail counts; any failure exits with r(9).
* ==========================================================================
version 16.0
clear all
set more off

if `"$rs_pkgroot"' == "" {
    capture confirm file `"`c(pwd)'/rateshrink.ado"'
    if !_rc global rs_pkgroot `"`c(pwd)'"'
    else {
        findfile rateshrink.ado
        global rs_pkgroot = substr(`"`r(fn)'"', 1, strlen(`"`r(fn)'"') - strlen("/rateshrink.ado"))
    }
}
if `"$rs_materials"' == "" global rs_materials `"$rs_pkgroot/../BetaBinomialPaperMaterials"'
if `"$rs_rscript"' == ""   global rs_rscript "Rscript"
if `"$rs_reps"' == ""      global rs_reps 200
adopath ++ `"$rs_pkgroot"'
which rateshrink
display as text "Stata " c(stata_version) ", varabbrev " c(varabbrev) ", work folder `c(pwd)'"

global v_pass 0
global v_fail 0
global v_faillist ""
capture program drop vcheck
program define vcheck
    * vcheck "label" : <assert expression> [if]
    gettoken lab 0 : 0
    gettoken colon 0 : 0
    capture assert `0'
    if _rc {
        global v_fail = $v_fail + 1
        global v_faillist `"$v_faillist | `lab'"'
        display as error "  FAIL  `lab'"
    }
    else {
        global v_pass = $v_pass + 1
        display as text "  pass  `lab'"
    }
end

* ==========================================================================
* Part A: the paper's example data against the R reference
* ==========================================================================
display as text _n "{hline 78}" _n "PART A: paper example data, rateshrink versus R (VGAM, nlm)" _n "{hline 78}"
local A_start = $v_pass + $v_fail
local A_skip 0
capture confirm file "verify_reference_units.csv"
if _rc {
    capture confirm file `"$rs_materials/Example data.xlsx"'
    if !_rc {
        shell "$rs_rscript" "$rs_pkgroot/verify_rateshrink_reference.R" "$rs_materials" "`c(pwd)'" "$rs_rlib"
    }
}
capture confirm file "verify_reference_units.csv"
if _rc {
    display as error "Part A skipped: no R reference (need $rs_materials, Rscript, VGAM, readxl)"
    local A_skip 1
}
if !`A_skip' {
    import delimited using "verify_reference_params.csv", clear varnames(1) case(preserve) asdouble
    local keys
    forvalues i = 1/`=_N' {
        local k = key[`i']
        local keys `keys' `k'
        tempfile R_`k'
        local file_`k' = file[`i']
        local ycol_`k' = ycol[`i']
        local thr_`k'  = thr[`i']
        foreach v in N a_mom b_mom a_ml b_ml minn_mom minn_ml ll_ml a_nb b_nb ll_nb {
            local `v'_`k' = `v'[`i']
        }
    }
    import delimited using "verify_reference_units.csv", clear varnames(1) case(preserve) asdouble
    foreach k of local keys {
        preserve
        quietly keep if key == "`k'"
        save `R_`k''
        restore
    }
    * the R reference reproduces the paper's published prior for Most-Mod on
    * the 99 counties (Fig. 3 of the paper: alpha = 31.53, beta = 47.53)
    vcheck "R reference: paper alpha 31.53" : abs(`a_ml_orig_mm' - 31.53) < 0.005
    vcheck "R reference: paper beta 47.53"  : abs(`b_ml_orig_mm' - 47.53) < 0.005

    foreach k of local keys {
        display as text _n "--- `k': `file_`k'', success(`ycol_`k''), threshold(`thr_`k'')"
        import excel using `"$rs_materials/`file_`k''"', firstrow clear
        gen long row = _n
        keep if total > 0
        rateshrink, success(`ycol_`k'') denominator(total) generate(shr) ci(95) ///
            rel(rel) adams(adams) threshold(`thr_`k'') pbelow(pbelow) minrel(0.7) id(ClinicID)
        local a = r(alpha)
        local b = r(beta)
        local minn = r(minn)
        vcheck "`k': N"                 : r(N) == `N_`k''
        vcheck "`k': MoM alpha = R"      : reldif(`a', `a_mom_`k'') < 1e-9
        vcheck "`k': MoM beta = R"       : reldif(`b', `b_mom_`k'') < 1e-9
        vcheck "`k': minrel(0.7) caseload = R" : `minn' == `minn_mom_`k''
        merge 1:1 row using `R_`k'', keep(match master using) keepusing(mom_* ml_* nb_*)
        quietly count if _merge != 3
        vcheck "`k': every unit matched in R" : r(N) == 0
        drop _merge
        vcheck "`k': shrunken rate = R"  : reldif(shr, mom_shr) < 1e-9
        vcheck "`k': 95% lower = R qbeta" : abs(shr_lb - mom_lb) < 1e-8
        vcheck "`k': 95% upper = R qbeta" : abs(shr_ub - mom_ub) < 1e-8
        vcheck "`k': rel() = R"          : reldif(rel, mom_rel) < 1e-9
        vcheck "`k': adams() = R"        : reldif(adams, mom_adams) < 1e-9
        vcheck "`k': pbelow() = R pbeta" : abs(pbelow - mom_pbelow) < 1e-9

        * method(ml): the paper's own fit. VGAM stops at a looser tolerance
        * than rateshrink, so alpha and beta are compared at 1e-4 and the
        * log likelihood must be at least as high as VGAM's; per-unit
        * results agree to 1e-5.
        rateshrink, success(`ycol_`k'') denominator(total) generate(mshr) ci(95) method(ml) ///
            rel(mrel) adams(madams) threshold(`thr_`k'') pbelow(mpbelow) minrel(0.7)
        local A = r(alpha)
        local B = r(beta)
        vcheck "`k': ml converged, no floor or fallback" : r(converged) == 1 & r(floor) == 0 & r(fallback) == 0
        vcheck "`k': ml alpha = VGAM (1e-4)"  : reldif(`A', `a_ml_`k'') < 1e-4
        vcheck "`k': ml beta = VGAM (1e-4)"   : reldif(`B', `b_ml_`k'') < 1e-4
        vcheck "`k': ml log likelihood >= VGAM's, within 1e-6" : r(ll) >= `ll_ml_`k'' - 1e-9 & r(ll) - `ll_ml_`k'' < 1e-6
        vcheck "`k': ml minrel(0.7) caseload = R" : r(minn) == `minn_ml_`k''
        vcheck "`k': ml shrunken rate = R (1e-5)" : abs(mshr - ml_shr) < 1e-5
        vcheck "`k': ml 95% interval = R qbeta (1e-5)" : abs(mshr_lb - ml_lb) < 1e-5 & abs(mshr_ub - ml_ub) < 1e-5
        vcheck "`k': ml rel() = R (1e-5)"    : abs(mrel - ml_rel) < 1e-5
        vcheck "`k': ml adams() = R (1e-5)"  : abs(madams - ml_adams) < 1e-5
        vcheck "`k': ml pbelow() = R (1e-5)" : abs(mpbelow - ml_pbelow) < 1e-5
        if "`k'" == "orig_mm" {
            vcheck "orig_mm: method(ml) gives the paper's alpha 31.53" : round(`A', 0.01) == 31.53
            vcheck "orig_mm: method(ml) gives the paper's beta 47.53"  : round(`B', 0.01) == 47.53
        }
        * an independent fit in Stata with -mlexp- (beta-binomial log
        * likelihood, alpha = exp(la), beta = exp(lb)) agrees
        quietly mlexp (lngamma(`ycol_`k'' + exp({la=`=ln(`a')'})) + lngamma(total - `ycol_`k'' + exp({lb=`=ln(`b')'})) ///
            - lngamma(total + exp({la}) + exp({lb})) - lngamma(exp({la})) - lngamma(exp({lb}))  ///
            + lngamma(exp({la}) + exp({lb}))), technique(nr)
        vcheck "`k': ml alpha = Stata mlexp (1e-5)" : reldif(exp(_b[la:_cons]), `A') < 1e-5
        vcheck "`k': ml beta = Stata mlexp (1e-5)"  : reldif(exp(_b[lb:_cons]), `B') < 1e-5

        * prior(): R's ML prior, typed in, gives R's numbers to 1e-9
        rateshrink, success(`ycol_`k'') denominator(total) generate(pshr) ci(95) ///
            prior(`a_ml_`k'' `b_ml_`k'') rel(prel) adams(padams) threshold(`thr_`k'') pbelow(ppbelow)
        vcheck "`k': prior() stored as given" : reldif(r(alpha), `a_ml_`k'') < 1e-12 & reldif(r(beta), `b_ml_`k'') < 1e-12 & "`r(method)'" == "prior"
        vcheck "`k': prior() shrunken rate = R (1e-9)" : reldif(pshr, ml_shr) < 1e-9
        vcheck "`k': prior() 95% interval = R qbeta (1e-8)" : abs(pshr_lb - ml_lb) < 1e-8 & abs(pshr_ub - ml_ub) < 1e-8
        vcheck "`k': prior() rel() = R (1e-9)" : reldif(prel, ml_rel) < 1e-9
        vcheck "`k': prior() adams() = R (1e-9)" : reldif(padams, ml_adams) < 1e-9
        vcheck "`k': prior() pbelow() = R (1e-9)" : abs(ppbelow - ml_pbelow) < 1e-9

        * type(ebgamma) method(ml): the counts against the denominator as
        * exposure, negative binomial fit; R reference by nlm() on dnbinom()
        rateshrink, success(`ycol_`k'') denominator(total) generate(gshr) ci(95) type(ebgamma) method(ml)
        local GA = r(alpha)
        local GB = r(beta)
        vcheck "`k': ebgamma ml alpha = R (1e-5)" : reldif(`GA', `a_nb_`k'') < 1e-5
        vcheck "`k': ebgamma ml beta = R (1e-5)"  : reldif(`GB', `b_nb_`k'') < 1e-5
        vcheck "`k': ebgamma ml log likelihood >= R's, within 1e-7" : r(ll) >= `ll_nb_`k'' - 1e-9 & r(ll) - `ll_nb_`k'' < 1e-7
        vcheck "`k': ebgamma ml shrunken rate and interval = R (1e-6)" : reldif(gshr, nb_shr) < 1e-6 & reldif(gshr_lb, nb_lb) < 1e-6 & reldif(gshr_ub, nb_ub) < 1e-6
        quietly nbreg `ycol_`k'', exposure(total)
        vcheck "`k': ebgamma ml = Stata nbreg (1e-5)" : reldif(1/e(alpha), `GA') < 1e-5 & reldif((1/e(alpha))/exp(_b[_cons]), `GB') < 1e-5

        * how far rateshrink's moment prior is from the paper's ML prior
        gen double drel = abs(rel - ml_rel)
        gen double dpb  = abs(pbelow - ml_pbelow)
        gen double dshr = abs(shr - ml_shr)
        quietly summarize drel, meanonly
        local mdrel = r(max)
        quietly summarize dpb, meanonly
        local mdpb = r(max)
        quietly summarize dshr, meanonly
        local mdshr = r(max)
        display as text "    prior size M: moments " %7.2f `a' + `b' "   ML " %7.2f `a_ml_`k'' + `b_ml_`k''  ///
            "   ratio " %5.3f (`a' + `b')/(`a_ml_`k'' + `b_ml_`k'')
        display as text "    max |difference| moments vs ML: rel " %6.4f `mdrel' "   pbelow " %6.4f `mdpb' ///
            "   shrunken rate " %6.4f `mdshr'
        display as text "    minrel(0.7) caseload: moments " `minn' "   ML " `minn_ml_`k''
        * a documented difference, not an error; bound it so a change shows
        vcheck "`k': moments vs ML reliability within 0.10" : `mdrel' < 0.10
    }
}
local A_n = $v_pass + $v_fail - `A_start'

* ==========================================================================
* Part B: simulation
* ==========================================================================
display as text _n "{hline 78}" _n "PART B: simulation, $rs_reps draws per design" _n "{hline 78}"
local B_start = $v_pass + $v_fail
set seed 20261219
tempfile s1 s2 s3 s4 s5
tempname h
* B1: Beta-binomial, 100 units, caseloads 10 to 500 skewed small,
*     true prior Beta(8, 32): mean 0.20, M = 40
postfile `h' a b cov95 cov90 pbhat pbtrue using `s1'
forvalues r = 1/$rs_reps {
    quietly {
        clear
        set obs 100
        gen n = 10 + int(490*runiform()^2)
        gen p = rbeta(8, 32)
        gen y = rbinomial(n, p)
        rateshrink, success(y) denominator(n) generate(s) ci(95) threshold(0.2) pbelow(pb)
        local a = r(alpha)
        local b = r(beta)
        rateshrink, success(y) denominator(n) generate(t) ci(90)
        gen c95 = inrange(p, s_lb, s_ub)
        gen c90 = inrange(p, t_lb, t_ub)
        gen below = p < 0.2
        foreach v in c95 c90 pb below {
            summarize `v', meanonly
            local m_`v' = r(mean)
        }
        post `h' (`a') (`b') (`m_c95') (`m_c90') (`m_pb') (`m_below')
    }
}
postclose `h'
use `s1', clear
gen M = a + b
gen mean = a/M
quietly summarize M, detail
local medM = r(p50)
quietly summarize mean
local mmean = r(mean)
foreach v in cov95 cov90 pbhat pbtrue {
    quietly summarize `v'
    local `v' = r(mean)
}
display as text "B1 ebbeta: median M " %6.2f `medM' " (true 40), mean prior mean " %6.4f `mmean' " (true 0.2000)"
display as text "           coverage 95% " %6.4f `cov95' ", 90% " %6.4f `cov90' ///
    "; mean pbelow(0.2) " %6.4f `pbhat' " vs share truly below " %6.4f `pbtrue'
vcheck "B1: median M within 15% of 40"       : abs(`medM'/40 - 1) < 0.15
vcheck "B1: prior mean within 0.005 of 0.20" : abs(`mmean' - 0.2) < 0.005
vcheck "B1: 95% interval coverage 0.93-0.965" : inrange(`cov95', 0.93, 0.965)
vcheck "B1: 90% interval coverage 0.875-0.92" : inrange(`cov90', 0.875, 0.92)
vcheck "B1: pbelow() calibrated within 0.01" : abs(`pbhat' - `pbtrue') < 0.01

* B2: Poisson-gamma, 100 units, exposures 20 to 2,020 skewed small,
*     true prior Gamma(shape 4, rate 20): mean 0.20
postfile `h' a b cov95 using `s2'
forvalues r = 1/$rs_reps {
    quietly {
        clear
        set obs 100
        gen E = 20 + int(2000*runiform()^2)
        gen mu = rgamma(4, 0.05)
        gen y = rpoisson(E*mu)
        rateshrink, success(y) denominator(E) generate(s) type(ebgamma) ci(95)
        local a = r(alpha)
        local b = r(beta)
        gen c95 = inrange(mu, s_lb, s_ub)
        summarize c95, meanonly
        post `h' (`a') (`b') (r(mean))
    }
}
postclose `h'
use `s2', clear
gen mean = a/b
foreach v in a b {
    quietly summarize `v', detail
    local med`v' = r(p50)
}
quietly summarize mean
local mmean = r(mean)
quietly summarize cov95
local cov95 = r(mean)
display as text "B2 ebgamma: median alpha " %6.3f `meda' " (true 4), median beta " %6.3f `medb' ///
    " (true 20), mean prior mean " %6.4f `mmean' ", coverage 95% " %6.4f `cov95'
vcheck "B2: median alpha within 20% of 4"   : abs(`meda'/4 - 1) < 0.20
vcheck "B2: median beta within 20% of 20"   : abs(`medb'/20 - 1) < 0.20
vcheck "B2: prior mean within 0.005 of 0.20" : abs(`mmean' - 0.2) < 0.005
vcheck "B2: 95% interval coverage 0.93-0.965" : inrange(`cov95', 0.93, 0.965)

* B3: few units (12) with small caseloads: the estimated prior is noisy and
*     the intervals, which treat it as known, cover less than nominal.
*     Reported as a caution for users; the check is only that every draw
*     runs. (In R, VGAM's maximum-likelihood fit does about as badly on this
*     design, so the cause is the small number of units, not the moments.)
postfile `h' M cov95 using `s3'
forvalues r = 1/$rs_reps {
    quietly {
        clear
        set obs 12
        gen n = 5 + int(45*runiform())
        gen p = rbeta(8, 32)
        gen y = rbinomial(n, p)
        rateshrink, success(y) denominator(n) generate(s) ci(95)
        local M = r(alpha) + r(beta)
        gen c95 = inrange(p, s_lb, s_ub)
        summarize c95, meanonly
        post `h' (`M') (r(mean))
    }
}
postclose `h'
use `s3', clear
quietly summarize M, detail
local p10 = r(p10)
local p50 = r(p50)
local p90 = r(p90)
quietly summarize cov95
local cov95 = r(mean)
quietly count if M > 1e5
local nfloor = r(N)
display as text "B3 ebbeta, 12 units, n 5-49: M 10th/50th/90th percentile " %8.1f `p10' " " %8.1f `p50' " " %10.1f `p90' " (true 40)"
display as text "           draws with no detectable variance (M near 1e6): " `nfloor' " of $rs_reps; coverage 95% " %6.4f `cov95'
quietly count
vcheck "B3: every draw runs" : r(N) == $rs_reps

* B4: method(ml) against method(mm) on the same draws: 50 units, caseloads
*     5 to 500 skewed small, true prior Beta(8, 32), M = 40
postfile `h' Mmm Mml cov95mm cov95ml rc floor fallback using `s4'
forvalues r = 1/$rs_reps {
    quietly {
        clear
        set obs 50
        gen n = 5 + int(495*runiform()^2)
        gen p = rbeta(8, 32)
        gen y = rbinomial(n, p)
        rateshrink, success(y) denominator(n) generate(s) ci(95)
        local Mmm = r(M)
        gen c95mm = inrange(p, s_lb, s_ub)
        capture rateshrink, success(y) denominator(n) generate(t) ci(95) method(ml)
        local rc = _rc
        if `rc' == 0 {
            local Mml = r(M)
            local fl = r(floor)
            local fb = r(fallback)
            gen c95ml = inrange(p, t_lb, t_ub)
        }
        else {
            local Mml = .
            local fl = .
            local fb = .
            gen c95ml = .
        }
        summarize c95mm, meanonly
        local cmm = r(mean)
        summarize c95ml, meanonly
        post `h' (`Mmm') (`Mml') (`cmm') (r(mean)) (`rc') (`fl') (`fb')
    }
}
postclose `h'
use `s4', clear
quietly count if rc != 0
local nfail = r(N)
foreach m in mm ml {
    quietly summarize M`m', detail
    local med`m' = r(p50)
    gen double e`m' = abs(ln(M`m'/40))
    quietly summarize e`m'
    local e`m' = r(mean)
    quietly summarize cov95`m'
    local c`m' = r(mean)
}
quietly count if floor == 1
local nfl = r(N)
display as text "B4 ebbeta, 50 units: median M  moments " %6.2f `medmm' "  ML " %6.2f `medml' " (true 40)"
display as text "           mean |ln(M/40)|  moments " %6.3f `emm' "  ML " %6.3f `eml' ///
    "; coverage 95%  moments " %6.4f `cmm' "  ML " %6.4f `cml'
display as text "           ML errors " `nfail' ", ML floor " `nfl' " of $rs_reps draws"
vcheck "B4: method(ml) runs in every draw"       : `nfail' == 0
vcheck "B4: ML median M within 15% of 40"        : abs(`medml'/40 - 1) < 0.15
vcheck "B4: ML estimates M more precisely than moments" : `eml' < `emm'
vcheck "B4: ML 95% interval coverage 0.92-0.965" : inrange(`cml', 0.92, 0.965)

* B5: method(ml) for ebgamma, the design of B2
postfile `h' a b cov95 using `s5'
forvalues r = 1/$rs_reps {
    quietly {
        clear
        set obs 100
        gen E = 20 + int(2000*runiform()^2)
        gen mu = rgamma(4, 0.05)
        gen y = rpoisson(E*mu)
        rateshrink, success(y) denominator(E) generate(s) type(ebgamma) ci(95) method(ml)
        local a = r(alpha)
        local b = r(beta)
        gen c95 = inrange(mu, s_lb, s_ub)
        summarize c95, meanonly
        post `h' (`a') (`b') (r(mean))
    }
}
postclose `h'
use `s5', clear
foreach v in a b {
    quietly summarize `v', detail
    local med`v' = r(p50)
}
quietly summarize cov95
local cov95 = r(mean)
display as text "B5 ebgamma ML: median alpha " %6.3f `meda' " (true 4), median beta " %6.3f `medb' ///
    " (true 20), coverage 95% " %6.4f `cov95'
vcheck "B5: ML median alpha within 15% of 4"   : abs(`meda'/4 - 1) < 0.15
vcheck "B5: ML median beta within 15% of 20"   : abs(`medb'/20 - 1) < 0.15
vcheck "B5: ML 95% interval coverage 0.93-0.965" : inrange(`cov95', 0.93, 0.965)
local B_n = $v_pass + $v_fail - `B_start'

* ==========================================================================
* Part C: edge cases
* ==========================================================================
display as text _n "{hline 78}" _n "PART C: edge cases" _n "{hline 78}"
local C_start = $v_pass + $v_fail
* C1 zero denominator: error 459; with if n > 0 the unit is left out, as
*    the paper's R code leaves it out
clear
input y n
0 0
3 10
5 20
9 30
end
capture rateshrink, success(y) denominator(n) generate(c1)
vcheck "C1 n = 0 -> r(459)" : `=_rc' == 459
rateshrink if n > 0, success(y) denominator(n) generate(c1)
vcheck "C1 if n > 0 leaves the unit out" : r(N) == 3 & missing(c1[1])
* C2 missing values drop out of the sample
replace n = . in 1
rateshrink, success(y) denominator(n) generate(c2)
vcheck "C2 missing n leaves the unit out" : r(N) == 3 & missing(c2[1])
* C3 one unit is an error; two run
capture rateshrink in 2, success(y) denominator(n) generate(c3)
vcheck "C3 one unit -> r(2001)" : `=_rc' == 2001
rateshrink in 2/3, success(y) denominator(n) generate(c3)
vcheck "C3 two units run" : r(N) == 2
* C4 all zero, all full: error 459, nothing created
clear
input y n
0 10
0 20
0 30
end
capture rateshrink, success(y) denominator(n) generate(c4)
vcheck "C4 all zero -> r(459)" : `=_rc' == 459
capture confirm variable c4, exact
vcheck "C4 nothing created" : `=_rc' != 0
capture rateshrink, success(y) denominator(n) generate(c4) type(ebgamma)
vcheck "C4 all zero ebgamma -> r(459)" : `=_rc' == 459
replace y = n
capture rateshrink, success(y) denominator(n) generate(c4)
vcheck "C4 all full -> r(459)" : `=_rc' == 459
* C5 identical proportions: floor, M = 1e6 - 1, finite intervals
clear
input y n
1 10
2 20
3 30
10 100
end
rateshrink, success(y) denominator(n) generate(c5) ci(95) rel(r5)
vcheck "C5 identical rates: M = 999999" : reldif(r(alpha) + r(beta), 999999) < 1e-9
vcheck "C5 identical rates: shrunken = grand mean" : reldif(c5, 0.1) < 1e-9
vcheck "C5 identical rates: intervals finite and ordered" : c5_lb < c5 & c5 < c5_ub & !missing(c5_lb, c5_ub)
* C6 rates only at 0 and 1: documented fallback to Beta(1, 1)
clear
input y n
0 50
50 50
0 50
50 50
end
rateshrink, success(y) denominator(n) generate(c6) rel(r6)
vcheck "C6 rates at 0 and 1 only: Beta(1, 1) fallback" : r(alpha) == 1 & r(beta) == 1
* C7 very large caseloads and n = 1 units
clear
input double y double n
100000000 1000000000
300000000 1000000000
1 1
0 1
150 600
40 300
end
rateshrink, success(y) denominator(n) generate(c7) ci(95) rel(r7) adams(a7) threshold(0.2) pbelow(p7)
vcheck "C7 huge n and n = 1: all results finite" : !missing(c7, c7_lb, c7_ub, r7, a7, p7)
vcheck "C7 n = 1 units shrink inside (0, 1)" : c7 > 0 & c7 < 1 if n == 1
vcheck "C7 huge-n units barely move" : abs(c7 - y/n) < 1e-6 if n == 1e9
* C8 non-integer counts are accepted (pseudo-counts; see help Remarks)
clear
input y n
2.5 10
4 20.5
6 30
20.25 100
end
rateshrink, success(y) denominator(n) generate(c8)
vcheck "C8 non-integer counts run" : !missing(c8)
* C9 success > denominator, negative success
clear
input y n
12 10
2 20
6 30
end
capture rateshrink, success(y) denominator(n) generate(c9)
vcheck "C9 y > n under ebbeta -> r(459)" : `=_rc' == 459
rateshrink, success(y) denominator(n) generate(c9) type(ebgamma)
vcheck "C9 y > n allowed under ebgamma" : r(N) == 3
replace y = -1 in 1
capture rateshrink, success(y) denominator(n) generate(c9b) type(ebgamma)
vcheck "C9 negative y -> r(459)" : `=_rc' == 459
* C10 names: taken name, weights, by: prefix, abbreviations
clear
set obs 20
gen n = 10 + _n
gen y = mod(_n, 6)
gen pshrunk_long = 1
gen rel_existing = 1
foreach ab in on off {
    set varabbrev `ab'
    capture rateshrink, success(y) denominator(n) generate(pshrunk) rel(rel) ci(90)
    vcheck "C10 varabbrev `ab': prefixes of existing names are new names" : `=_rc' == 0
    capture confirm variable pshrunk pshrunk_lb pshrunk_ub rel, exact
    vcheck "C10 varabbrev `ab': variables created with exact names" : `=_rc' == 0
    capture drop pshrunk pshrunk_lb pshrunk_ub rel
}
set varabbrev on
capture rateshrink, success(y) denominator(n) generate(pshrunk_long)
vcheck "C10 existing generate() -> r(110)" : `=_rc' == 110
capture rateshrink [fweight = n], success(y) denominator(n) generate(w10)
vcheck "C10 weights -> r(101)" : `=_rc' == 101
gen g = mod(_n, 2)
capture by g, sort: rateshrink, success(y) denominator(n) generate(b10)
vcheck "C10 by: prefix -> r(190)" : `=_rc' == 190
* C11 data in memory: sort order and existing variables unchanged, no
*     leftover temporary variables
clear
set seed 11
set obs 40
gen id = 41 - _n
gen n = 5 + int(200*runiform())
gen y = rbinomial(n, 0.3)
datasignature
local sig0 = r(datasignature)
quietly describe, varlist
local vars0 `r(varlist)'
rateshrink, success(y) denominator(n) generate(c11) ci(95) rel(r11) adams(a11) threshold(0.3) pbelow(p11)
local a0 = r(alpha)
quietly describe, varlist
local vars1 `r(varlist)'
local added : list vars1 - vars0
local want c11 c11_lb c11_ub r11 a11 p11
local same : list added === want
vcheck "C11 only the requested variables added" : `same' == 1
preserve
drop c11 r11 a11 p11 c11_lb c11_ub
datasignature
vcheck "C11 existing data unchanged" : "`r(datasignature)'" == "`sig0'"
restore
vcheck "C11 sort order unchanged" : id == 41 - _n
* C12 row order does not change the prior or any unit's result
gen double u = runiform()
sort u
rateshrink, success(y) denominator(n) generate(c12) ci(95)
vcheck "C12 shuffled rows: same prior" : reldif(r(alpha), `a0') < 1e-12
vcheck "C12 shuffled rows: same shrunken rates" : reldif(c12, c11) < 1e-12
* C13 if equals running on the kept subset
rateshrink if id <= 20, success(y) denominator(n) generate(c13)
local a13 = r(alpha)
preserve
keep if id <= 20
rateshrink, success(y) denominator(n) generate(c13b)
vcheck "C13 if = keep if" : reldif(r(alpha), `a13') < 1e-12 & reldif(c13, c13b) < 1e-12
restore
* C14 ebgamma: rescaling exposure rescales the rates exactly
gen double nk = n/1000
rateshrink, success(y) denominator(n)  generate(c14)  type(ebgamma) ci(95)
rateshrink, success(y) denominator(nk) generate(c14k) type(ebgamma) ci(95)
vcheck "C14 ebgamma exposure units: rates scale by 1000" : reldif(c14k, 1000*c14) < 1e-9 & reldif(c14k_ub, 1000*c14_ub) < 1e-9
* C15 method(ml) is invariant to row order, if = keep if, and exposure units
rateshrink, success(y) denominator(n) generate(c15) method(ml)
local a15 = r(alpha)
sort id
rateshrink, success(y) denominator(n) generate(c15s) method(ml)
vcheck "C15 ml: shuffled rows give the same prior" : reldif(r(alpha), `a15') < 1e-9 & reldif(c15s, c15) < 1e-9
rateshrink if id <= 25, success(y) denominator(n) generate(c15i) method(ml)
local a15i = r(alpha)
preserve
keep if id <= 25
rateshrink, success(y) denominator(n) generate(c15k) method(ml)
vcheck "C15 ml: if = keep if" : reldif(r(alpha), `a15i') < 1e-9 & reldif(c15i, c15k) < 1e-9
restore
rateshrink, success(y) denominator(n)  generate(c15g)  type(ebgamma) method(ml)
local g15 = r(alpha)
rateshrink, success(y) denominator(nk) generate(c15gk) type(ebgamma) method(ml)
vcheck "C15 ml ebgamma: exposure units rescale the rates" : reldif(r(alpha), `g15') < 1e-7 & reldif(c15gk, 1000*c15g) < 1e-7
* C16 method(ml) boundaries and failures
clear
input y n
 1  10
 2  20
 3  30
10 100
end
rateshrink, success(y) denominator(n) generate(c16) method(ml) ci(95) rel(r16)
vcheck "C16 ml, identical rates: floor, M = 999999 at the pooled rate" : r(floor) == 1 & reldif(r(M), 999999) < 1e-9 & reldif(r(mean), 0.1) < 1e-12
vcheck "C16 ml, identical rates: finite intervals" : !missing(c16_lb, c16_ub, r16)
clear
input y n
 0 40
40 40
40 40
 0 40
 0 40
end
rateshrink, success(y) denominator(n) generate(c16b) method(ml)
vcheck "C16 ml, rates at 0 and 1 only: uniform fallback" : r(fallback) == 1 & r(alpha) == 1 & r(beta) == 1
clear
set obs 40
gen n = 1
gen y = runiform() < 0.3
rateshrink, success(y) denominator(n) generate(c16c) method(ml)
vcheck "C16 ml, one trial per unit: floor" : r(floor) == 1
replace y = 0
capture rateshrink, success(y) denominator(n) generate(c16d) method(ml)
vcheck "C16 ml, all zero -> r(459)" : `=_rc' == 459
* C17 method(ml) with huge and tiny caseloads together
clear
input double y double n
100000000 1000000000
300000000 1000000000
1 1
0 1
150 600
40 300
33 90
12 80
end
rateshrink, success(y) denominator(n) generate(c17) method(ml) ci(95) rel(r17)
vcheck "C17 ml: huge n and n = 1 together give finite results" : !missing(c17, c17_lb, c17_ub, r17) & !missing(r(ll))
* C18 prior(): one unit, all-zero data, every option, and the input checks
clear
input y n
0 12
0 30
end
rateshrink in 1, success(y) denominator(n) generate(c18) prior(3 27) ci(95) rel(r18) adams(a18) threshold(0.1) pbelow(p18) minrel(0.5)
vcheck "C18 prior(): one unit, all zero" : r(N) == 1 & reldif(c18[1], 3/42) < 1e-12 & r(minn) == 30
vcheck "C18 prior(): pbelow is the posterior cdf" : reldif(p18[1], ibeta(3, 39, 0.1)) < 1e-12
foreach o in "prior(3)" "prior(3 0)" "prior(-1 3)" "prior(3 .)" "prior(x 3)" "prior(1 2 3)" "prior(3 27) method(ml)" "method(em)" {
    capture rateshrink, success(y) denominator(n) generate(c18x) `o'
    vcheck "C18 `o' -> r(198)" : `=_rc' == 198
}
* C19 method(ml) leaves the user's estimation results alone
sysuse auto, clear
quietly regress price mpg
gen n = 100
gen y = rep78*10
rateshrink, success(y) denominator(n) generate(c19) method(ml)
vcheck "C19 ml: e() unchanged" : "`e(cmd)'" == "regress" & e(N) == 74
local C_n = $v_pass + $v_fail - `C_start'

* ==========================================================================
* Part D: every example in the help file, as written
* ==========================================================================
display as text _n "{hline 78}" _n "PART D: help-file examples" _n "{hline 78}"
local D_start = $v_pass + $v_fail
local nex 0
tempname fh
file open `fh' using `"$rs_pkgroot/rateshrink.sthlp"', read text
file read `fh' line
while r(eof) == 0 {
    if substr(`"`macval(line)'"', 1, 14) == "{phang2}{cmd:." {
        local c = substr(`"`macval(line)'"', 16, .)
        local c = subinstr(`"`macval(c)'"', "}{p_end}", "", 1)
        local ++nex
        local ex`nex' `"`macval(c)'"'
    }
    file read `fh' line
}
file close `fh'
display as text "`nex' example commands found"
vcheck "D found the help examples" : `nex' >= 20
clear
set seed 20260706
forvalues i = 1/`nex' {
    display as text `"  example `i': `macval(ex`i')'"'
    capture noisily `ex`i''
    local rc = _rc
    vcheck "D example `i' runs" : `rc' == 0
}
local D_n = $v_pass + $v_fail - `D_start'

* ==========================================================================
* Summary
* ==========================================================================
display as text _n "{hline 78}"
display as text "rateshrink verification, Stata " c(stata_version)
if `A_skip' display as text "  Part A: SKIPPED (no R reference)"
else        display as text "  Part A (paper data vs R):   `A_n' checks"
display as text "  Part B (simulation):        `B_n' checks"
display as text "  Part C (edge cases):        `C_n' checks"
display as text "  Part D (help examples):     `D_n' checks"
display as result "  passed: $v_pass   failed: $v_fail"
if $v_fail > 0 {
    display as error "  failed checks: $v_faillist"
    exit 9
}
display as result "ALL rateshrink VERIFICATION CHECKS PASSED"
display as text "{hline 78}"
