* poster_analysis.do -- every number and Stata figure on the 2026 Canadian Stata
* Conference poster (docs/poster/poster.html).
*
* Run from this folder (docs/poster/analysis):
*     Windows: "C:\Program Files\Stata15\StataSE-64.exe" /e do poster_analysis.do
*     Unix:    stata -b do poster_analysis.do
*     Another repo location: do poster_analysis.do "<path to repo root>"
* Stata batch mode always exits 0: read poster_analysis.log and check the last line
* says "POSTER ANALYSIS DONE".
*
* Inputs
*   <root>/svytmle.ado                      (picked up through adopath)
*   <root>/cert/fixtures/N1_nhanes_E1.dta   (NHANES 2007-2018 example E1; built by
*                                           cert/make_fixtures.R, not shipped)
*   <root>/cert/cert_results.csv            (written by cert/run_cert.do)
*   webuse nhanes2                          (public example; needs internet; optional)
* Outputs
*   poster_numbers.csv                      every number quoted on the poster
*   ../figures/fig_design_se.svg (+ .png)   SE of one estimate under 4 design declarations
*   ../figures/fig_cert.svg (+ .png)        |Stata - R| over the certification checks
* Runtime: about 2-3 minutes (teffects is the slow part).

version 15
clear all
set more off
set linesize 120
args root
if `"`root'"' == "" local root "../../.."
adopath ++ "`root'"
discard
which svytmle

graph set svg fontface "Source Sans Pro"
local ink    "11 11 11"
local ink2   "82 81 78"
local muted  "137 135 129"
local grid   "225 224 217"
local blue   "42 120 214"
local orange "235 104 52"
local gray   "195 194 183"

tempname P
tempfile nums
postfile `P' str24 key double value str90 note using `nums', replace

* ===================================================================== 1
* NHANES E1: short sleep (<7 h vs 7-9 h) -> obesity (BMI >= 30), adults
* 20+, NHANES 2007-2018 pooled (6 cycles), covariates singly imputed.
* =====================================================================
use "`root'/cert/fixtures/N1_nhanes_E1.dta", clear
svyset SDMVPSU [pweight=WTMEC_POOLED], strata(SDMVSTRA)
local W age i.sex i.race i.educ pir i.cycle i.smk i.married i.pa phq

svy, subpop(inpop): mean A Y
post `P' ("e1_prev_A") (_b[A]) ("weighted prevalence of short sleep in the domain")
post `P' ("e1_prev_Y") (_b[Y]) ("weighted prevalence of obesity in the domain")

timer clear
timer on 1
svytmle Y, treatment(A) covariates(`W') subpop(inpop) seed(20260607) rr or generate(t_)
timer off 1
quietly timer list 1
local secs = r(t1)
local se_tmle = _se[ATE]
local q = invttail(e(df_r), .025)
post `P' ("e1_ate")     (_b[ATE])                   ("TMLE ATE (risk difference), seed(20260607)")
post `P' ("e1_se")      (_se[ATE])                  ("TMLE linearized SE")
post `P' ("e1_lb")      (_b[ATE] - `q'*_se[ATE])    ("95% CI lower (t on design df)")
post `P' ("e1_ub")      (_b[ATE] + `q'*_se[ATE])    ("95% CI upper (t on design df)")
post `P' ("e1_po1")     (_b[POmean1])               ("PO mean, all short sleepers")
post `P' ("e1_po0")     (_b[POmean0])               ("PO mean, all 7-9 h sleepers")
post `P' ("e1_rr")      (e(rr))                     ("risk ratio")
post `P' ("e1_rr_lb")   (exp(ln(e(rr)) - `q'*e(se_logrr))) ("RR 95% CI lower")
post `P' ("e1_rr_ub")   (exp(ln(e(rr)) + `q'*e(se_logrr))) ("RR 95% CI upper")
post `P' ("e1_or")      (e(or))                     ("odds ratio")
post `P' ("e1_or_lb")   (exp(ln(e(or)) - `q'*e(se_logor))) ("OR 95% CI lower")
post `P' ("e1_or_ub")   (exp(ln(e(or)) + `q'*e(se_logor))) ("OR 95% CI upper")
post `P' ("e1_df")      (e(df_r))                   ("design df")
post `P' ("e1_N")       (e(N))                      ("observations in the design")
post `P' ("e1_Nsub")    (e(N_sub))                  ("observations in the domain")
post `P' ("e1_Nstrata") (e(N_strata))               ("strata")
post `P' ("e1_Npsu")    (e(N_clust))                ("PSUs")
post `P' ("e1_Npop")    (e(N_subpop))               ("domain population size")
post `P' ("e1_folds")   (e(V_eff))                  ("folds used")
post `P' ("e1_n_uneven") (e(n_uneven))              ("strata whose PSUs do not split evenly")
post `P' ("e1_ps_min")  (e(ps_min))                 ("min out-of-fold propensity (after bound)")
post `P' ("e1_ps_max")  (e(ps_max))                 ("max out-of-fold propensity (after bound)")
post `P' ("e1_secs")    (`secs')                    ("svytmle run time, seconds (this machine)")

svytmle Y, treatment(A) covariates(`W') subpop(inpop) seed(20260607) estimator(aipw)
post `P' ("e1_aipw_ate") (_b[ATE])  ("AIPW ATE, same folds")
post `P' ("e1_aipw_se")  (_se[ATE]) ("AIPW SE")

* ===================================================================== 2
* Same estimate, four design declarations: the svy mean of svytmle's
* influence function reproduces its SE exactly under the true design, so
* re-declaring the design isolates the variance specification.
* =====================================================================
egen long psuid = group(SDMVSTRA SDMVPSU)
quietly tabulate SDMVPSU if inpop
post `P' ("psu_codes") (r(r)) ("distinct values of the raw PSU code SDMVPSU")

svyset SDMVPSU [pweight=WTMEC_POOLED], strata(SDMVSTRA)
svy, subpop(inpop): mean t_eif
local se1 = _se[t_eif]
post `P' ("se_full")     (`se1')  ("SE, full design (strata + nested PSUs)")
post `P' ("se_full_vs_tmle") (abs(`se1' - `se_tmle')) ("|svy mean(eif) SE - svytmle SE|: 0 up to rounding")
svyset psuid [pweight=WTMEC_POOLED]
svy, subpop(inpop): mean t_eif
local se2 = _se[t_eif]
post `P' ("se_nostrata") (`se2')  ("SE, strata ignored (cluster on unique PSU id)")
post `P' ("df_nostrata") (e(df_r)) ("df, strata ignored")
svyset _n [pweight=WTMEC_POOLED], strata(SDMVSTRA)
svy, subpop(inpop): mean t_eif
local se3 = _se[t_eif]
post `P' ("se_nopsu")    (`se3')  ("SE, PSUs ignored (strata + weights)")
svyset _n [pweight=WTMEC_POOLED]
svy, subpop(inpop): mean t_eif
post `P' ("se_wtonly")   (_se[t_eif]) ("SE, weights only")
svyset SDMVPSU [pweight=WTMEC_POOLED]
svy, subpop(inpop): mean t_eif
local se4 = _se[t_eif]
post `P' ("se_psucode")  (`se4')  ("SE, raw PSU code as the cluster variable")
post `P' ("n_psucode")   (e(N_psu)) ("clusters when the raw PSU code is the cluster")
svyset SDMVPSU [pweight=WTMEC_POOLED], strata(SDMVSTRA)

preserve
clear
set obs 4
gen byte k = _n
gen double se = .
replace se = `se1' in 1
replace se = `se2' in 2
replace se = `se3' in 3
replace se = `se4' in 4
gen double ratio = se/se[1]
gen str40 lab = string(se, "%6.4f")
replace lab = lab + "  (full design)" in 1
replace lab = lab + "  (" + cond(ratio > 1, "+", "−") + string(abs(ratio - 1)*100, "%2.0f") + "%)" in 2/4
list, noobs
twoway (bar se k if k == 1, horizontal barwidth(0.62) fcolor("`blue'") fintensity(100) lwidth(none)) ///
       (bar se k if inlist(k, 2, 3), horizontal barwidth(0.62) fcolor("`gray'") fintensity(100) lwidth(none)) ///
       (bar se k if k == 4, horizontal barwidth(0.62) fcolor("`orange'") fintensity(100) lwidth(none)) ///
       (scatter k se, msymbol(none) mlabel(lab) mlabposition(3) mlabgap(1)                 ///
            mlabsize(5.6) mlabcolor("`ink'")),                                             ///
    yscale(reverse range(0.45 4.55) lcolor(none))                                          ///
    ylabel(1 "Strata + PSUs (svytmle)" 2 "Strata ignored" 3 "PSUs ignored"                ///
           4 "Raw PSU code, no strata", angle(0) labsize(5.6) labcolor("`ink'") noticks nogrid) ///
    xscale(range(0 .0138) lcolor("`gray'"))                                                ///
    xlabel(0(.002).012, format(%5.3f) labsize(4.8) labcolor("`ink2'") tlcolor("`gray'")      ///
           grid glcolor("`grid'") glwidth(vthin))                                          ///
    xtitle("Standard error of the same ATE estimate", size(5) color("`ink2'"))           ///
    ytitle("") legend(off)                                                                 ///
    plotregion(fcolor(white) lcolor(none) margin(l=0 r=0 t=1 b=1))                         ///
    graphregion(fcolor(white) lcolor(white) margin(l=1 r=2 t=1 b=1)) xsize(10) ysize(4.6)
graph export "../figures/fig_design_se.svg", replace
graph export "../figures/fig_design_se.png", replace width(1600)
restore

* ===================================================================== 3
* What Stata offers today on the same data
* =====================================================================
capture noisily svy, subpop(inpop): teffects aipw (Y `W', logit) (A `W')
post `P' ("rc_svy_teffects") (_rc) ("svy: teffects -> return code")
capture noisily teffects aipw (Y `W', logit) (A `W') [pweight=WTMEC_POOLED] if inpop, ///
    vce(cluster psuid)
post `P' ("rc_teffects_aipw_pw") (_rc) ("teffects aipw with pweights -> return code")

timer on 2
teffects ipwra (Y `W', logit) (A `W') [pweight=WTMEC_POOLED] if inpop, vce(cluster psuid)
timer off 2
quietly timer list 2
post `P' ("te_ipwra_ate")  (_b[ATE:r1vs0.A]) ("teffects ipwra [pw], vce(cluster PSU): ATE")
post `P' ("te_ipwra_se")   (_se[ATE:r1vs0.A]) ("teffects ipwra [pw], vce(cluster PSU): SE (z)")
post `P' ("te_ipwra_secs") (r(t2)) ("teffects ipwra run time, seconds (this machine)")

timer on 3
svy, subpop(inpop): logit Y i.A `W'
margins r.A, vce(unconditional) subpop(inpop)
timer off 3
matrix T = r(table)
quietly timer list 3
post `P' ("gcomp_secs") (r(t3)) ("svy: logit + margins run time, seconds (this machine)")
post `P' ("gcomp_ate") (T[1,1]) ("svy: logit + margins r.A (g-computation): ATE")
post `P' ("gcomp_se")  (T[2,1]) ("svy: logit + margins r.A: SE (not doubly robust)")

* ===================================================================== 4
* Design df matter in small domains: one 2-year cycle (2017-2018)
* =====================================================================
local W2 age i.sex i.race i.educ pir i.smk i.married i.pa phq
gen byte dom10 = inpop & cycle == "10":cycle
svytmle Y, treatment(A) covariates(`W2') subpop(dom10) seed(20260607)
post `P' ("c10_df")    (e(df_r))  ("design df, 2017-2018 cycle only")
post `P' ("c10_Nsub")  (e(N_sub)) ("domain n, 2017-2018 cycle")
post `P' ("c10_tcrit") (invttail(e(df_r), .025)) ("t critical value on that df")
post `P' ("c10_wider") (invttail(e(df_r), .025)/invnormal(.975) - 1) ("t-based CI width relative to z, minus 1")
post `P' ("c10_Npsu")    (e(N_clust_df))  ("PSUs counted for the df, 2017-2018 cycle")
post `P' ("c10_Nstrata") (e(N_strata_df)) ("strata counted for the df, 2017-2018 cycle")

* ===================================================================== 5
* Fold (seed) sensitivity: 20 seeds
* =====================================================================
tempname S
tempfile seeds
postfile `S' seed ate se using `seeds', replace
forvalues k = 1/20 {
    quietly svytmle Y, treatment(A) covariates(`W') subpop(inpop) seed(`k')
    post `S' (`k') (_b[ATE]) (_se[ATE])
}
postclose `S'
preserve
use `seeds', clear
summarize ate
local sd_ate = r(sd)
local mn_ate = r(min)
local mx_ate = r(max)
summarize se
post `P' ("seeds_sd_ate")  (`sd_ate') ("SD of the ATE over seeds 1-20")
post `P' ("seeds_min_ate") (`mn_ate') ("min ATE over seeds 1-20")
post `P' ("seeds_max_ate") (`mx_ate') ("max ATE over seeds 1-20")
post `P' ("seeds_sd_in_se") (`sd_ate'/r(mean)) ("SD of the ATE over seeds, in units of its SE")
restore

* ===================================================================== 6
* Certification: Stata vs R over the 19 cases
* =====================================================================
preserve
import delimited using "`root'/cert/cert_results.csv", clear varnames(1) ///
    stringcols(1 2) case(preserve)
quietly count
post `P' ("cert_checks") (r(N)) ("certification checks")
quietly count if pass == 1
post `P' ("cert_passed") (r(N)) ("certification checks passed")
gen byte numeric = !inlist(key, "df", "V_eff", "n", "n_domain", "n_psu", "n_strata")   ///
    & !inlist(key, "fold_exact", "n_uneven", "aipw_df", "aipw_V_eff", "aipw_fold_exact", ///
    "aipw_n_uneven") & !inlist(case, "B", "C") & key != "svy_mean_se"
quietly count if numeric
post `P' ("cert_numeric") (r(N)) ("numeric Stata-vs-R comparisons")
quietly summarize absdiff if numeric, detail
post `P' ("cert_max")    (r(max)) ("largest |Stata - R| over numeric comparisons")
post `P' ("cert_median") (r(p50)) ("median |Stata - R|")
quietly count if numeric & absdiff <= 1e-12
post `P' ("cert_le_1e12") (r(N)) ("numeric comparisons with |Stata - R| <= 1e-12")
quietly count if !inlist(case, "B", "C")
post `P' ("cert_cases_checks") (r(N)) ("checks inside the 19 R-comparison cases")
quietly count if !inlist(case, "B", "C") & key != "svy_mean_se"
post `P' ("cert_r_checks") (r(N)) ("checks that compare Stata with R (19 cases)")
quietly summarize absdiff if numeric
list case key absdiff if numeric & absdiff >= r(max)*(1 - 1e-9), noobs
keep if numeric
gen int pos = .
local order N1_nhanes_E1 N1s_nhanes_E1_svy N2_nhanes_E2 N3_nhanes_E3 N4_nhanes_E4     ///
    C1_sim C2_nested_dom C3_nested_svy C3b_nested_whole C4_small_n C5_two_psu         ///
    C6_unstrat_svy C7_obs_level C8_dom_stratum1 C9_base_one_psu C10_offset_cov        ///
    C11_zero_wt C12_sep_Q C13_sep_g
local j 0
foreach c of local order {
    local ++j
    replace pos = `j' if case == "`c'"
}
assert !missing(pos)
set seed 2026
gen double ld = log10(max(absdiff, 1e-17))
gen double yj = pos + (runiform() - .5)*.55
twoway (scatter yj ld, msymbol(circle) msize(1.25) mcolor("`blue'%45") mlwidth(none)),   ///
    xline(-7, lcolor("`ink2'") lwidth(medthick))                                      ///
    yscale(reverse range(.4 19.6) lcolor(none))                                         ///
    ylabel(1 "NHANES E1" 2 "NHANES E1, survey-wtd nuisances" 3 "NHANES E2"              ///
           4 "NHANES E3" 5 "NHANES E4" 6 "Simulated, basic" 7 "Nested PSUs, domain"       ///
           8 "Nested PSUs, survey-wtd" 9 "Nested PSUs, whole sample" 10 "n = 80"          ///
           11 "2 PSUs per stratum" 12 "Unstratified" 13 "Observation-level design"        ///
           14 "Domain in one stratum" 15 "Rank-deficient fold" 16 "Covariate mean/SD {&asymp} 1e6"      ///
           17 "Zero weights" 18 "Separation in outcome" 19 "Separation in treatment",     ///
           angle(0) labsize(3.7) labcolor("`ink'") noticks nogrid)                       ///
    xscale(range(-17.4 -5.6) lcolor("`gray'"))                                          ///
    xlabel(-17 "{&asymp}0" -15 "1e{&minus}15" -13 "1e{&minus}13" -11 "1e{&minus}11"        ///
           -9 "1e{&minus}9" -7 "1e{&minus}7",                            ///
           labsize(3.7) labcolor("`ink2'") tlcolor("`gray'") grid glcolor("`grid'") glwidth(vthin)) ///
    xtitle("|Stata {&minus} R|  (log scale)", size(3.8) color("`ink2'"))                 ///
    ytitle("") legend(off)                                                              ///
    text(1.6 -7.15 "pass tolerance 1e{&minus}7" "(1e{&minus}6 for {&epsilon} and per-row IF)", place(w) size(3.2) color("`ink2'") justification(right)) ///
    plotregion(fcolor(white) lcolor(none) margin(l=1 r=1 t=0 b=0))                      ///
    graphregion(fcolor(white) lcolor(white) margin(l=1 r=2 t=1 b=1)) xsize(10) ysize(6.4)
graph export "../figures/fig_cert.svg", replace
graph export "../figures/fig_cert.png", replace width(1600)
restore

* ===================================================================== 7
* Public example anyone can run (help file): webuse nhanes2
* =====================================================================
capture noisily webuse nhanes2, clear
if !_rc {
    svytmle highbp, treatment(rural) covariates(c.age##c.age i.female i.race bmi i.region) ///
        folds(2) strictfolds seed(12345)
    post `P' ("nh2_ate") (_b[ATE])  ("nhanes2: ATE of rural on high BP")
    post `P' ("nh2_se")  (_se[ATE]) ("nhanes2: SE")
    post `P' ("nh2_df")  (e(df_r))  ("nhanes2: design df")
}
else di as err "webuse nhanes2 failed (offline?); public-example numbers skipped"

* ===================================================================== out
postclose `P'
use `nums', clear
format value %20.12g
list, noobs sep(0) abbrev(24)
export delimited using "poster_numbers.csv", replace
di as res "POSTER ANALYSIS DONE"
