* ==============================================================================
* Turkiye Aggregate Cobb-Douglas Production Function (1985-2019, N = 35)
* Sources: IMF Investment & Capital Stock Dataset (2021) + FRED/PWT Labor Series
* Run from the cobb-douglas/ directory:
*   stata-mp -b do scripts/turkiye_cobb_douglas_analysis.do
*
* SAMPLE NOTE: Although IMF/FRED files cover 1960-2019, IMF capital components
* for Turkiye are non-missing starting in 1985. Complete-case regressions in
* both Model 1 (headcount L1) and Model 2 (total hours L2) use 1985-2019 (N=35).
* ==============================================================================
clear all
set more off
set level 95
version 17.0

capture mkdir "outputs"
capture log close _all
log using "outputs/turkiye_cobb_douglas_analysis.log", text replace

* ------------------------------------------------------------------------------
* 1. Data Preparation: Import IMF + FRED/PWT Series and Merge 1:1 on Year
* ------------------------------------------------------------------------------
tempfile imf_temp labor_temp hours_temp

import excel "data/IMFInvestmentandCapitalStockDataset2021.xlsx", ///
    sheet("Dataset") firstrow clear
keep if country == "Turkey" | country == "Türkiye"
keep if inrange(year, 1960, 2019)
keep year GDP_rppp kgov_rppp kpriv_rppp kppp_rppp
drop if missing(year)
isid year
save "`imf_temp'", replace

import excel "data/EMPENGTRA148NRUG.xlsx", sheet("Annual") firstrow clear
gen int year = year(observation_date)
destring EMPENGTRA148NRUG, replace force
keep if inrange(year, 1960, 2019)
keep year EMPENGTRA148NRUG
drop if missing(year)
isid year
save "`labor_temp'", replace

import excel "data/AVHWPETRA065NRUG.xlsx", sheet("Annual") firstrow clear
gen int year = year(observation_date)
destring AVHWPETRA065NRUG, replace force
keep if inrange(year, 1960, 2019)
keep year AVHWPETRA065NRUG
drop if missing(year)
isid year
save "`hours_temp'", replace

use "`imf_temp'", clear
merge 1:1 year using "`labor_temp'", keep(match) nogen
merge 1:1 year using "`hours_temp'", keep(master match) nogen
isid year
sort year
tsset year

* ------------------------------------------------------------------------------
* 2. Variable Construction
* ------------------------------------------------------------------------------
gen double Y  = GDP_rppp
gen double K  = kgov_rppp + kpriv_rppp + kppp_rppp
gen double L1 = EMPENGTRA148NRUG
gen double L2 = EMPENGTRA148NRUG * AVHWPETRA065NRUG

gen double ln_Y  = ln(Y)
gen double ln_K  = ln(K)
gen double ln_L1 = ln(L1)
gen double ln_L2 = ln(L2)

gen byte post2001 = inrange(year, 2002, 2019)
gen byte crisis   = inlist(year, 1994, 2001, 2009)

gen double post_L1   = post2001 * ln_L1
gen double crisis_L1 = crisis   * ln_L1
gen double post_L2   = post2001 * ln_L2
gen double crisis_L2 = crisis   * ln_L2
gen double post_K    = post2001 * ln_K
gen double crisis_K  = crisis   * ln_K

gen double ln_YK  = ln_Y - ln_K
gen double ln_L1K = ln_L1 - ln_K
gen double ln_L2K = ln_L2 - ln_K

* First-differenced log growth rates for trend/spurious-regression robustness
gen double d_lnY  = D.ln_Y
gen double d_lnK  = D.ln_K
gen double d_lnL1 = D.ln_L1
gen double d_lnL2 = D.ln_L2

* Export clean complete-case CSV for reproducibility across tools (Python/R)
preserve
keep if !missing(ln_Y, ln_K, ln_L1, ln_L2)
assert _N == 35
keep year Y K L1 L2 ln_Y ln_K ln_L1 ln_L2 post2001 crisis
export delimited using "data/turkiye_cobb_douglas_1985_2019.csv", replace
restore

* ------------------------------------------------------------------------------
* 3. Exploratory Figures
* ------------------------------------------------------------------------------
twoway ///
    (line ln_Y  year if !missing(ln_K), lcolor(navy)    lwidth(medthick)) ///
    (line ln_K  year if !missing(ln_K), lcolor(dkgreen) lwidth(medthick)) ///
    (line ln_L1 year if !missing(ln_K), lcolor(maroon)  lwidth(medthick)), ///
    xline(1994 2001 2009, lcolor(red) lpattern(solid) lwidth(thin)) ///
    xline(2002, lcolor(gs8) lpattern(dash) lwidth(thin)) ///
    title("Turkiye: Output, Capital Stock & Employment (1985-2019)") ///
    subtitle("Natural logs; red lines mark 1994, 2001 & 2009 crises") ///
    xtitle("Year") ytitle("Natural Log") ///
    legend(order(1 "ln(Y)" 2 "ln(K)" 3 "ln(L1)") rows(1)) ///
    graphregion(color(white)) plotregion(color(white)) ///
    name(ts_cd, replace)
graph export "outputs/time_series_turkiye.png", width(2200) replace

twoway scatter ln_Y ln_L1 if !missing(ln_K), ///
    title("ln(Y) vs. Headcount Labor ln(L1)") xtitle("ln(L1)") ytitle("ln(Y)") ///
    mcolor(navy) msymbol(circle) graphregion(color(white)) plotregion(color(white)) ///
    name(sc_l, replace)
twoway scatter ln_Y ln_K if !missing(ln_K), ///
    title("ln(Y) vs. Total Capital ln(K)") xtitle("ln(K)") ytitle("ln(Y)") ///
    mcolor(maroon) msymbol(circle) graphregion(color(white)) plotregion(color(white)) ///
    name(sc_k, replace)
graph combine sc_l sc_k, cols(2) ///
    title("Turkiye Aggregate Inputs vs. Output (1985-2019, N = 35)") ///
    graphregion(color(white)) name(sc_comb, replace)
graph export "outputs/scatter_inputs_output.png", width(2200) replace

* ------------------------------------------------------------------------------
* 4. Model 1 (Headcount Labor L1) — Baseline, CRS, Structural Breaks
* ------------------------------------------------------------------------------
display _newline "=== MODEL 1: HEADCOUNT LABOR (L1, 1985-2019) ==="
regress ln_Y ln_L1 ln_K
estimates store m1_base
scalar ssr_u1 = e(rss)
scalar df_u1  = e(df_r)
quietly summarize year if e(sample), meanonly
display "Model 1 complete-case window: " r(min) "-" r(max) " (N = " e(N) ")"

test ln_L1 + ln_K = 1
display "Model 1 CRS test F(1," df_u1 ") = " %8.4f r(F) " | p = " %8.4f r(p)
regress ln_YK ln_L1K
scalar f_crs1 = ((e(rss) - ssr_u1) / 1) / (ssr_u1 / df_u1)
display "Model 1 Manual SSR CRS F = " %8.4f f_crs1 " | p = " %8.4f Ftail(1, df_u1, f_crs1)

display _newline "--- Model 1 + Post-2001 & Crisis Dummies ---"
regress ln_Y ln_L1 ln_K post2001 crisis
estimates store m1_dum
test post2001 crisis
display "Exact post-2001 shift = " %6.2f (100*(exp(_b[post2001])-1)) "% | crisis shift = " %6.2f (100*(exp(_b[crisis])-1)) "%"

display _newline "--- Model 1 + Full Slope Interactions (Overfitting Diagnostic) ---"
regress ln_Y ln_L1 ln_K post2001 crisis post_L1 post_K crisis_L1 crisis_K
test post_L1 post_K crisis_L1 crisis_K
lincom ln_L1 + crisis_L1

* ------------------------------------------------------------------------------
* 5. Model 2 (Total Hours L2) — Baseline, CRS, Structural Breaks
* ------------------------------------------------------------------------------
display _newline "=== MODEL 2: TOTAL HOURS WORKED (L2, 1985-2019) ==="
regress ln_Y ln_L2 ln_K
estimates store m2_base
scalar ssr_u2 = e(rss)
scalar df_u2  = e(df_r)
quietly summarize year if e(sample), meanonly
display "Model 2 complete-case window: " r(min) "-" r(max) " (N = " e(N) ")"

test ln_L2 + ln_K = 1
display "Model 2 CRS test F(1," df_u2 ") = " %8.4f r(F) " | p = " %8.4f r(p)
regress ln_YK ln_L2K
scalar f_crs2 = ((e(rss) - ssr_u2) / 1) / (ssr_u2 / df_u2)
display "Model 2 Manual SSR CRS F = " %8.4f f_crs2 " | p = " %8.4f Ftail(1, df_u2, f_crs2)

display _newline "--- Model 2 + Post-2001 & Crisis Dummies ---"
regress ln_Y ln_L2 ln_K post2001 crisis
estimates store m2_dum
test post2001 crisis
display "Exact post-2001 shift = " %6.2f (100*(exp(_b[post2001])-1)) "% | crisis shift = " %6.2f (100*(exp(_b[crisis])-1)) "%"

display _newline "--- Model 2 + Full Slope Interactions (Overfitting Diagnostic) ---"
regress ln_Y ln_L2 ln_K post2001 crisis post_L2 post_K crisis_L2 crisis_K
test post_L2 post_K crisis_L2 crisis_K

* ------------------------------------------------------------------------------
* 6. Macro-Time-Series Robustness Checks: Linear Time Trend & First Differences
*    (Checks sensitivity of high log-level R^2 ~ 0.99 to shared secular trends)
* ------------------------------------------------------------------------------
display _newline "=== 6. ROBUSTNESS CHECKS: TIME TREND & GROWTH RATES (FIRST DIFFERENCES) ==="
regress ln_Y ln_L1 ln_K year, vce(robust)
estimates store m1_trend
regress ln_Y ln_L2 ln_K year, vce(robust)
estimates store m2_trend

regress d_lnY d_lnL1 d_lnK crisis, vce(robust)
estimates store m1_fd
regress d_lnY d_lnL2 d_lnK crisis, vce(robust)
estimates store m2_fd

display _newline "Consolidated Comparison Table:"
estimates table m1_base m1_dum m1_trend m2_base m2_dum m2_trend, b(%9.4f) se(%9.4f) p(%9.4g) stats(N r2 r2_a)
estimates table m1_fd m2_fd, b(%9.4f) se(%9.4f) p(%9.4g) stats(N r2 r2_a)

log close
