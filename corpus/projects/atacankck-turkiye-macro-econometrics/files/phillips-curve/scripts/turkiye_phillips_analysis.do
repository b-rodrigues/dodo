* ==============================================================================
* Turkiye Short-Run Phillips Curve: Serial Correlation, HAC/FGLS & 2018 Regime Break
* Sample: Monthly Jan 2015 - Dec 2019 (N = 60; Dec 2014 retained for first diff)
* Run from the phillips-curve/ directory:
*   stata-mp -b do scripts/turkiye_phillips_analysis.do
* ==============================================================================
clear all
set more off
version 17.0

capture mkdir "outputs"
capture log close phillips
log using "outputs/turkiye_phillips_analysis.log", text replace name(phillips)

use month inflation unemp using "data/turkiye_phillips.dta", clear
tsset month, monthly

* Export clean CSV copy of full input series for non-Stata users
export delimited using "data/turkiye_phillips.csv", replace

* Compute monthly change in annual inflation before trimming to 2015m1-2019m12
gen double d_inflation = D.inflation
keep if inrange(month, tm(2015m1), tm(2019m12))
assert _N == 60 & !missing(inflation, d_inflation, unemp)

* ------------------------------------------------------------------------------
* 1. Baseline Level OLS & Residual Diagnostics
* ------------------------------------------------------------------------------
display _newline "=== 1. BASELINE LEVEL OLS (inflation on unemp) ==="
regress inflation unemp
estimates store ols_level
predict double fitted, xb
predict double residual, residuals

tsline residual, yline(0, lcolor(gs8) lpattern(dash)) ///
    lcolor(navy) lwidth(medthick) ///
    ytitle("OLS Residual (percentage points)") xtitle("Month") ///
    title("Turkiye Phillips Curve (2015-2019): Level OLS Residuals") ///
    subtitle("Persistent runs indicate strong positive AR(1) serial correlation") ///
    graphregion(color(white)) plotregion(color(white)) ///
    name(phillips_resid, replace)
graph export "outputs/phillips_residuals.png", width(2200) replace

display _newline "Residual jump across Sep-Oct 2018:"
list month inflation fitted residual if tin(2018m8, 2018m10), noobs clean

* ------------------------------------------------------------------------------
* 2. Formal Serial Correlation Tests (Durbin-Watson & Breusch-Godfrey)
* ------------------------------------------------------------------------------
display _newline "=== 2. SERIAL CORRELATION TESTS (LEVEL MODEL) ==="
estat dwatson
scalar dw_level = r(dw)
display "Level DW = " %8.4f dw_level " | approx rho = " %8.4f (1 - dw_level/2)

* 5% two-sided DW bounds for n = 60, k = 1: d_L = 1.47, d_U = 1.54
scalar dw_lower = 1.47
scalar dw_upper = 1.54
display "5% bounds (n=60, k=1): d_L = " %4.2f dw_lower ", d_U = " %4.2f dw_upper

estat bgodfrey, lags(1) nomiss0
display "Level BG(1) nomiss0 p-value = " %12.6g el(r(p), 1, 1)
estat bgodfrey, lags(1)
display "Level BG(1) zero-fill p-value = " %12.6g el(r(p), 1, 1)

quietly regress residual unemp L.residual
scalar lm_level = e(N) * e(r2)
display "Manual BG(1) LM (N_aux=59) = " %10.4f lm_level " | p = " %12.6g chi2tail(1, lm_level)

* ------------------------------------------------------------------------------
* 3. Outcome Respecification: Change in Annual Inflation (d_inflation)
* ------------------------------------------------------------------------------
display _newline "=== 3. DIFFERENCED OUTCOME (d_inflation on unemp) ==="
regress d_inflation unemp
estimates store ols_diff
predict double residual_change, residuals

estat dwatson
display "Differenced DW = " %8.4f r(dw) " | approx rho = " %8.4f (1 - r(dw)/2)
estat bgodfrey, lags(1) nomiss0
display "Differenced BG(1) nomiss0 p-value = " %12.6g el(r(p), 1, 1)

* ------------------------------------------------------------------------------
* 4. Two-Step Prais-Winsten FGLS (Manual Verification + Built-in prais)
* ------------------------------------------------------------------------------
display _newline "=== 4. TWO-STEP PRAIS-WINSTEN FGLS ==="
regress residual L.residual, noconstant
scalar rho = _b[L.residual]
assert abs(rho) < 1
display "Estimated AR(1) rho = " %9.6f rho

gen double y_star = inflation - rho * L.inflation
gen double x_star = unemp     - rho * L.unemp
gen double c_star = 1 - rho
scalar w1 = sqrt(1 - rho^2)
replace y_star = w1 * inflation in 1
replace x_star = w1 * unemp     in 1
replace c_star = w1             in 1

regress y_star c_star x_star, noconstant
scalar manual_slope = _b[x_star]
scalar manual_cons  = _b[c_star]

prais inflation unemp, twostep rhotype(regress)
assert abs(_b[unemp] - manual_slope) < 1e-10
assert abs(_b[_cons] - manual_cons)  < 1e-10
estimates store pw_fgls

* ------------------------------------------------------------------------------
* 5. Newey-West HAC Bandwidth Sensitivity (Lags 1, 3, 6)
* ------------------------------------------------------------------------------
display _newline "=== 5. NEWEY-WEST HAC SENSITIVITY (LAGS 1, 3, 6) ==="
newey inflation unemp, lag(1)
estimates store hac1
newey inflation unemp, lag(3)
estimates store hac3
newey inflation unemp, lag(6)
estimates store hac6

display _newline "Summary comparison across specifications:"
estimates table ols_level hac1 hac3 hac6 pw_fgls ols_diff, ///
    b(%9.4f) se(%9.4f) p(%9.4g) stats(N)

* ------------------------------------------------------------------------------
* 6. Structural Stability Around the 2018 Inflation Shock (Aug / Sep / Dec 2018)
* ------------------------------------------------------------------------------
display _newline "=== 6. STRUCTURAL BREAK SENSITIVITY (2018 SHOCK) ==="
gen byte post_aug = month >= tm(2018m8)
gen byte post_sep = month >= tm(2018m9)
gen byte post_dec = month >= tm(2018m12)

twoway ///
    (scatter inflation unemp if post_sep == 0, mcolor(navy) msymbol(circle)) ///
    (lfit    inflation unemp if post_sep == 0, lcolor(navy) lwidth(medthick)) ///
    (scatter inflation unemp if post_sep == 1, mcolor(maroon) msymbol(triangle)) ///
    (lfit    inflation unemp if post_sep == 1, lcolor(maroon) lwidth(medthick)), ///
    legend(order(1 "Jan 2015 - Aug 2018" 3 "Sep 2018 - Dec 2019") rows(1)) ///
    ytitle("Annual CPI Inflation (%)") xtitle("Unemployment Rate (%)") ///
    title("Turkiye Phillips Curve Regime Shift (Sep 2018 Split)") ///
    subtitle("Exploratory structural-break comparison before vs. after 2018 FX/inflation shock") ///
    graphregion(color(white)) plotregion(color(white)) ///
    name(phillips_stability, replace)
graph export "outputs/phillips_stability_2018.png", width(2200) replace

display _newline "--- Split A: August 2018 (Newey-West lag 3) ---"
newey inflation c.unemp##i.post_aug, lag(3)
lincom unemp + 1.post_aug#c.unemp
test 1.post_aug 1.post_aug#c.unemp
scalar f_aug = r(F)
scalar p_aug = r(p)

display _newline "--- Split B: September 2018 Main (Newey-West lag 3) ---"
newey inflation c.unemp##i.post_sep, lag(3)
lincom unemp + 1.post_sep#c.unemp
test 1.post_sep 1.post_sep#c.unemp
scalar f_sep = r(F)
scalar p_sep = r(p)

display _newline "--- Split C: December 2018 (Newey-West lag 3) ---"
newey inflation c.unemp##i.post_dec, lag(3)
lincom unemp + 1.post_dec#c.unemp
test 1.post_dec 1.post_dec#c.unemp
scalar f_dec = r(F)
scalar p_dec = r(p)

* Classical OLS F-test comparison for September 2018
display _newline "--- Split B Classical OLS Chow Test (for reference) ---"
regress inflation c.unemp##i.post_sep
test 1.post_sep 1.post_sep#c.unemp

display as text _newline "Structural Break Summary (Newey-West HAC, lag 3):" _newline ///
    "{hline 72}" _newline ///
    "Candidate Break" _col(26) "F(2, 56)" _col(40) "p-value" _col(54) "5% Verdict" _newline ///
    "{hline 72}" _newline ///
    "August 2018"     _col(24) as result %9.2f f_aug _col(37) %12.6g p_aug _col(54) as text cond(p_aug < .05, "Reject stability", "Fail to reject") _newline ///
    "September 2018"  _col(24) as result %9.2f f_sep _col(37) %12.6g p_sep _col(54) as text cond(p_sep < .05, "Reject stability", "Fail to reject") _newline ///
    "December 2018"   _col(24) as result %9.2f f_dec _col(37) %12.6g p_dec _col(54) as text cond(p_dec < .05, "Reject stability", "Fail to reject") _newline ///
    "{hline 72}"

log close phillips
