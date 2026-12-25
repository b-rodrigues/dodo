* ============================================================
* example_contdid.do
* Complete example of the contdid Stata package
* ============================================================
*
* DISCLAIMER: contdid for Stata is an UNOFFICIAL translation of the
* R package contdid by Callaway, Goodman-Bacon & Sant'Anna (2024).
* R-to-Stata translation done with the assistance of Claude (Anthropic AI).
* This is NOT an official implementation by the original authors.
* Please verify results against the R package: github.com/bcallaway11/contdid
*
* Reference: Callaway, Goodman-Bacon & Sant'Anna (2024).
*   "Difference-in-Differences with a Continuous Treatment"
*   arXiv: 2107.02637
* ============================================================

clear all
set more off

* ============================================================
* 1. SIMULATE DATA
* ============================================================
* The DGP generates:
*   True ATT(d) = 2*d - d^2
*   True ACRT(d) = 2 - 2*d
*   Overall ATT ~ 0.667 (for D~U(0,1))
*   Overall ACRT ~ 1.0

di as text ""
di as text "============================================"
di as text " Step 1: Simulate data"
di as text "============================================"

contdid_simulate, n(5000) seed(42)

* Quick look at the data
describe
summarize


* ============================================================
* 2. BASIC ESTIMATION
* ============================================================

di as text ""
di as text "============================================"
di as text " Step 2: Estimate contdid"
di as text "============================================"

contdid Y, dose(dose) group(group) time(time) id(id) ///
    degree(3) nknots(0) biters(500)


* ============================================================
* 3. PLOT ATT DOSE-RESPONSE CURVE
* ============================================================

di as text ""
di as text "============================================"
di as text " Step 3: ATT dose-response plot"
di as text "============================================"

* Default plot
contdid_plot_att

* Customized plot saved to file
contdid_plot_att, ///
    title("ATT(d): Dose-Response Curve") ///
    lcolor(navy) ///
    saving("att_dose_response.png")


* ============================================================
* 4. PLOT ACRT DOSE-RESPONSE CURVE
* ============================================================

di as text ""
di as text "============================================"
di as text " Step 4: ACRT dose-response plot"
di as text "============================================"

contdid_plot_acrt

contdid_plot_acrt, ///
    title("ACRT(d): Average Causal Response") ///
    saving("acrt_dose_response.png")


* ============================================================
* 5. EVENT STUDY PLOT
* ============================================================

di as text ""
di as text "============================================"
di as text " Step 5: Event study plots"
di as text "============================================"

* ATT event study (default)
contdid_plot_es, ///
    title("Event Study: Overall ATT by Period") ///
    saving("event_study_att.png")

* ACRT event study
contdid_plot_es, acrt ///
    title("Event Study: Overall ACRT by Period") ///
    saving("event_study_acrt.png")


* ============================================================
* 6. EXPORT RESULTS TO DATASETS
* ============================================================

di as text ""
di as text "============================================"
di as text " Step 6: Export results"
di as text "============================================"

contdid_export, prefix("contdid_results") replace


* ============================================================
* 7. CUSTOM PLOTTING FROM EXPORTED DATA
* ============================================================

di as text ""
di as text "============================================"
di as text " Step 7: Custom plot from exported data"
di as text "============================================"

* Load the ATT dose-response data
preserve
use "contdid_results_att_dose.dta", clear

* Add the true ATT(d) = 2*d - d^2 for comparison
gen double true_att = 2 * dose - dose^2

* Custom two-panel plot
twoway (rarea ub_lo ub_hi dose, color(navy%15) lwidth(none)) ///
       (rarea ci_lo ci_hi dose, color(navy%30) lwidth(none)) ///
       (line att dose, lcolor(navy) lwidth(medthick)) ///
       (line true_att dose, lcolor(cranberry) lwidth(medthick) lpattern(dash)), ///
    xtitle("Dose") ytitle("ATT(d)") ///
    yline(0, lcolor(gs8) lpattern(dash)) ///
    legend(order(3 "Estimated ATT(d)" 4 "True ATT(d)" ///
                 2 "95% pointwise CI" 1 "95% uniform band") ///
           rows(2) position(6) size(small)) ///
    title("Estimated vs. True ATT(d)") ///
    scheme(s1mono) ///
    note("True DGP: ATT(d) = 2d - d{superscript:2}")

graph export "att_vs_true.png", replace
restore

* Load the ACRT dose-response data
preserve
use "contdid_results_acrt_dose.dta", clear

* Add the true ACRT(d) = 2 - 2*d for comparison
gen double true_acrt = 2 - 2 * dose

twoway (rarea ub_lo ub_hi dose, color(maroon%15) lwidth(none)) ///
       (rarea ci_lo ci_hi dose, color(maroon%30) lwidth(none)) ///
       (line acrt dose, lcolor(maroon) lwidth(medthick)) ///
       (line true_acrt dose, lcolor(cranberry) lwidth(medthick) lpattern(dash)), ///
    xtitle("Dose") ytitle("ACRT(d)") ///
    yline(0, lcolor(gs8) lpattern(dash)) ///
    legend(order(3 "Estimated ACRT(d)" 4 "True ACRT(d)" ///
                 2 "95% pointwise CI" 1 "95% uniform band") ///
           rows(2) position(6) size(small)) ///
    title("Estimated vs. True ACRT(d)") ///
    scheme(s1mono) ///
    note("True DGP: ACRT(d) = 2 - 2d")

graph export "acrt_vs_true.png", replace
restore


* ============================================================
* 8. DISPLAY STORED RESULTS
* ============================================================

di as text ""
di as text "============================================"
di as text " Step 8: Inspect stored results"
di as text "============================================"
di as text ""
di as text "Overall ATT:  " as result %9.4f e(overall_att) ///
   as text "  (SE = " as result %7.4f e(se_overall_att) as text ")"
di as text "Overall ACRT: " as result %9.4f e(overall_acrt) ///
   as text "  (SE = " as result %7.4f e(se_overall_acrt) as text ")"
di as text ""
di as text "N = " as result e(N) ///
   as text "  (treated: " as result e(N_treated) ///
   as text ", comparison: " as result e(N_comparison) as text ")"
di as text ""
di as text "True values (for D~U(0,1)):"
di as text "  Overall ATT  ~ 0.667  (= E[2D - D^2] = 2*0.5 - 1/3)"
di as text "  Overall ACRT ~ 1.000  (= E[2 - 2D] = 2 - 1)"

di as text ""
di as text "============================================"
di as text " Example complete."
di as text "============================================"
