/*Code - The Power of Repeated Measures: An Integrated Within- and Between-Subjects Survey Design for Causal Inference
Replication Code with Synthetic Data

*Output
-Table 1. Regression Coefficients and Predicted Willingness to Call Back: HLM with Repeated Measures (All Displays) and OLS with the First Display
-Figure 1. Predicted Willingness to Call Back by Explanation: HLM with Repeated Measures (All Displays) and OLS with the First Display (Panel A) and with All Display Orders (Panel B)
-Figure 2. Predicted Willingness to Call Back by Explanation Moderated by Crime Type: HLM with Repeated Measures (All Displays) and OLS with the First Display
-Supplemental Table S1. Variance Ratio by Items per Respondent and Model's Intraclass Correlation (ICC)
-Supplemental Table S2. Descriptive Statistics (Observations = 2,624; Managers = 328)
-Supplemental Table S3. Cross-Tabulation of Explanation by Display Order (Observations = 2,624; Managers = 328)
-Supplemental Table S4. HLM with Repeated Measures and OLS with the First Display, Without and With Controls
-Supplemental Table S5. Original and Synthetic Estimates of the HLM with Repeated Measures and the OLS with the First Display (Table 1): its Synthetic columns are the two models of Table 1
-Supplemental Table S6. Moderation by Crime Type in the HLM with Repeated Measures and the OLS with the First Display
-Supplemental Table S7. Means and Standard Deviations of Willingness to Call Back by Display Order (Observations = 2,624; Managers = 328)

*Variables
-DV: WCB [Willingness to Call Back, 0-100]
-IV: Explain [1 Blank, 2 Wrongly Convicted, 3 Money, 4 Drugs, 5 Peers, 6 Not Thinking, 7 Young, 8 Interview]
-Display Order: DisplayOrder [position on the survey matrix, 1st to 8th, randomized within manager]
-Moderator: Crime [1 A Crime, 2 Drug Possession, 3 Burglary, 4 Robbery, randomized between managers]

*Notes
-The data are synthetic (328 fictional managers). Because the original data cannot be shared, the results approximate those reported in the article (see Methodological Appendix B).
-Run from the folder containing "Synthetic DataFile.dta". Requires Stata 18 or newer.
-Run the Data Setup section once per Stata session. It stores the long data in a frame (LongData), and each analysis section starts from a copy of it, so the sections run independently.
-All models use robust standard errors (clustered by manager in the HLM).
*/

**# Data Setup
version 18
use "Synthetic DataFile", clear

*Reshape
// From one row per manager (328) to one row per explanation within manager (2,624)
reshape long Explanation DisplayOrder, i(ID) j(Explain)
rename Explanation WCB

*Labels
label var WCB "Willingness to Call Back (0-100)"
label var Explain "Explanation (Categorical)"
label var DisplayOrder "Display Order (1-8)"

label define lab_Explain 1 "Blank" 2 "Wrongly Convicted" 3 "Money" 4 "Drugs" 5 "Peers" 6 "Not Thinking" 7 "Young" 8 "Interview"
label val Explain lab_Explain

label define lab_DisplayOrder 1 "1st" 2 "2nd" 3 "3rd" 4 "4th" 5 "5th" 6 "6th" 7 "7th" 8 "8th"
label val DisplayOrder lab_DisplayOrder

*Graphs
// Graph settings
set scheme stcolor
graph set window fontface "Times New Roman"
global Explain_lab 1 "Blank" 2 "Wrongly Conv." 3 "Money" 4 "Drugs" 5 "Peers" 6 "N. Thinking" 7 "Young" 8 "Interview"

*Long Data
// Store the long-format data for use in each section
frame copy default LongData, replace


**# Analysis
// Each section starts from a copy of the long data in the frame LongData


**## Table 1. Regression Coefficients and Predicted Willingness to Call Back: HLM with Repeated Measures (All Displays) and OLS with the First Display
frame copy LongData default, replace

**### HLM
// All eight ratings per manager (within-subjects comparisons)
// Reminder: Because data are synthetic, estimates only approximate those of the main results in the article (for a comparison, see Supplemental Table S5)
mixed WCB i.Explain || ID:, vce(robust)

// Predicted values
margins Explain

// Contrast between selected items: Interview - Money
lincom 8.Explain - 3.Explain

// Store the SEs of the explanation coefficients
gen SE_HLM = .
forvalues e = 2/8 {
    quietly replace SE_HLM = _se[`e'.Explain] if Explain == `e'
}

*ICC
// Proportion of residual variance between managers
estat icc

**### OLS
// First rating per manager (between-subjects comparisons)
regress WCB i.Explain if DisplayOrder == 1, vce(robust)

// Predicted values
margins Explain

// Contrast between selected items: Interview - Money
lincom 8.Explain - 3.Explain

// Store the SEs of the explanation coefficients
gen SE_OLS = .
forvalues e = 2/8 {
    quietly replace SE_OLS = _se[`e'.Explain] if Explain == `e'
}

**### Comparison
*Difference Between the Predicted Values
// Difference in predicted values (HLM minus OLS)
gen Later = DisplayOrder > 1
forvalues e = 1/8 {
    local Name : label lab_Explain `e'
    quietly regress WCB i.Later if Explain == `e', vce(robust)
    quietly count if Explain == `e' & Later == 1
    local Share = r(N) / e(N)
    display "`Name': difference = " %6.3f `Share' * _b[1.Later] " (SE = " %5.3f `Share' * _se[1.Later] "), p = " %5.3f 2 * ttail(e(df_r), abs(_b[1.Later] / _se[1.Later]))
}

*Variance Ratio
// Sample-size multiplier for OLS to match HLM precision: (SE_OLS / SE_HLM)^2
gen Ratio = (SE_OLS / SE_HLM)^2
tabstat SE_HLM SE_OLS Ratio if Explain > 1, by(Explain) nototal labelwidth(17)


**## Figure 1. Predicted Willingness to Call Back by Explanation: HLM with Repeated Measures (All Displays) and OLS with the First Display (Panel A) and with All Display Orders (Panel B)
frame copy LongData default, replace

**### HLM
// Store predicted values and 95% confidence intervals
quietly mixed WCB i.Explain || ID:, vce(robust)

predict HLM, xb
predict HLM_SE, stdp
gen HLM_Low = HLM - invnormal(0.975) * HLM_SE
gen HLM_High = HLM + invnormal(0.975) * HLM_SE

**### OLS
// Store predicted values and 95% confidence intervals
quietly regress WCB i.Explain if DisplayOrder == 1, vce(robust)

predict OLS, xb
predict OLS_SE, stdp
gen OLS_Low = OLS - invttail(e(df_r), 0.025) * OLS_SE
gen OLS_High = OLS + invttail(e(df_r), 0.025) * OLS_SE

**### Panel A. HLM (all displays) and OLS (1st display), with 95% confidence intervals
egen One = tag(Explain) // Tag one observation per explanation for plotting

twoway ///
    (rcapsym OLS_Low OLS_High Explain if One, ///
        lcolor(gs13) msymbol(pipe) msangle(90) mcolor(gs8)) ///
    (connected OLS Explain if One, sort ///
        lpattern(dash) lcolor(gs8) lwidth(medthin) msymbol(square) mcolor(gs8) mlcolor(white) mlwidth(vthin)) ///
    (rcapsym HLM_Low HLM_High Explain if One, ///
        lcolor(gs7) msymbol(pipe) msangle(90) mcolor(gs0)) ///
    (connected HLM Explain if One, sort ///
        lcolor(gs6) lwidth(medthin) msymbol(circle) mcolor(gs0) mlcolor(white) mlwidth(vthin)), ///
    title("A. HLM (all displays) and OLS (1st display), with 95% confidence intervals", size(2.28) span margin(zero)) ///
    ylabel(10(10)80, labsize(2) glwidth(vthin)) ///
    ytitle("Predicted Value", size(2.28)) ///
    xtitle("") ///
    xlabel($Explain_lab, labsize(2) glwidth(vthin)) ///
    xscale(range(0.6 8.4)) ///
    legend(order(4 "HLM (all displays)" 2 "OLS (1st display)") pos(top) row(1) ring(1) size(2.28) symxsize(7) colgap(3) span region(lcolor(none)) margin(zero) bmargin(zero)) ///
    plotregion(margin(t=1 b=1.5)) graphregion(margin(l=0 r=2 t=0 b=0)) ///
    scale(1.7) ///
    name(PanelA, replace)

**### Panel B. HLM (all displays) and OLS at each of the eight display orders
// Estimate a separate OLS model at each display order, using one rating per manager
gen OLS_DisplayOrder = .
forvalues d = 1/8 {
    regress WCB i.Explain if DisplayOrder == `d', vce(robust)
    quietly predict Prediction if e(sample), xb
    quietly replace OLS_DisplayOrder = Prediction if e(sample)
    drop Prediction
}

egen OneOrder = tag(Explain DisplayOrder) // Tag one observation per explanation and display order for plotting

twoway ///
    (line OLS_DisplayOrder Explain if OneOrder & DisplayOrder == 2, sort lcolor(gs11) lwidth(medthin)) ///
    (line OLS_DisplayOrder Explain if OneOrder & DisplayOrder == 3, sort lcolor(gs11) lwidth(medthin)) ///
    (line OLS_DisplayOrder Explain if OneOrder & DisplayOrder == 4, sort lcolor(gs11) lwidth(medthin)) ///
    (line OLS_DisplayOrder Explain if OneOrder & DisplayOrder == 5, sort lcolor(gs11) lwidth(medthin)) ///
    (line OLS_DisplayOrder Explain if OneOrder & DisplayOrder == 6, sort lcolor(gs11) lwidth(medthin)) ///
    (line OLS_DisplayOrder Explain if OneOrder & DisplayOrder == 7, sort lcolor(gs11) lwidth(medthin)) ///
    (line OLS_DisplayOrder Explain if OneOrder & DisplayOrder == 8, sort lcolor(gs11) lwidth(medthin)) ///
    (connected OLS Explain if One, sort ///
        lpattern(dash) lcolor(gs8) lwidth(medthin) msymbol(square) mcolor(gs8) mlcolor(white) mlwidth(vthin)) ///
    (connected HLM Explain if One, sort ///
        lcolor(gs6) lwidth(medthin) msymbol(circle) mcolor(gs0) mlcolor(white) mlwidth(vthin)), ///
    title("B. HLM (all displays) and OLS at each of the eight display orders", size(2.28) span margin(t=2.5 b=0)) ///
    ylabel(10(10)80, labsize(2) glwidth(vthin)) ///
    ytitle("Predicted Value", size(2.28)) ///
    xtitle("") ///
    xlabel($Explain_lab, labsize(2) glwidth(vthin)) ///
    xscale(range(0.6 8.4)) ///
    legend(order(9 "HLM (all displays)" 8 "OLS (1st display)" 1 "OLS (2nd to 8th)") pos(top) row(1) ring(1) size(2.28) symxsize(7) colgap(3) span region(lcolor(none)) margin(zero) bmargin(zero)) ///
    plotregion(margin(t=1 b=1.5)) graphregion(margin(l=0 r=2 t=0 b=0)) ///
    scale(1.7) ///
    name(PanelB, replace)

**### Both Panels
// Stack the two panels and adjust their scale
graph combine PanelA PanelB, cols(1) xsize(5) ysize(6.15) iscale(0.6) imargin(l=0 r=0 t=1 b=1) graphregion(margin(l=0 r=1 t=1.5 b=0)) ///
    note("Synthetic data", size(2)) ///
    name(Figure1, replace)


**## Figure 2. Predicted Willingness to Call Back by Explanation Moderated by Crime Type: HLM with Repeated Measures (All Displays) and OLS with the First Display
frame copy LongData default, replace

**### HLM
// Store predicted values and 95% confidence intervals by explanation and crime type
quietly mixed WCB i.Explain##i.Crime || ID:, vce(robust)

predict Value1, xb
predict SE1, stdp
gen Low1 = Value1 - invnormal(0.975) * SE1
gen High1 = Value1 + invnormal(0.975) * SE1

**### OLS
// Store predicted values and 95% confidence intervals by explanation and crime type
quietly regress WCB i.Explain##i.Crime if DisplayOrder == 1, vce(robust)

predict Value2, xb
predict SE2, stdp
gen Low2 = Value2 - invttail(e(df_r), 0.025) * SE2
gen High2 = Value2 + invttail(e(df_r), 0.025) * SE2

**### Graph
// Reshape to one row per explanation, crime type, and model
egen One = tag(Explain Crime)
keep if One
keep Explain Crime Value1 Low1 High1 Value2 Low2 High2
reshape long Value Low High, i(Explain Crime) j(Model)

label define lab_Model 1 "HLM (all displays)" 2 "OLS (1st display)"
label val Model lab_Model

// Labels for the crime type panels
label define lab_Crime 1 "{it:Crime Type}: A Crime" 2 "{it:Crime Type}: Drug Possession" 3 "{it:Crime Type}: Burglary" 4 "{it:Crime Type}: Robbery", replace
label val Crime lab_Crime

// Offset HLM and OLS estimates to the left and right, respectively
gen X = Explain + cond(Model == 1, -0.12, 0.12)

// One panel per crime type
twoway ///
    (rcapsym Low High X if Model == 2, lcolor(gs13) lwidth(*1.2) msymbol(pipe) msangle(90) mcolor(gs8) msize(*1.2) mlwidth(*1.2)) ///
    (scatter Value X if Model == 2, msymbol(square) msize(*1.2) mcolor(gs8) mlcolor(white) mlwidth(vthin)) ///
    (rcapsym Low High X if Model == 1, lcolor(gs7) lwidth(*1.2) msymbol(pipe) msangle(90) mcolor(gs0) msize(*1.2) mlwidth(*1.2)) ///
    (scatter Value X if Model == 1, msymbol(circle) msize(*1.2) mcolor(gs0) mlcolor(white) mlwidth(vthin)), ///
    by(Crime, cols(1) note("Synthetic data", size(2.06)) legend(pos(top)) imargin(l=0 r=0 t=0 b=1) graphregion(margin(l=1 r=2 t=0 b=0))) ///
    plotregion(margin(t=0.5 b=1.5)) ///
    subtitle(, size(2.76) nobox pos(11) ring(1) margin(b=0 t=0)) ///
    xlabel($Explain_lab, labsize(2.42) glwidth(vthin) glcolor(gs14) tlwidth(*1.2) tlength(*1.2)) ///
    xscale(range(0.6 8.4) lwidth(*1.2)) ///
    xtitle("") ///
    ylabel(0(25)100, labsize(2.42) glwidth(vthin) angle(0) tlwidth(*1.2) tlength(*1.2)) ///
    yscale(lwidth(*1.2)) ///
    ytitle("Predicted Value", size(2.35) margin(b=3.2)) ///
    legend(order(4 "HLM (all displays)" 2 "OLS (1st display)") row(1) size(2.35) region(lcolor(none)) margin(zero) bmargin(zero)) ///
    xsize(6.5) ysize(8) ///
    name(Figure2, replace)


**## Supplemental Table S1. Variance Ratio by Items per Respondent and Model's Intraclass Correlation (ICC)
// Sample-size multiplier for a between-subjects design to match repeated-measures precision: items / (1 - ICC), for ICC = .20, .40, .50, .60, and .80
foreach m of numlist 2 4 6 8 12 16 {
    display %2.0f `m' " items:" %6.1f `m' / .8 %6.1f `m' / .6 %6.1f `m' / .5 %6.1f `m' / .4 %6.1f `m' / .2
}


**## Supplemental Table S2. Descriptive Statistics (Observations = 2,624; Managers = 328)
frame copy LongData default, replace

*Explanations (Level 1)
tabstat WCB, by(Explain) statistics(mean sd min max) labelwidth(17)

*Managers (Level 2)
// One observation per manager; means of category indicators represent proportions
summarize Age Male ibn.Education White Hispanic Black Native Asian Arrested HiringDifficulty ibn.Industry ibn.Crime Years if Explain == 1, separator(0)


**## Supplemental Table S3. Cross-Tabulation of Explanation by Display Order (Observations = 2,624; Managers = 328)
frame copy LongData default, replace

// Randomization check: association between explanation and display order
tab Explain DisplayOrder, chi2


**## Supplemental Table S4. HLM with Repeated Measures and OLS with the First Display, Without and With Controls
// Reestimate the Table 1 models with vignette and manager controls
// Synthetic manager characteristics and years since conviction were generated independently, so their coefficients do not match the article
frame copy LongData default, replace

**### HLM
mixed WCB i.Explain || ID:, vce(robust)
estat icc

mixed WCB i.Explain i.Crime Years Age Male i.Education White Hispanic Black Native Asian HiringDifficulty Arrested || ID:, vce(robust)
estat icc

**### OLS
regress WCB i.Explain if DisplayOrder == 1, vce(robust)
regress WCB i.Explain i.Crime Years Age Male i.Education White Hispanic Black Native Asian HiringDifficulty Arrested if DisplayOrder == 1, vce(robust)


**## Supplemental Table S5. Original and Synthetic Estimates of the HLM with Repeated Measures and the OLS with the First Display (Table 1)
// This table compares the Table 1 estimates from the original data with those from the synthetic data. This table cannot be reproduced since the original data were not shared.


**## Supplemental Table S6. Moderation by Crime Type in the HLM with Repeated Measures and the OLS with the First Display
// Crime type is randomized between managers
frame copy LongData default, replace

**### HLM
mixed WCB i.Explain##i.Crime || ID:, vce(robust)
estat icc

// Predicted values by explanation and crime type (see Figure 2)
margins Explain#Crime

// Joint test of the 21 interactions
contrast Explain#Crime

// Store the SEs of the interaction coefficients
gen SE_HLM = .
forvalues e = 2/8 {
    forvalues c = 2/4 {
        quietly replace SE_HLM = _se[`e'.Explain#`c'.Crime] if Explain == `e' & Crime == `c'
    }
}

**### OLS
// First rating per manager: 328 observations across 32 cells
tab Explain Crime if DisplayOrder == 1
regress WCB i.Explain##i.Crime if DisplayOrder == 1, vce(robust)

// Predicted values by explanation and crime type (see Figure 2)
margins Explain#Crime

// Joint test of the 21 interactions
contrast Explain#Crime

// Store the SEs of the interaction coefficients
gen SE_OLS = .
forvalues e = 2/8 {
    forvalues c = 2/4 {
        quietly replace SE_OLS = _se[`e'.Explain#`c'.Crime] if Explain == `e' & Crime == `c'
    }
}

**### Comparison
*Variance Ratio
// Sample-size multiplier for OLS to match HLM precision, for each of the 21 interactions: (SE_OLS / SE_HLM)^2
gen Ratio = (SE_OLS / SE_HLM)^2
table (Explain) (Crime) if Explain > 1 & Crime > 1, statistic(mean Ratio) nformat(%5.1f) nototals


**## Supplemental Table S7. Means and Standard Deviations of Willingness to Call Back by Display Order (Observations = 2,624; Managers = 328)
frame copy LongData default, replace

// Descriptive statistics by display order
tabstat WCB, by(DisplayOrder) statistics(mean sd)

// Compare each display order with the first, clustering SEs by manager
regress WCB i.DisplayOrder, vce(cluster ID)

*Display Order by Explanation
// Test for differences across display orders separately for each explanation
bysort Explain: regress WCB i.DisplayOrder, vce(robust)


**# Exit
exit
