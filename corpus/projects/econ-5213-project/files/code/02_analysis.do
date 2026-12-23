/*******************************************************************************

    02_analysis.do
    Summary statistics, replication of Tables 3A, 4 and 10A, discrepancy
    checks, extensions E1 and E2, key numbers and figures.
    Run from 00_master.do, with Stata's working directory set to the project
    folder (paths below are relative to it). The master file opens the log.

    Input   data/clean/survey2020_clean.dta, data/clean/survey2023_clean.dta
    Output  tables (.csv) and figures (.png) in output/ (see README.md)

    Commands follow the course do-files: regress with vce(cluster) or
    vce(robust), eststo/esttab (Ch00), probit/logit with margins (Ch17),
    lincom and test (Ch04), F-test for group differences (Ch07).

    CONTENTS
        0. setup and model definitions
        1. Table 1: summary statistics
        2. replication: Table 3A, Table 4
        3. discrepancy check against the paper (sample size, standard errors)
        4. replication: Table 10A (2023) and E1 on the 2023 sample (probit/logit)
        5. extension E1: probit and logit vs the linear probability model
        6. extension E2: does debt aversion matter when survival is uncertain?
        7. key numbers for the report
        8. figures

*******************************************************************************/

* if this file is run on its own from the code/ folder (for example from
* the do-file editor), move up one level to the project folder
capture confirm file "code/00_master.do"
if _rc != 0 {
    capture confirm file "00_master.do"
    if _rc == 0 {
        cd ..
    }
}

/*==============================================================================
    0. SETUP AND MODEL DEFINITIONS
==============================================================================*/

* the estout package provides eststo, esttab and estpost (as in Ch00)
capture which esttab
if _rc != 0 {
    ssc install estout
}

* attitude controls used in every model with fixed effects
local controls "risk_appetite optimism distrust_people distrust_banks"

* fixed effects (category dummies) used in the paper: firm size, industry,
* expected survival, expected survival time, field and level of education
local fe2 "n_employees industry firm_survival survival_time edu_sector education"
local fe2_dummies "i.n_employees i.industry i.firm_survival i.survival_time i.edu_sector i.education"
* Table 4, columns 3 and 6 add the COVID-19 sales impact and the expected
* time to return to normal
local fe3 "n_employees industry firm_survival survival_time sales_impact time_to_normal edu_sector education"
local fe3_dummies "i.n_employees i.industry i.firm_survival i.survival_time i.sales_impact i.time_to_normal i.edu_sector i.education"

use "data/clean/survey2020_clean.dta", clear
estimates clear

* raw version of the main result: share with debt by debt aversion group
bysort high_debt_aversion: summarize has_debt had_debt_5y applied_new_bank_loan


/*==============================================================================
    1. TABLE 1: SUMMARY STATISTICS
==============================================================================*/

estpost summarize emp_1 emp_24 emp_59 emp_1050 emp_51250 emp_250 has_debt had_debt_5y ///
    high_debt_aversion debt_aversion risk_appetite optimism distrust_people distrust_banks stress_much ///
    applied_new_bank_loan applied_any_loan applied_direct_support applied_equity has_laid_off ///
    has_furloughed canceled_investments unpaid_ent_comp unpaid_taxes unpaid_wages, detail
esttab using "output/table1_summary_stats.csv", replace ///
    cells("mean(fmt(3)) sd(fmt(3)) p10(fmt(3)) p50(fmt(3)) p90(fmt(3)) count(fmt(0))") ///
    noobs nonumber nomtitle label


/*==============================================================================
    2. REPLICATION: TABLE 3 PANEL A AND TABLE 4
    Linear probability models (OLS on a 0/1 outcome), standard errors
    clustered by municipality (44 clusters), as in the paper.
==============================================================================*/

/*--- (a) Table 3, Panel A: current and past debt use ---*/
* H1: owners with high debt aversion are less likely to have debt now and to
*     have had debt in the past five years.

eststo t3_1: regress has_debt high_debt_aversion, vce(cluster municipality)
eststo t3_2: regress has_debt high_debt_aversion `controls' `fe2_dummies', vce(cluster municipality)
generate byte s_hd = e(sample)
eststo t3_3: regress has_debt debt_aversion, vce(cluster municipality)
eststo t3_4: regress has_debt debt_aversion `controls' `fe2_dummies', vce(cluster municipality)
eststo t3_5: regress had_debt_5y high_debt_aversion, vce(cluster municipality)
eststo t3_6: regress had_debt_5y high_debt_aversion `controls' `fe2_dummies', vce(cluster municipality)
eststo t3_7: regress had_debt_5y debt_aversion, vce(cluster municipality)
eststo t3_8: regress had_debt_5y debt_aversion `controls' `fe2_dummies', vce(cluster municipality)

esttab t3_1 t3_2 t3_3 t3_4 t3_5 t3_6 t3_7 t3_8 ///
    using "output/table3a_debt_use.csv", replace ///
    keep(high_debt_aversion debt_aversion `controls') ///
    b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) stats(N r2, fmt(0 3)) ///
    mtitles("Has debt" "Has debt" "Has debt" "Has debt" ///
            "Had debt 5y" "Had debt 5y" "Had debt 5y" "Had debt 5y") label

/*--- (b) Table 4: applied for a new bank loan during COVID-19 ---*/
* H2: owners with high debt aversion were less likely to apply for a new
*     bank loan during COVID-19.

eststo t4_1: regress applied_new_bank_loan high_debt_aversion, vce(cluster municipality)
eststo t4_2: regress applied_new_bank_loan high_debt_aversion `controls' `fe2_dummies', vce(cluster municipality)
generate byte s_ab = e(sample)
eststo t4_3: regress applied_new_bank_loan high_debt_aversion `controls' `fe3_dummies', vce(cluster municipality)
eststo t4_4: regress applied_new_bank_loan debt_aversion, vce(cluster municipality)
eststo t4_5: regress applied_new_bank_loan debt_aversion `controls' `fe2_dummies', vce(cluster municipality)
eststo t4_6: regress applied_new_bank_loan debt_aversion `controls' `fe3_dummies', vce(cluster municipality)

esttab t4_1 t4_2 t4_3 t4_4 t4_5 t4_6 ///
    using "output/table4_new_bank_loan.csv", replace ///
    keep(high_debt_aversion debt_aversion `controls') ///
    b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) stats(N r2, fmt(0 3)) ///
    nomtitles label


/*==============================================================================
    3. DISCREPANCY CHECK AGAINST THE PAPER
    The paper reports N = 883 in the 2020 models with dummies; my models use
    884, and some of my clustered standard errors are smaller than the
    paper's. The authors' replication README lists reghdfe, which by default
    drops "singletons": firms that are the only one in a dummy category.
    A singleton fits its own dummy exactly, so it does not change the
    coefficients, but it counts in N and in the standard errors.
    Change one feature at a time: find the singletons with bysort and egen,
    then re-estimate the same regressions without them.
    Two rules make the check match what reghdfe does:
      - singletons are found in each model's own estimation sample and with
        that model's own dummy list (Table 4 columns 3 and 6 add sales
        impact and time to normal);
      - the search is repeated until no singleton is left, because dropping
        one firm can leave another firm alone in a different category.
==============================================================================*/

* keep_fe2 = 1 for firms kept in the models with the fe2 dummies,
* keep_fe3 = 1 for firms kept in Table 4 columns 3 and 6 (fe3 dummies).
* All eight models with dummies use the same 884 firms (s_hd and s_ab mark
* the same firms), so one starting sample serves both lists.
assert s_hd == s_ab
foreach set in fe2 fe3 {
    generate byte keep_`set' = s_hd
    local found = 1
    while `found' > 0 {
        local found = 0
        foreach v in ``set'' {
            capture drop cnt
            bysort `v': egen cnt = total(keep_`set')
            quietly count if keep_`set' == 1 & cnt == 1
            local found = `found' + r(N)
            quietly replace keep_`set' = 0 if keep_`set' == 1 & cnt == 1
        }
    }
    drop cnt
    display "Dummy list `set': firms kept out of 884 in the estimation sample"
    tabulate keep_`set' if s_hd == 1
}
* result: no firm is a singleton in 2020, so all 884 firms are kept and the
* singleton rule does not explain the difference from the paper's 883

* the eight 2020 models with dummies, without the singletons
eststo d3_2: regress has_debt high_debt_aversion `controls' `fe2_dummies' if keep_fe2 == 1, vce(cluster municipality)
eststo d3_4: regress has_debt debt_aversion `controls' `fe2_dummies' if keep_fe2 == 1, vce(cluster municipality)
eststo d3_6: regress had_debt_5y high_debt_aversion `controls' `fe2_dummies' if keep_fe2 == 1, vce(cluster municipality)
eststo d3_8: regress had_debt_5y debt_aversion `controls' `fe2_dummies' if keep_fe2 == 1, vce(cluster municipality)
eststo d4_2: regress applied_new_bank_loan high_debt_aversion `controls' `fe2_dummies' if keep_fe2 == 1, vce(cluster municipality)
eststo d4_3: regress applied_new_bank_loan high_debt_aversion `controls' `fe3_dummies' if keep_fe3 == 1, vce(cluster municipality)
eststo d4_5: regress applied_new_bank_loan debt_aversion `controls' `fe2_dummies' if keep_fe2 == 1, vce(cluster municipality)
eststo d4_6: regress applied_new_bank_loan debt_aversion `controls' `fe3_dummies' if keep_fe3 == 1, vce(cluster municipality)

* The one-firm gap in 2020 is therefore left unexplained. The paper's R2 is
* also higher in every model with dummies (for example 0.214 against 0.212 in
* Table 3A column 2, 0.185 against 0.178 in Table 4 column 2), which points to
* a small difference between the authors' working file and the posted data
* rather than to a difference in the specification.

* side by side: my specification (all firms) and without singletons.
* Paper values (Tables 3 and 4): 3A(2) -0.094 (0.030); 3A(4) -0.019 (0.005);
* 3A(6) -0.090 (0.025); 3A(8) -0.020 (0.004); 4(2) -0.047 (0.025);
* 4(3) -0.045 (0.024); 4(5) -0.006 (0.005); 4(6) -0.006 (0.005); N = 883.
esttab t3_2 d3_2 t3_4 d3_4 t3_6 d3_6 t3_8 d3_8 ///
    using "output/discrepancy_table3a.csv", replace ///
    keep(high_debt_aversion debt_aversion) ///
    b(4) se(4) star(* 0.10 ** 0.05 *** 0.01) stats(N N_clust, fmt(0 0)) ///
    mtitles("3A(2) all" "3A(2) no single" "3A(4) all" "3A(4) no single" ///
            "3A(6) all" "3A(6) no single" "3A(8) all" "3A(8) no single")
esttab t4_2 d4_2 t4_3 d4_3 t4_5 d4_5 t4_6 d4_6 ///
    using "output/discrepancy_table4.csv", replace ///
    keep(high_debt_aversion debt_aversion) ///
    b(4) se(4) star(* 0.10 ** 0.05 *** 0.01) stats(N N_clust, fmt(0 0)) ///
    mtitles("4(2) all" "4(2) no single" "4(3) all" "4(3) no single" ///
            "4(5) all" "4(5) no single" "4(6) all" "4(6) no single")


/*==============================================================================
    4. REPLICATION: TABLE 10 PANEL A (2023 FOLLOW-UP SURVEY) AND E1 (2023)
    Fixed effects: industry, firm size, organizational form.
    Heteroskedasticity-robust standard errors, as in the paper.
==============================================================================*/

* H3: the debt aversion effect on debt use holds in the 2023 survey.
preserve
use "data/clean/survey2023_clean.dta", clear

eststo t10_1: regress isdebt high_debt_aversion, vce(robust)
eststo t10_2: regress isdebt high_debt_aversion i.d_industry i.d_n_empl i.d_orgform, vce(robust)
generate byte s_10 = e(sample)
eststo t10_3: regress isdebt debt_aversion, vce(robust)
eststo t10_4: regress isdebt debt_aversion i.d_industry i.d_n_empl i.d_orgform, vce(robust)
* column 4 has its own sample: the 0 to 10 score is missing for 9 firms that
* column 2 keeps (high_debt_aversion is set to 0 when the score is missing)
generate byte s_10c4 = e(sample)

esttab t10_1 t10_2 t10_3 t10_4 using "output/table10a_2023_sample.csv", replace ///
    keep(high_debt_aversion debt_aversion) ///
    b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) stats(N r2, fmt(0 3)) nomtitles label

* discrepancy check for 2023 (paper N = 1,022 in column 2 and 1,012 in
* column 4): the same singleton check as in section 3, run separately on the
* column 2 sample (s_10) and the column 4 sample (s_10c4), and repeated until
* no singleton is left
foreach col in 2 4 {
    if `col' == 2 generate byte keep_c`col' = s_10
    if `col' == 4 generate byte keep_c`col' = s_10c4
    local found = 1
    while `found' > 0 {
        local found = 0
        foreach v in d_industry d_n_empl d_orgform {
            capture drop cnt
            bysort `v': egen cnt = total(keep_c`col')
            quietly count if keep_c`col' == 1 & cnt == 1
            local found = `found' + r(N)
            quietly replace keep_c`col' = 0 if keep_c`col' == 1 & cnt == 1
        }
    }
    drop cnt
}
display "Column 2: firms kept after dropping singletons"
tabulate keep_c2 if s_10 == 1
display "Column 4: firms kept after dropping singletons"
tabulate keep_c4 if s_10c4 == 1
eststo d10_2: regress isdebt high_debt_aversion i.d_industry i.d_n_empl i.d_orgform if keep_c2 == 1, vce(robust)
eststo d10_4: regress isdebt debt_aversion i.d_industry i.d_n_empl i.d_orgform if keep_c4 == 1, vce(robust)
* paper: 10A(2) -0.196 (0.029), N = 1,022; 10A(4) -0.044 (0.005), N = 1,012
esttab t10_2 d10_2 t10_4 d10_4 using "output/discrepancy_table10a.csv", replace ///
    keep(high_debt_aversion debt_aversion) b(4) se(4) star(* 0.10 ** 0.05 *** 0.01) stats(N, fmt(0)) ///
    mtitles("10A(2) all" "10A(2) no single" "10A(4) all" "10A(4) no single")

/*--- E1 (2023 sample): probit and logit (as in Ch17) ---*/
* H4 (2023): the effect of high debt aversion is the same in a probit or
*     logit as in the linear probability model.
probit isdebt i.high_debt_aversion i.d_industry i.d_n_empl i.d_orgform if s_10, vce(robust)
eststo e1b_probit: margins, dydx(high_debt_aversion) post
logit isdebt i.high_debt_aversion i.d_industry i.d_n_empl i.d_orgform if s_10, vce(robust)
eststo e1b_logit: margins, dydx(high_debt_aversion) post
esttab t10_2 e1b_probit e1b_logit using "output/ext1_2023_probit_logit.csv", replace ///
    keep(high_debt_aversion 1.high_debt_aversion) ///
    b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) stats(N, fmt(0)) ///
    mtitles("LPM" "Probit APE" "Logit APE")
restore


/*==============================================================================
    5. EXTENSION E1: PROBIT AND LOGIT VS THE LINEAR PROBABILITY MODEL (Ch17)
    H4: the effect of high debt aversion is the same in a probit or logit as
    in the LPM. Compare average partial effects (APE).
    Main specifications: Table 3A column (2) for has_debt and Table 4
    column (2) for applied_new_bank_loan.
==============================================================================*/

/*--- has debt ---*/
eststo e1_lpm_hd: regress has_debt i.high_debt_aversion `controls' `fe2_dummies' if s_hd, vce(cluster municipality)
scalar b_lpm_hd  = _b[1.high_debt_aversion]
scalar se_lpm_hd = _se[1.high_debt_aversion]
* fitted probabilities outside 0 to 1 (a known weakness of the LPM)
predict phat_hd if e(sample), xb
count if phat_hd < 0 & e(sample)
scalar n_below_hd = r(N)
count if phat_hd > 1 & phat_hd < . & e(sample)
scalar n_above_hd = r(N)

* the probit and logit use 881 firms, not 884: Stata drops 3 firms whose
* dummy category predicts has_debt perfectly (the LPM keeps them). The
* number dropped is printed with the key numbers in section 7.
probit has_debt i.high_debt_aversion `controls' `fe2_dummies' if s_hd, vce(cluster municipality)
scalar n_probit_hd = e(N)
eststo e1_probit_hd: margins, dydx(high_debt_aversion) post
scalar b_probit_hd  = _b[1.high_debt_aversion]
scalar se_probit_hd = _se[1.high_debt_aversion]

logit has_debt i.high_debt_aversion `controls' `fe2_dummies' if s_hd, vce(cluster municipality)
eststo e1_logit_hd: margins, dydx(high_debt_aversion) post
scalar b_logit_hd  = _b[1.high_debt_aversion]
scalar se_logit_hd = _se[1.high_debt_aversion]

/*--- applied for a new bank loan ---*/
eststo e1_lpm_ab: regress applied_new_bank_loan i.high_debt_aversion `controls' `fe2_dummies' if s_ab, vce(cluster municipality)
scalar b_lpm_ab  = _b[1.high_debt_aversion]
scalar se_lpm_ab = _se[1.high_debt_aversion]
predict phat_ab if e(sample), xb
count if phat_ab < 0 & e(sample)
scalar n_below_ab = r(N)
count if phat_ab > 1 & phat_ab < . & e(sample)
scalar n_above_ab = r(N)

probit applied_new_bank_loan i.high_debt_aversion `controls' `fe2_dummies' if s_ab, vce(cluster municipality)
eststo e1_probit_ab: margins, dydx(high_debt_aversion) post
scalar b_probit_ab  = _b[1.high_debt_aversion]
scalar se_probit_ab = _se[1.high_debt_aversion]

logit applied_new_bank_loan i.high_debt_aversion `controls' `fe2_dummies' if s_ab, vce(cluster municipality)
eststo e1_logit_ab: margins, dydx(high_debt_aversion) post
scalar b_logit_ab  = _b[1.high_debt_aversion]
scalar se_logit_ab = _se[1.high_debt_aversion]

esttab e1_lpm_hd e1_probit_hd e1_logit_hd e1_lpm_ab e1_probit_ab e1_logit_ab ///
    using "output/ext1_probit_logit.csv", replace keep(1.high_debt_aversion) ///
    b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) stats(N, fmt(0)) ///
    mtitles("Has debt LPM" "Has debt Probit" "Has debt Logit" ///
            "Applied LPM" "Applied Probit" "Applied Logit")


/*==============================================================================
    6. EXTENSION E2: DOES DEBT AVERSION MATTER WHEN SURVIVAL IS UNCERTAIN? (Ch07)
    H5: among owners who are not sure their firm will survive the crisis,
    when the need for new financing is greatest, high debt aversion still
    lowers the chance of applying for a bank loan. If debt aversion is a
    preference, the gap should remain; if need overrides it, the gap should
    shrink. The paper uses firm survival only as a control (fixed effects).
    not_sure is a function of the firm_survival categories, so its own
    effect is absorbed by the survival fixed effects already in the model;
    only the interaction hdaXnotsure enters, and the group difference in
    the intercept is part of those fixed effects.
==============================================================================*/

tabulate not_sure high_debt_aversion if s_ab
* raw application rates by group (Ch07: bysort ... summarize)
bysort not_sure high_debt_aversion: summarize applied_new_bank_loan if s_ab

* (a) interaction model, errors clustered by municipality as in the paper
eststo e2_int: regress applied_new_bank_loan high_debt_aversion hdaXnotsure ///
    `controls' `fe2_dummies' if s_ab, vce(cluster municipality)
* effect of high debt aversion for owners not sure of survival (Ch04: lincom)
lincom high_debt_aversion + hdaXnotsure
scalar b_ns  = r(estimate)
scalar se_ns = r(se)
scalar p_ns  = r(p)
* does the effect differ between owners who are sure and not sure?
test hdaXnotsure
scalar F_int   = r(F)
scalar df1_int = r(df)
scalar df2_int = r(df_r)
scalar p_int   = r(p)
* smallest difference the interaction could detect: 5% two-sided test with
* 80% power, t with the clustered degrees of freedom (Ch04 critical values)
scalar mde_int = (invttail(df2_int, 0.025) + invttail(df2_int, 0.20)) * _se[hdaXnotsure]

* (b) the same model in each group separately
eststo e2_ns: regress applied_new_bank_loan high_debt_aversion `controls' `fe2_dummies' ///
    if s_ab & not_sure == 1, vce(cluster municipality)
eststo e2_sure: regress applied_new_bank_loan high_debt_aversion `controls' `fe2_dummies' ///
    if s_ab & not_sure == 0, vce(cluster municipality)

* (c) check: drop the 18 firms with survival code 5 (answer not described)
eststo e2_int_no5: regress applied_new_bank_loan high_debt_aversion hdaXnotsure ///
    `controls' `fe2_dummies' if s_ab & firm_survival != 5, vce(cluster municipality)

esttab e2_int e2_ns e2_sure e2_int_no5 ///
    using "output/ext2_survival.csv", replace ///
    keep(high_debt_aversion hdaXnotsure) ///
    b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) stats(N r2, fmt(0 3)) ///
    mtitles("Interaction" "Not sure of survival" "Sure of survival" "Interaction, no code 5")

* (d) F-test for differences across groups with interaction terms, as in the
*     Ch07 do-file, with standard errors clustered by municipality as in the
*     paper. H0: the high debt aversion effect and the four attitude slopes
*     are the same for both groups (the intercept difference sits in the
*     survival fixed effects, so the test has five restrictions).
*     The Ch07 Chow test is not used: in the "sure" group every firm has
*     survival code 1, so the group regressions do not hold the same
*     regressors and the Chow formula's k + 1 does not apply.
generate notsureXrisk     = not_sure * risk_appetite
generate notsureXoptimism = not_sure * optimism
generate notsureXdpeople  = not_sure * distrust_people
generate notsureXdbanks   = not_sure * distrust_banks
regress applied_new_bank_loan high_debt_aversion hdaXnotsure `controls' ///
    notsureXrisk notsureXoptimism notsureXdpeople notsureXdbanks ///
    `fe2_dummies' if s_ab, vce(cluster municipality)
test (hdaXnotsure = 0) (notsureXrisk = 0) (notsureXoptimism = 0) ///
     (notsureXdpeople = 0) (notsureXdbanks = 0)
scalar F_grp   = r(F)
scalar df1_grp = r(df)
scalar df2_grp = r(df_r)
scalar p_grp   = r(p)

* save the E2 test results to a table (file write, a standard Stata command;
* the course do-files print these results with display). The degrees of
* freedom are taken from Stata's results, not typed in.
file open t2 using "output/ext2_survival_tests.csv", write replace
file write t2 "test,estimate,se,statistic,df1,df2,p_value" _n
file write t2 "Effect of high aversion when not sure of survival (lincom)," %9.4f (b_ns) "," %9.4f (se_ns) ",,,," %9.4f (p_ns) _n
file write t2 "Interaction hdaXnotsure = 0 (F)," ",," %9.3f (F_int) "," (df1_int) "," (df2_int) "," %9.4f (p_int) _n
file write t2 "Group differences with interactions clustered (F)," ",," %9.3f (F_grp) "," (df1_grp) "," (df2_grp) "," %9.4f (p_grp) _n
file write t2 "Minimum detectable interaction (5% test 80% power)," %9.4f (mde_int) ",,,,," _n
file close t2

* (e) the same question in a probit (Ch17): APE of high debt aversion for
*     owners sure (0) and not sure (1) of survival. The APE is averaged over
*     each group's own firms (margins if), so survival codes and not_sure
*     always match; margins is run once per group so each table column
*     holds one APE named 1.high_debt_aversion, as in E1.
probit applied_new_bank_loan i.high_debt_aversion##i.not_sure `controls' `fe2_dummies' ///
    if s_ab, vce(cluster municipality)
estimates store e2_pr
eststo e2_pr0: margins if e(sample) & not_sure == 0, dydx(high_debt_aversion) post
estimates restore e2_pr
eststo e2_pr1: margins if e(sample) & not_sure == 1, dydx(high_debt_aversion) post
esttab e2_pr0 e2_pr1 using "output/ext2_survival_probit.csv", replace ///
    keep(1.high_debt_aversion) b(3) se(3) star(* 0.10 ** 0.05 *** 0.01) stats(N, fmt(0)) ///
    mtitles("Sure of survival" "Not sure of survival")


/*==============================================================================
    7. KEY NUMBERS FOR THE REPORT (printed in the log)
==============================================================================*/

display _n "KEY NUMBERS"
display "LPM fitted values below 0 / above 1, has debt:  " n_below_hd " / " n_above_hd
display "LPM fitted values below 0 / above 1, applied:   " n_below_ab " / " n_above_ab
display "E2 effect of high aversion when not sure of survival: b = " %6.4f b_ns ///
    ", se = " %6.4f se_ns ", p = " %6.4f p_ns
display "E1 probit/logit sample, has debt: " n_probit_hd " of 884 (perfect prediction drops the rest)"
display "E2 interaction test: F(" df1_int ", " df2_int ") = " %6.3f F_int ", p = " %6.4f p_int
display "E2 clustered group-difference test: F(" df1_grp ", " df2_grp ") = " %6.3f F_grp ", p = " %6.4f p_grp
display "E2 minimum detectable interaction: " %6.4f mde_int


/*==============================================================================
    8. FIGURES
==============================================================================*/

/*--- Figure 1: share of firms with debt at each debt aversion score ---*/
* the N in the note is counted from the data, not typed in
quietly count if !missing(has_debt, debt_aversion)
local n_fig1 = r(N)
graph bar (mean) has_debt if !missing(debt_aversion), over(debt_aversion) ///
    ytitle("Share of firms with debt") ///
    b1title("Debt aversion score (0 to 10)") ///
    title("Debt use by debt aversion score") ///
    note("Source: Paaso, Pursiainen and Torstila (2026) survey, 2020. N = `n_fig1'.")
graph export "output/fig1_debt_by_score.png", replace width(1600)

/*--- Figure 2: effect of high debt aversion across estimators (E1) ---*/
preserve
clear
set obs 6
generate id = _n
replace id = id + 1 if id >= 4
generate b  = .
generate se = .
replace b = b_lpm_hd    in 1
replace b = b_probit_hd in 2
replace b = b_logit_hd  in 3
replace b = b_lpm_ab    in 4
replace b = b_probit_ab in 5
replace b = b_logit_ab  in 6
replace se = se_lpm_hd    in 1
replace se = se_probit_hd in 2
replace se = se_logit_hd  in 3
replace se = se_lpm_ab    in 4
replace se = se_probit_ab in 5
replace se = se_logit_ab  in 6
generate lo = b - 1.96*se
generate hi = b + 1.96*se
label define idl 1 "Has debt: LPM" 2 "Has debt: Probit APE" 3 "Has debt: Logit APE" ///
                 5 "Applied: LPM" 6 "Applied: Probit APE" 7 "Applied: Logit APE"
label values id idl
list id b se lo hi, noobs
twoway (rcap lo hi id, horizontal lcolor(gs8)) ///
       (scatter id b, mcolor(navy)), ///
    xline(0, lpattern(dash)) ylabel(1 2 3 5 6 7, valuelabel angle(0)) yscale(reverse) ///
    ytitle("") xtitle("Effect of high debt aversion (probability)") ///
    title("High debt aversion across estimators") ///
    legend(order(2 "Estimate" 1 "95% confidence interval")) ///
    note("Controls and fixed effects as in Table 3A col. (2) and Table 4 col. (2).")
graph export "output/fig2_estimators.png", replace width(1600)
restore

display "02_analysis.do finished. Tables and figures are in output/."
