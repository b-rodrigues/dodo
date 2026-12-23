/*******************************************************************************

    01_clean.do
    Imports the two raw survey files, checks them, builds the variables used
    in the analysis and saves analysis-ready files in data/clean/.
    Raw files are never edited in place.
    Run from 00_master.do, with Stata's working directory set to the
    project folder (paths below are relative to it).

    Input   data/raw/paaso/cleaned_survey.dta        survey of 917 Finnish
                                                     owner-managers, May-June 2020
            data/raw/paaso/2023_cleaned_survey.dta   follow-up survey, April 2023
    Output  data/clean/survey2020_clean.dta
            data/clean/survey2023_clean.dta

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
    0. CHECK THAT THE RAW FILES ARE IN PLACE
==============================================================================*/

foreach f in "cleaned_survey.dta" "2023_cleaned_survey.dta" {
    capture confirm file "data/raw/paaso/`f'"
    if _rc != 0 {
        display as error "data/raw/paaso/`f' not found. See README.md."
        exit 601
    }
}


/*==============================================================================
    1. 2020 SURVEY (Tables 1, 3A and 4)
    Unit of observation: one firm (the owner-manager who answered the survey)
==============================================================================*/

use "data/raw/paaso/cleaned_survey.dta", clear
describe, short

* the paper reports 917 respondents
count
assert r(N) == 917

* no duplicate rows
duplicates report

* key variables: 0/1 outcomes and the attitude scores
assert inlist(has_debt, 0, 1)              if !missing(has_debt)
assert inlist(had_debt_5y, 0, 1)           if !missing(had_debt_5y)
assert inlist(applied_new_bank_loan, 0, 1) if !missing(applied_new_bank_loan)
assert inrange(debt_aversion, 0, 10)       if !missing(debt_aversion)

* the paper defines high debt aversion as a score of 8 or more
tabulate debt_aversion high_debt_aversion, missing
count if high_debt_aversion != (debt_aversion >= 8) & !missing(debt_aversion, high_debt_aversion)
assert r(N) == 0

* missing values in the variables used in the regressions
foreach v in has_debt had_debt_5y applied_new_bank_loan high_debt_aversion ///
    debt_aversion risk_appetite optimism distrust_people distrust_banks ///
    n_employees industry firm_survival survival_time sales_impact time_to_normal ///
    edu_sector education municipality {
    quietly count if missing(`v')
    display "`v': " r(N) " missing"
}

* variables the authors removed before posting the data (ORBIS ratios and
* self-reported sales and debt), so Table 3 Panel B cannot be replicated
foreach v in total_debt_to_assets net_debt_to_ebit net_debt_to_turnover ///
    cash_to_assets sales_reply_k_w debt_reply_k_w {
    capture confirm variable `v'
    if _rc display "`v': not in the posted data"
}

* labels
label variable has_debt              "Has debt (0/1)"
label variable had_debt_5y           "Has had debt in the past 5 years (0/1)"
label variable high_debt_aversion    "High debt aversion (0/1)"
label variable debt_aversion         "Debt aversion (0 to 10)"
label variable applied_new_bank_loan "Applied for new bank loan during COVID-19 (0/1)"

* extension E2: is the owner sure the firm will survive the crisis?
* firm_survival answers "How does the Covid-19 crisis affect your company's
* future?" (authors' variable list). The data hold codes only. Codes 1 to 4
* follow the paper's order (will survive, probably survive, likely to fail,
* will fail; fewer than 10% in codes 3 and 4, as the paper reports); code 5
* is a fifth answer not described in the package (18 firms).
* not_sure = 1 for every answer other than "will survive", so all firms in
* the Table 4 sample stay in; 02_analysis.do drops code 5 as a check.
tabulate firm_survival, missing
generate byte not_sure = (firm_survival >= 2) if !missing(firm_survival)
label variable not_sure "Owner not sure the firm will survive (0/1)"
generate byte hdaXnotsure = high_debt_aversion * not_sure
label variable hdaXnotsure "High debt aversion x not sure of survival"
assert not_sure == 0 if firm_survival == 1
assert not_sure == 1 if inlist(firm_survival, 2, 3, 4, 5)

compress
save "data/clean/survey2020_clean.dta", replace


/*==============================================================================
    2. 2023 FOLLOW-UP SURVEY (Table 10 Panel A)
    Debt aversion is the 0 to 10 attitude question (debt_attitude). High debt
    aversion is a score above 7, set to 0 when the score is missing. The paper
    does not state this coding, but it reproduces the sample sizes in the
    paper's Table 10 Panel A: 1,023 for the dummy and 1,014 for the score,
    because 9 firms have no score. Dropping those firms would give 1,014
    in both columns.
==============================================================================*/

use "data/raw/paaso/2023_cleaned_survey.dta", clear
describe, short
count
assert r(N) == 1041

assert inlist(isdebt, 0, 1) if !missing(isdebt)
assert inrange(debt_attitude, 0, 10) if !missing(debt_attitude)

generate debt_aversion = debt_attitude if !missing(debt_attitude)
generate byte high_debt_aversion = (debt_aversion > 7) & !missing(debt_aversion)
label variable isdebt             "Has debt (0/1)"
label variable debt_aversion      "Debt aversion (0 to 10)"
label variable high_debt_aversion "High debt aversion (0/1)"

tabulate debt_aversion high_debt_aversion, missing
foreach v in isdebt debt_aversion d_industry d_n_empl d_orgform {
    quietly count if missing(`v')
    display "`v': " r(N) " missing"
}

compress
save "data/clean/survey2023_clean.dta", replace
