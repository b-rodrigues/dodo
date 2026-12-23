* eltmle_analysis.do: TMLE for the effect of smoking cessation on weight (NHEFS)
* =============================================================================
* Reproduces the Stata results of the article: the ATE on weight change, and the
* risk ratio (RR) and odds ratio (OR) for a weight gain of 10 kg or more.
* It is the counterpart of tmle_analysis.R.
*
* ANALYSIS
*   Aims       : estimate the effect of quitting smoking on weight, 1971-1982.
*   Data       : nhefs.dta (public; complete cases, n = 1566), the same data as
*                causaldata::nhefs_complete in R. Sex, race, exercise and active
*                are coded from 1 here and from 0 in R; exercise and active
*                enter as numeric scores here and as factors in R.
*   Exposure   : A = qsmk (1 = quit smoking, 0 = kept smoking).
*   Outcomes   : wt82_71 (weight change, kg) for the ATE;
*                gain10 = 1 if wt82_71 >= 10 kg for the RD, RR and OR.
*   Confounders: W = nine baseline covariates measured before the exposure.
*   Estimands  : ATE = E[Y(1)] - E[Y(0)]; RR = psi1 / psi0;
*                OR = odds(psi1) / odds(psi0), with psi_a = E[Y(a)].
*   Assumptions: consistency, positivity, conditional exchangeability (no
*                unmeasured confounding), no interference.
*   Methods    : TMLE (eltmle 4.0.4, 22 Dec 2026 or later) with two Super Learner libraries for the
*                outcome model Q and the propensity model g, and their
*                cross-validated versions (10 folds); covariate balance and
*                positivity plot.
*
* Requirements: R (called by eltmle) and, once,
*   net install github, from("https://haghish.github.io/github/")
*   github install migariane/eltmle
*   ssc install causaldata          (only if nhefs.dta is not available)
*
* Usage: do eltmle_analysis.do
* =============================================================================

* ---------------------------------------------------------------------------
* 1. Setup
* ---------------------------------------------------------------------------
version 15.1
clear all
set more off

local gain_kg 10                 // threshold of the binary outcome (kg)
local cv_seed 1                  // seed of the fold split of cvtmle

local out_dir "_outputs"
capture mkdir "`out_dir'"

* Estimators; the Super Learner library is used for both Q and g
*   tmle      : SL.glm, SL.step, SL.glm.interaction (default)
*   tmleglsrf : the default plus SL.gam, SL.glmnet (lasso) and SL.randomForest
*   cvtmle    : the default library, with Q and g fitted on nine folds and
*               evaluated on the tenth. The result depends on the random split,
*               so the seed is set explicitly.
*   cvtmleglsrf : cross-validated as cvtmle, with the library of tmleglsrf
local libraries tmle tmleglsrf cvtmle cvtmleglsrf

* one row per estimand and library
tempname results
tempfile summary
postfile `results' str10 estimand str24 outcome str12 library ///
    double(est se lower upper) using "`summary'"

* ---------------------------------------------------------------------------
* 2. Data
* ---------------------------------------------------------------------------
* The local file is used if it is there; otherwise the data are downloaded.
capture use "nhefs.dta", clear
if _rc {
    causaldata nhefs_complete, use clear download wd
}

local A qsmk
local W sex race age school smokeintensity smokeyrs exercise active wt71

gen byte gain10 = wt82_71 >= `gain_kg' if !missing(wt82_71)
label variable gain10 "Weight gain >= `gain_kg' kg"

display _newline "Weight change (kg) by exposure group:"
tabstat wt82_71, by(`A') statistics(n mean sd) format(%9.3f)

display _newline "Weight gain of `gain_kg' kg or more by exposure group:"
tabulate `A' gain10, row nokey

* ---------------------------------------------------------------------------
* 3. ATE: weight change in kg
* ---------------------------------------------------------------------------
* bal adds the covariate balance table and the positivity plot. eltmle also
* prints an RR and an OR here: they refer to the outcome rescaled to [0, 1],
* depend on its range and are not interpreted. Section 4 uses a binary outcome.
* With this continuous outcome cvtmleglsrf takes several minutes.
foreach library of local libraries {
    local bal = cond("`library'" == "tmle", "bal", "")
    local seed = cond(inlist("`library'", "cvtmle", "cvtmleglsrf"), "seed(`cv_seed')", "")
    display _newline "--- ATE (kg): `library' ---"
    eltmle wt82_71 `A' `W', `library' `bal' `seed'
    post `results' ("ATE (kg)") ("Weight change (kg)") ("`library'") ///
        (r(ATEtmle)) (r(ATE_SE_tmle)) (r(ATE_LCIa)) (r(ATE_UCIa))
    if "`bal'" != "" {
        graph export "`out_dir'/eltmle_bal.pdf", replace
    }
}

* ---------------------------------------------------------------------------
* 4. RD, RR and OR: weight gain of 10 kg or more
* ---------------------------------------------------------------------------
* eltmle returns the RR, the OR and the SE of their logarithms. The 95% CI is
* built on the log scale and exponentiated.
foreach library of local libraries {
    display _newline "--- Weight gain of `gain_kg' kg or more: `library' ---"
    local seed = cond(inlist("`library'", "cvtmle", "cvtmleglsrf"), "seed(`cv_seed')", "")
    eltmle gain10 `A' `W', `library' `seed'
    local outcome "Weight gain >= `gain_kg' kg"
    post `results' ("RD") ("`outcome'") ("`library'") ///
        (r(ATEtmle)) (r(ATE_SE_tmle)) (r(ATE_LCIa)) (r(ATE_UCIa))
    post `results' ("RR") ("`outcome'") ("`library'") ///
        (r(CRR)) (r(SE_log_CRR)) ///
        (exp(ln(r(CRR)) - 1.96 * r(SE_log_CRR))) ///
        (exp(ln(r(CRR)) + 1.96 * r(SE_log_CRR)))
    post `results' ("OR") ("`outcome'") ("`library'") ///
        (r(MOR)) (r(SE_log_MOR)) ///
        (exp(ln(r(MOR)) - 1.96 * r(SE_log_MOR))) ///
        (exp(ln(r(MOR)) + 1.96 * r(SE_log_MOR)))
}
postclose `results'

* ---------------------------------------------------------------------------
* 5. Summarise and save
* ---------------------------------------------------------------------------
use "`summary'", clear
label variable se "SE (log scale for RR and OR)"

display _newline "Summary (se is on the log scale for RR and OR):"
format est se lower upper %7.4f
list estimand library est se lower upper, noobs separator(0)

format est se lower upper %18.0g
export delimited using "`out_dir'/eltmle_summary.csv", replace

display _newline "Saved outputs to `out_dir'/"
