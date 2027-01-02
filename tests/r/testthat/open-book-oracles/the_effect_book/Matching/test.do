* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Extracted from https://theeffectbook.net/ch-Matching.html
* --- Stata block 1 ---
use black_politicians.dta, clear

* Create an id variable based on row number,
* which will be used to locate match IDs
g id = _n

* teffects nnmatch does nearest-neighbor matching using first the outcome 
* variable and the matching variables then the treatment variable.
* The generate option creates variables with the match identities
teffects nnmatch (responded medianhhincom blackpercent leg_democrat) ///
    (leg_black), nneighbor(1) metric(mahalanobis) gen(match)
* Note this will produce a treatment effect by itself
* Doing anything else with the match in Stata is pretty tricky
* (or using a caliper). If you want either of those you may want to 
* look into the mahapick or psmatch2 packages
* Although these won't give the most accurate standard errors

* --- Stata block 2 ---
* If necessary: ssc install cem
use black_politicians.dta, clear

* Specify our matching variables and treatment. We can also specify 
* how many bins for our variables - (#2) means 2 bins.
* We MUST DO this for binary variables-otherwise
* it will try to split this binary variable into more bins!
* [reduced: cem] cem medianhhincom blackpercent leg_democrat(#2), tr(leg_black)

* Then we can use the cem_weights variable as iweights
reg responded leg_black [iweight = cem_weights]

* --- Stata block 3 ---
* If necessary: ssc install ebalance
use black_politicians.dta, clear

* Specify the treatment and matching variables
* And then in targets() specify which moments to match
* 1 for means, 2 for variances, 3 for skew
* Let's do means and variances for our continuous variables
* and just means for our binary matching variable (leg_democrat)
* and store the resulting weights in wt
* [reduced: ebalance] ebalance leg_black medianhhincom blackpercent leg_democrat, ///
    targets(2 2 1) g(wt)

* Use pweight = wt to adjust estimates
reg responded leg_black [pw = wt]

* --- Stata block 4 ---
use black_politicians.dta, clear

* We can estimate our own propensity score with probit or logit
logit leg_black medianhhincom blackpercent leg_democrat
* Get predicted values for our propensity score
predict ps, pr

* "Trim" control observations outside of 
* treated propensity score range
* (we'll discuss this later in Common Support)
summ ps if leg_black
replace ps = . if ps < r(min) | ps > r(max)

* Get inverse probability weights
g ipw = 1/ps if leg_black
replace ipw = 1/(1-ps) if !leg_black

* Use inverse weights in regression
reg responded leg_black [pw = ipw]
* (or see the bootstrap standard error example in the section on doubly
* robust estimation, or the simulation chapter) Note that simple vce(bootstrap) 
* won't work since it won't bootstrap the matching process

* Or do everything in teffects
* (This will use improved standard errors,
* unless you've done bootstrap,
* but won't let us do the trim)
teffects ipw (responded) (leg_black medianhhincom ///
    blackpercent leg_democrat, logit)

* --- Stata block 5 ---
use black_politicians.dta, clear

* If we start with teffects...
teffects ipw (responded) (leg_black medianhhincom ///
    blackpercent leg_democrat, logit)

* We can check the balance of a given matching variable
* using tebalance, density which shows both raw and weighted balance
tebalance density medianhhincom

* --- Stata block 6 ---
use black_politicians.dta, clear

* Use any matching method to get weights
* We'll use coarsened exact matching like in the original
* [reduced: cem] cem medianhhincom blackpercent leg_democrat(#2), tr(leg_black)

reg responded i.treat_out##i.leg_black nonblacknonwhite leg_democrat ///
    leg_senator south blackpercent black_medianhh white_medianhh ///
    statessquire totalpop urbanpercent [iweight=cem_weights]

* --- Stata block 7 ---
use black_politicians.dta, clear

* Wrap this in a program so we can bootstrap
capture program drop ipwra
program def ipwra, rclass
quietly{    
    * Estimate propensity
    logit leg_black medianhhincom blackpercent leg_democrat
    * Get predicted values for our propensity score
    predict ps, pr
    
    * "Trim" control observations outside of 
    * treated propensity score range
    summ ps if leg_black
    replace ps = . if ps < r(min) | ps > r(max)
    
    * Get inverse probability weights
    g ipw = 1/ps if leg_black
    replace ipw = 1/(1-ps) if !leg_black
    
    * Regress treated and nontreated separately, 
    * then predict for whole sample
    regress responded medianhhincom blackpercent ///
        leg_democrat [pw = ipw] if !leg_black
    predict untreated_outcome
    regress responded medianhhincom blackpercent ///
        leg_democrat [pw = ipw] if leg_black
    predict treated_outcome
    
    * Compare means
    summarize untreated_outcome
    local unt_mean = r(mean)
    summarize treated_outcome
    local tr_mean = r(mean)
    
    local diff = `tr_mean' - `unt_mean'
}

drop ps ipw untreated_outcome treated_outcome
return scalar diff = `diff'
end

* And a version for bootstrapping
capture program drop ipwra_b
program def ipwra_b, rclass
    preserve
    * Create bootstrap sample
    bsample
    * Estimate
    ipwra
    * Bring back original data
    restore
    return scalar diff = r(diff)
end

* Run once with original data
ipwra
local effect = r(diff)
* Then boostrap
simulate diff = r(diff), reps(2000): ipwra_b    
local N = _N
bstat, stat(`effect') n(`N')

* Or skip all that and just use teffects ipwra (no trim here though)
use black_politicians.dta, clear
teffects ipwra (responded medianhhincom blackpercent leg_democrat) ///
    (leg_black medianhhincom blackpercent leg_democrat, logit)
