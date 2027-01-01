* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Extracted from https://theeffectbook.net/ch-InstrumentalVariables.html
* --- Stata block 1 ---
use social_insure.dta, clear

* We want village fixed effects, but that's currently a string
encode village, g(villid)

* The order doesn't matter, but we need controls here
* as well as (endogenous = instrument)
* don't forget to specify the estimator 2sls!
* and we cluster on address
* and also show the first stage with the first option
ivregress 2sls takeup_survey (pre_takeup_rate = default) male age agpop ///
    ricearea_2010 literacy intensive risk_averse disaster_prob ///
    i.villid, cluster(address) first
