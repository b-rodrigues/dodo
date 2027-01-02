* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Extracted from https://theeffectbook.net/ch-RegressionDiscontinuity.html
* --- Stata block 1 ---
use gov_transfers.dta, clear

* Create bins. 15 bins on either side of the cutoff from 
* -.02 to .02, plus 0, means we want "steps" of...
local step = (.02)/15
egen bins = cut(income_centered), at(-.02(`step').02)

* Means within bins
collapse (mean) support, by(bins)

* And graph with a cutoff line
* [reduced: twoway] twoway (line support bins) || (function y = 0, horiz range(support)), ///
 xti("Centered Income") yti("Support")

* --- Stata block 2 ---
use gov_transfers.dta, clear

* Include the running variable, its square (by interaction with itself)
* and interactions of both with treatment, and robust standard errors
reg support i.participation##c.income_centered##c.income_centered, robust

* Create the triangular kernel weight. To start at a weight of 0 at x = 0,
* and impose a bandwidth of .01, we need a "slope" of -1/.01 = 100
* and to go in either direction use the absolute value
g w = 1 - 100*abs(income_centered)
* if further away than .01, the weight is 0, not negative
replace w = 0 if w < 0

reg support i.participation##c.income_centered [aw = w], robust

* --- Stata block 3 ---
* STATA CODE
* If necessary: ssc install rdrobust
use gov_transfers.dta, clear

* Run the RDD model and plot it. Note, by default, 
* rdrobust and rdplot use different
* numbersof polynomial terms. 
* You can set the p() option to standardize them.
* [reduced: rdrobust] rdrobust support income_centered, c(0)
* [reduced: rdplot] rdplot support income_centered, c(0)

* --- Stata block 4 ---
* We will be using ivreghdfe, 
* which must be installed with ssc install ivreghdfe
* along with ftools, ranktest, reghdfe, and ivreg2
use mortgages.dta, clear

* Create an above variable as an instrument
g above = qob_minus_kw > 0

* Impose a bandwidth of 12 quarters on either side
keep if abs(qob_minus_kw) < 12

* Regress, using above as an instrument for veteran status.  
* Note that qob_minus_kw  by itself doesn't need instrumentation 
* so we separate it. Usually I advise against it, 
* but in this case this is easier if we just make our 
* own interaction with g (generate)
g interaction_vet = vet_wwko*qob_minus_kw
g interaction_above = above*qob_minus_kw
* [reduced: ivreghdfe] ivreghdfe home_ownership nonwhite qob_minus_kw ///
    (vet_wwko interaction_vet = above interaction_above),  ///
    absorb(bpl qob) robust

* We can also use regular ol' ivregress but it will be slower
encode bpl, g(bpl_num)
ivregress 2sls home_ownership nonwhite qob_minus_kw i.bpl_num i.qob ///
    (vet_wwko interaction_vet = above interaction_above), robust

* --- Stata block 5 ---
* This uses rdrobust, which must be installed with ssc install rdrobust
use mortgages.dta, clear

* It will apply a bandwidth anyway, but having it
* check the whole bandwidth space will be slow. So let's
* pre-limit it to a reasonable range of 12 quarters
keep if abs(qob_minus_kw) <= 12

* And run rdrobust
* [reduced: rdrobust] rdrobust home_ownership qob_minus_kw, c(0) fuzzy(vet_wwko) covs(nonwhite bpl qob)

* --- Stata block 6 ---
* If necessary, findit rddensity and install the rddensity package
use gov_transfers_density.dta, clear

* Limit to the bandwidth ourselves
keep if abs(income_centered) < .02
* Run the discontinuity check
* [reduced: rddensity] rddensity income_centered, c(0)
