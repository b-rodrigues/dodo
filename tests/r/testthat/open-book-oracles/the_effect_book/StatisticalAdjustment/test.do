* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Extracted from https://theeffectbook.net/ch-StatisticalAdjustment.html
* --- Stata block 1 ---
* ssc install causaldata if you haven't yet!
use restaurant_inspections.dta, clear

* Create NumberofLocations
by business_name, sort: g NumberofLocations = _N

* Perform the first, one-predictor regression
regress inspection_score NumberofLocations
* Store our results for estout
estimates store m1

* Now add year as a control
regress inspection_score NumberofLocations year
estimates store m2

* use esttab to create a regression table
* note esttab defaults to t-statistics, so we use
* the se option to put standard errors instead
* we'll save the result as regression_table.html
* (see help esttab for other options)
* [reduced: esttab] esttab m1 m2 using regression_table.html, se replace

* --- Stata block 2 ---
use restaurant_inspections.dta, clear

* ## interacts variables
* Interact a variable with itself to get a square!
* use c. to let Stata know it's continuous
reg inspection_score c.numberoflocations##c.numberoflocations year

* look at the results in a nicer table
* [reduced: esttab] esttab

* Use margins with the dydx() option to get the effect of numberoflocations
* and use at() to specify that you want it when there are 100 locations
margins, dydx(numberoflocations) at(numberoflocations = 100)
* The first term is the effect, second is the SE

* --- Stata block 3 ---
use restaurant_inspections.dta, clear

* ## interacts variables
* use c. to let Stata know locations is continuous
* and i. to let it know weekend is binary
reg inspection_score c.numberoflocations##i.weekend year

* look at the results in a nicer table
* [reduced: esttab] esttab

* Use margins with the dydx() option to get the effect of numberoflocations
* and use at() to specify that you want it when it's the weekend
margins, dydx(numberoflocations) at(weekend = 1)
* The first term is the effect, second is the SE

* --- Stata block 4 ---
use restaurant_inspections.dta, clear

* Use the logit command to regress
logit weekend year

* and the margins command 
margins, dydx(year)

* --- Stata block 5 ---
use restaurant_inspections.dta, clear

* You commonly see people do ", robust" in Stata, but for the
* reasons mentioned above you want vce(hc3) instead.
reg inspection_score weekend year, vce(hc3)

* --- Stata block 6 ---
use restaurant_inspections.dta, clear

* Turn our data into a single time series
collapse (mean) weekend inspection_score, by(year)

* Only use the run of years without gaps
keep if year <= 2009

* Tell Stata we have a time series dataset
tsset year

* Use "newey" instead of "regress"
* We must set maximum lags with lag()
newey inspection_score weekend, lag(3)

* --- Stata block 7 ---
use restaurant_inspections.dta, clear

* for basically any regression command, 
* just add ", vce(cluster)"
reg inspection_score weekend year, vce(cluster weekend)

* --- Stata block 8 ---
use restaurant_inspections.dta, clear

* for most commands, just add ", vce(boot, reps(number-of-samples))"
reg inspection_score weekend year, vce(boot, reps(2000))

* --- Stata block 9 ---
use restaurant_inspections.dta, clear

* Aggregate the data
g Num_Inspections = 1
collapse (mean) inspection_score (min) year ///
    (sum) Num_Inspections, by(business_name)

* Since we want inverse-variance weights,
* we use aweights, or aw for short
reg inspection_score year [aw = Num_Inspections]

* --- Stata block 10 ---
use restaurant_inspections.dta, clear

* NOTE: this code relies on functions introduced in Stata 16. 
* If your Stata is older, instead do ssc install lars and use 
* the lars function (the syntax will be a bit different)

* Standardize all variables
foreach var of varlist inspection_score numberoflocations ///
                    year weekend {
    summ `var'
    replace `var' = (`var' - r(mean))/r(sd)
}

* Use the lasso command to run LASSO while including all interactions 
* and squares, using sel(cv) to select lambda using cross-validation
* "linear" gives us OLS, but logit or probit would work
lasso linear inspection_score ///
    c.numberoflocations##c.year##c.weekend ///
    c.numberoflocations#c.numberoflocations c.year#c.year, sel(cv)
* get list of included coefficients
lassocoef

* Looks like the only one not included is numberoflocations*weekend, 
* so we can rerun OLS without that.
* first, reload the non-standardized values
use restaurant_inspections.dta, clear

reg inspection_score c.numberoflocations##c.year  ///
    c.year##c.weekend c.numberoflocations#c.year#c.weekend ///
    c.numberoflocations#c.numberoflocations c.year#c.year
