* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Extracted from https://theeffectbook.net/ch-DescribingRelationships.html
* --- Stata block 1 ---
* Don't forget to install causaldata with ssc install causaldata
* if you haven't yet.
use Mroz.dta, clear
* Keep just working women
keep if lfp == 1
* Get unlogged earnings
g earn = exp(lwg)
* Drop negative other earnings
drop if inc < 0

* 1. Draw a scatterplot
* [reduced: twoway] twoway scatter inc earn, yscale(log) xscale(log)

* 2. Get the conditional mean college attendance
* Note the syntax is different in older versions of Stata, see help table
table wc, stat(mean earn)

* 3. Get the conditional mean by bins
* Create the cut variable with ten groupings
egen inc_cut = cut(inc), group(10) label
table inc_cut, stat(mean earn)

* 4. Draw the LOESS and linear regression curves
* Create the logs manually for the fitted lines
g loginc = log(inc)
* [reduced: twoway] twoway scatter loginc lwg || lowess loginc lwg
* [reduced: twoway] twoway scatter loginc lwg || lfit loginc lwg

* 5. Run a linear regression, by itself and including controls
reg lwg loginc
reg lwg loginc wc k5
