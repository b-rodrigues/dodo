* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* hansen1.do-Create our own versions of the Hansen (2015) figures and tables.  
clear
capture log close

* Install packages:
* net install rdrobust, from(https://raw.githubusercontent.com/rdpackages/rdrobust/master/stata) replace
* net install rddensity, from(https://raw.githubusercontent.com/rdpackages/rddensity/master/stata) replace
* net install lpdensity, from(https://sites.google.com/site/nppackages/lpdensity/stata) replace
* ssc install cmogram

use hansen_dwi.dta, clear

* Recover recorded thousandths of BAC from the stored floats.
recast double bac1
replace bac1 = round(bac1 * 1000) / 1000

* Checking for manipulation in the running variable first by plotting a histogram
* [reduced: hist] hist bac1, discrete width(0.001) color(gs10%90) scheme(sj) xline(0.08) title("BAC Histogram")

* [reduced: rddensity] rddensity bac1, c(0.08) plot
