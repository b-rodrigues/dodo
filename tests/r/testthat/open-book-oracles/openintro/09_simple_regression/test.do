* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code extracted from OpenIntroStat_oilabs-stata/09_simple_regression/simple_regression_stata.Rmd
use "mlb11.dta"

cor runs at_bats

regress runs at_bats

* [reduced: twoway] twoway scatter runs at_bats || lfit runs at_bats

regress runs at_bats
* [reduced: rvfplot] rvfplot, yline(0)

regress runs at_bats
predict runresid, residual

* [reduced: histogram] histogram runresid

qnorm runresid
