* Stata code extracted from OpenIntroStat_oilabs-stata/09_simple_regression/simple_regression_stata.Rmd
use "mlb11.dta"

cor runs at_bats

regress runs at_bats

twoway scatter runs at_bats || lfit runs at_bats

regress runs at_bats
rvfplot, yline(0)

regress runs at_bats
predict runresid, residual

histogram runresid

qnorm runresid
