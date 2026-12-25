* stacked example: Medicaid expansion and the uninsured rate
* Run from the repository root.
clear all
adopath ++ "ado"

use "data/medicaid", clear

* Step 1: how do different event windows trade off sample size?
stacked kappa, time(year) unit(state) adopt(adopt_year) kpre(1/4) kpost(1/4)

* Step 2: build the stacked dataset (kappa_pre = 3, kappa_post = 2)
stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)

* Step 3: Q-weighted event-study regression, clustered by state
stacked reg uninsured, cluster(state)

* Step 4: plots
stacked plot, title("Effect of Medicaid expansion on uninsured rate")
stacked levels uninsured, plot

* Bonus: same regression with unit-by-sub-experiment and year-by-sub-
* experiment fixed effects via reghdfe (install with: ssc install reghdfe)
capture which reghdfe
if _rc == 0 {
    stacked reg uninsured, cluster(state) absorb(state#sub_exp year#sub_exp)
}
