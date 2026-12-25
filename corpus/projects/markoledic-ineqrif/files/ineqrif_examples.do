****************************************************
* ineqrif_examples.do
* Estimate inequality statistics and their standard errors using RIFs
****************************************************

clear all
set more off

sysuse auto, clear
gen double w = weight/1000

* 1. Default: S-Gini with v=2
ineqrif price

* 2. Weighted S-Gini
ineqrif price [pw=w], v(4)

* 3. Generate RIF for S-Gini
ineqrif price [pw=w], statistics(sgini(5)) rif(rif_sg5)
regress rif_sg5 mpg foreign

* 4. Estimate multiple inequality statistics and their standard errors
ineqrif price [pw=w], statistics(gini hoover mld)
ineqrif price [pw=w], statistics(ge(2) atkinson(.5) palma)

* 5. Ratios and shares
ineqrif price [pw=w], statistics(qratio(10,90) sratio(0,10,90,100))
ineqrif price [pw=w], statistics(lorenz(40) share(40,90))

* 6. Save RIFs for multiple inequality measures
ineqrif price [pw=w], statistics(gini qratio(10,90)) rif(rif_g rif_q)

ereturn list
