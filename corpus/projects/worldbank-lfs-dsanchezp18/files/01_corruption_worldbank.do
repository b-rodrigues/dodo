* ============================================================
* Regulation and Corruption with live World Bank data
* Author: Daniel Sanchez Pazmiño
* Purpose: Run the regressions in code/analysis/01_main_regressions.R
*          (replication-holcombe), downloading the World Bank variables
*          instead of reading them from the CSV.
* Inputs:  World Bank API, 2018 (GDP per capita, population, resource
*          rents, control of corruption)
*          corruption_final.csv, copied from data/final in the GitHub
*          repository dsanchezp18/replication-holcombe (CPI, regulation,
*          government expenditure and country traits)
* Outputs: worldbank_2018.csv (copy of the World Bank input)
*          corruption_worldbank.dta
*          regressions_cpi.xlsx
*          regressions_cci.xlsx
* ============================================================

version 18
clear all
set more off

* 0. Setup ----

* wbopendata is the World Bank's download command (needed once)
capture which wbopendata
if _rc ssc install wbopendata


* 1. Download World Bank indicators ----

local indicators "NY.GDP.PCAP.PP.KD;SP.POP.TOTL;NY.GDP.TOTL.RT.ZS"
local indicators "`indicators';NY.GDP.PETR.RT.ZS;NY.GDP.MINR.RT.ZS;GOV_WGI_CC.EST"

wbopendata, indicator("`indicators'") long clear

* 2018 is the year of the World Bank columns in the original CSV
keep if year == 2018

rename countrycode code
rename ny_gdp_pcap_pp_kd gdp_pc
rename sp_pop_totl pop
rename ny_gdp_totl_rt_zs nat
rename ny_gdp_petr_rt_zs oil
rename ny_gdp_minr_rt_zs min
rename gov_wgi_cc_est cci

keep code gdp_pc pop nat oil min cci

* Keep a copy of the download, since the World Bank revises its data

export delimited "worldbank_2018.csv", replace

tempfile worldbank
save `worldbank'

* 2. Add the variables from other sources ----

import delimited "corruption_final.csv", clear varnames(1)

keep code country region cpi reg govexp scandinavia pres agedem prot col_uk legint

* Countries missing from the World Bank file stay, with missing values.
* World Bank regional aggregates are dropped.
merge 1:1 code using `worldbank', keep(master match)
tabulate _merge
list code country if _merge == 1
drop _merge

generate lgdp_pc = ln(gdp_pc)
generate lpop = ln(pop)

save "corruption_worldbank.dta", replace

* 3. Descriptive statistics ----

summarize cpi cci reg govexp gdp_pc pop nat oil min
correlate reg legint

* 4. Regressions ----

* HC3 standard errors, the default of car::hccm() in the R script

* Scandinavia, government size and presidential democracy
regress cpi scandinavia, vce(hc3)
estimates store m1

regress cpi reg govexp, vce(hc3)
estimates store m2

regress cpi scandinavia reg govexp, vce(hc3)
estimates store m3

regress cpi pres, vce(hc3)
estimates store m4

regress cpi pres govexp reg, vce(hc3)
estimates store m5

regress cpi pres scandinavia, vce(hc3)
estimates store m6

regress cpi pres scandinavia govexp reg, vce(hc3)
estimates store m7

* Full set of controls, corruption measured with CPI (higher = cleaner)
local controls "scandinavia agedem prot col_uk lgdp_pc reg govexp lpop nat"

regress cpi `controls', vce(hc3)
estimates store m8

regress cpi `controls' pres, vce(hc3)
estimates store m9

regress cpi `controls' legint, vce(hc3)
estimates store m10

* Same controls, corruption measured with CCI (higher = cleaner)
regress cci `controls', vce(hc3)
estimates store m11

regress cci `controls' pres, vce(hc3)
estimates store m12

regress cci `controls' legint, vce(hc3)
estimates store m13

regress cci `controls' legint oil min, vce(hc3)
estimates store m14

* 5. Heteroskedasticity tests ----

* The options rhs and iid give the same test as lmtest::bptest() in R
quietly regress cpi `controls' legint
estat hettest, rhs iid

quietly regress cci `controls' legint oil min
estat hettest, rhs iid

* 6. Export tables ----

etable, estimates(m1 m2 m3 m4 m5 m6 m7 m8 m9 m10) mstat(N) mstat(r2) ///
    showstars showstarsnote title("Dependent variable: CPI") ///
    export("regressions_cpi.xlsx", replace)

etable, estimates(m11 m12 m13 m14) mstat(N) mstat(r2) ///
    showstars showstarsnote title("Dependent variable: CCI") ///
    export("regressions_cci.xlsx", replace)
