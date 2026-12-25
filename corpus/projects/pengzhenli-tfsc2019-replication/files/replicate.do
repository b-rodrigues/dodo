* replicate.do -- Du, Li & Yan (2019) TFSC 146: 297-303
* Green technology innovations and CO2 emissions: panel threshold model
clear all
set more off
* run from the repository root (see README)
log using output/results.log, replace text

*---------- 1. Build the 71-economy, 1996-2012 balanced panel ----------
use "data/rawdata1.dta", clear
keep if inrange(year,1996,2012)
keep countrycode country year rgdpe rgdpo pop CO2 patentcounts trade urban indshare renewable

* Ratio_ind: paper says "industrial sector share, from CSMAR", but its Table 1
* stats match WB NV.IND.MANF.ZS (manufacturing VA % GDP), WDI vintage 2017-12 /
* 2018-04 (H group: 16.7/5.69/1.52/16.9/31.37 identical). Local indshare is
* NV.IND.TOTL.ZS (WDI 2015-12), total industry share -- NOT the paper's variable.
* wb_manuf_share.csv = WDI-archive 2018-04, gaps filled from 2014-04 (BGR, CAN,
* IDN, UZB). Remaining 20 cells (HKG 96-99, ISL 96, RUS 96-01, TKM 05-12, USA 96)
* are interpolated/extrapolated below.
preserve
    import delimited data/wb_manuf_share.csv, clear varnames(1)
    rename (cc v) (countrycode manuf)
    drop src
    tempfile m
    save `m'
restore
merge 1:1 countrycode year using `m', nogen keep(master match)
egen id = group(countrycode)
xtset id year
* fill the few gaps in manuf by within-country linear interpolation/extrapolation
bysort id (year): ipolate manuf year, gen(manuf_i) epolate
replace manuf_i = 0 if manuf_i < 0
* ARM (1 obs) and BGR (0 obs) cannot be interpolated: impute from total
* industry share using the sample-wide median manuf/industry ratio
bysort id: egen nman = count(manuf)
gen ratio_mi = manuf/indshare
egen medratio = median(ratio_mi)
replace manuf_i = indshare*medratio if nman < 2
drop nman ratio_mi medratio

* Variables as defined in the paper
gen Per_CO2  = CO2/pop/1000               // tons per person (CO2 in kt, pop in millions)
gen Per_GDP  = rgdpo/pop                  // 2011 US$ per person (PWT 9.0 rgdpo)
gen lnPerCO2 = ln(Per_CO2)
gen lnPatent = ln(1+patentcounts)         // footnote 1
gen lnPerGDP = ln(Per_GDP)
gen lnPerGDP2 = lnPerGDP^2
gen Ratio_trade = trade
gen Ratio_urban = urban
gen Ratio_ind   = manuf_i
gen Ratio_ind_alt = indshare              // alternative: total industry share (local data)
gen Ratio_renew = renewable
egen maxgdp = max(Per_GDP)
gen Ratio_gap = Per_GDP/maxgdp            // threshold variable
gen L_lnPatent = L.lnPatent

* High-income dummy D (World Bank classification, Table A1)
gen D = inlist(countrycode,"AUS","AUT","BEL","CAN","CHE","CHL","CYP","CZE","DEU") ///
      | inlist(countrycode,"DNK","ESP","EST","FIN","FRA","GBR","GRC","HKG","HRV") ///
      | inlist(countrycode,"HUN","IRL","ISL","ISR","ITA","JPN","KOR","LTU","LUX") ///
      | inlist(countrycode,"LVA","NLD","NOR","NZL","POL","PRT","SAU","SGP","SVK") ///
      | inlist(countrycode,"SVN","SWE","USA")
gen lnPatent_D   = lnPatent*D
gen L_lnPatent_D = L_lnPatent*D
label var D "High-income (World Bank)"
save data/panel71.dta, replace

*---------- Table 1: summary statistics by group ----------
di _n "===== TABLE 1 ====="
bysort D: tabstat patentcounts Per_CO2 Per_GDP Ratio_trade Ratio_urban Ratio_ind Ratio_ind_alt Ratio_renew, ///
    stat(mean sd min p50 max) col(stat) format(%9.3f)

*---------- Table 2: FE with exogenous group dummy ----------
di _n "===== TABLE 2 ====="
local X lnPerGDP lnPerGDP2 Ratio_trade Ratio_urban Ratio_ind Ratio_renew
eststo clear
* Model I
xtreg lnPerCO2 lnPatent `X', fe
estimates store fe1
xtreg lnPerCO2 lnPatent `X', re
hausman fe1 ., sigmamore
xtreg lnPerCO2 lnPatent `X', fe vce(robust)
eststo m1
* Model II
xtreg lnPerCO2 lnPatent lnPatent_D `X', fe
estimates store fe2
xtreg lnPerCO2 lnPatent lnPatent_D `X', re
hausman fe2 ., sigmamore
xtreg lnPerCO2 lnPatent lnPatent_D `X', fe vce(robust)
eststo m2
* Model III
xtreg lnPerCO2 L_lnPatent `X', fe
estimates store fe3
xtreg lnPerCO2 L_lnPatent `X', re
hausman fe3 ., sigmamore
xtreg lnPerCO2 L_lnPatent `X', fe vce(robust)
eststo m3
* Model IV
xtreg lnPerCO2 L_lnPatent L_lnPatent_D `X', fe
estimates store fe4
xtreg lnPerCO2 L_lnPatent L_lnPatent_D `X', re
hausman fe4 ., sigmamore
xtreg lnPerCO2 L_lnPatent L_lnPatent_D `X', fe vce(robust)
eststo m4
capture esttab m1 m2 m3 m4 using output/table2.txt, replace se star(* 0.10 ** 0.05 *** 0.01) ///
    b(%9.4f) se(%9.4f) stats(N N_g, labels("Obs" "Groups")) title("Table 2 replication")
capture esttab m1 m2 m3 m4, se star(* 0.10 ** 0.05 *** 0.01) b(%9.4f) se(%9.4f)

* Table 2 with alternative Ratio_ind (total industry share)
di _n "===== TABLE 2 (alt Ratio_ind = indshare) ====="
local Xa lnPerGDP lnPerGDP2 Ratio_trade Ratio_urban Ratio_ind_alt Ratio_renew
xtreg lnPerCO2 lnPatent `Xa', fe vce(robust)
xtreg lnPerCO2 lnPatent lnPatent_D `Xa', fe vce(robust)

*---------- Table 3: see table3.do (run separately) ----------

*---------- Table 4 / Figs 1-3: regime classification at c = 0.4117 ----------
di _n "===== TABLE 4 ====="
gen upper = Ratio_gap > 0.4117
bysort countrycode: egen nup = total(upper)
gen regime = cond(nup==17,"Upper",cond(nup==0,"Lower","Transition"))
preserve
    collapse (first) regime, by(country)
    sort regime country
    list, sepby(regime) noobs
restore
di _n "===== Fig 1-3 data: by year and regime ====="
table year upper, stat(count Per_CO2) stat(mean Per_CO2) stat(mean patentcounts) nformat(%9.2f)
di "Threshold in US$: " 0.4117*maxgdp[1]
log close
