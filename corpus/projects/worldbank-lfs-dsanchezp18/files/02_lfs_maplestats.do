* ============================================================
* Labour Force Survey: Alberta and Canada since 2019
* Author: Daniel Sanchez Pazmiño
* Purpose: Download monthly labour market rates from Statistics Canada
*          and compare Alberta with Canada, Quebec, Ontario and BC.
*          Series and download request found with MapleStats.
* Inputs:  Statistics Canada, table 14-10-0287-01 (15 vectors, both
*          genders, 15 years and over, seasonally adjusted)
* Outputs: lfs_rates.csv
*          lfs_rates.dta
*          lfs_summary.xlsx
*          lfs_unemployment.png
*          lfs_alberta_gap.png
* ============================================================

version 18
clear all
set more off

* 0. Setup ----


* STATA_PYTHON is the path of a Python version that Stata 18 supports.
* Without it, Stata uses the Python it is already configured with.

local python_path : environment STATA_PYTHON
if "`python_path'" != "" set python_exec "`python_path'"

* 1. Download from Statistics Canada ----

* The API returns JSON, which Stata cannot read, so Stata's built-in
* Python downloads it and writes a CSV. No extra packages are needed.

python:
import csv, json, urllib.request

geos = ["Canada", "Quebec", "Ontario", "Alberta", "British Columbia"]
rates = ["unemployment", "participation", "employment"]
ids = [2062815, 2063760, 2063949, 2064516, 2064705]
ids += [2062816, 2063761, 2063950, 2064517, 2064706]
ids += [2062817, 2063762, 2063951, 2064518, 2064707]
vectors = dict(zip(ids, [(geo, rate) for rate in rates for geo in geos]))

url = "https://www150.statcan.gc.ca/t1/wds/rest/getDataFromVectorsAndLatestNPeriods"
body = json.dumps([{"vectorId": v, "latestN": 120} for v in vectors]).encode()
headers = {"Content-Type": "application/json", "User-Agent": "Mozilla/5.0"}
request = urllib.request.Request(url, data=body, headers=headers)
series = [item["object"] for item in json.load(urllib.request.urlopen(request, timeout=120))]

rows = [(*vectors[s["vectorId"]], p["refPer"], p["value"])
        for s in series for p in s["vectorDataPoint"]]
out = open("lfs_rates.csv", "w", newline="", encoding="utf-8")
_ = csv.writer(out).writerows([("geography", "indicator", "refper", "value")] + rows)
out.close()
end

* 2. Prepare data ----

import delimited "lfs_rates.csv", clear varnames(1) encoding("utf-8")

generate month = mofd(date(refper, "YMD"))
format month %tm
keep if month >= tm(2019m1)
drop refper

* 3. Summary table: 2019 average against the last 12 months ----

summarize month
local last = r(max)

preserve
bysort geography indicator: egen avg_2019 = mean(cond(year(dofm(month)) == 2019, value, .))
bysort geography indicator: egen avg_last12 = mean(cond(month > `last' - 12, value, .))
keep if month == `last'
rename value latest
generate change_pp = avg_last12 - avg_2019
order indicator geography avg_2019 avg_last12 change_pp latest month
sort indicator geography
format avg_2019 avg_last12 change_pp latest %4.1f
list, sepby(indicator) noobs
export excel using "lfs_summary.xlsx", firstrow(variables) replace
restore

* 4. Figures ----

* One row per place and month, one column per rate
reshape wide value, i(geography month) j(indicator) string
rename value* *
save "lfs_rates.dta", replace

local source "Source: Statistics Canada, table 14-10-0287-01. Seasonally adjusted."

twoway (line unemployment month if geography == "Quebec", lcolor(gs11)) ///
    (line unemployment month if geography == "Ontario", lcolor(gs8)) ///
    (line unemployment month if geography == "British Columbia", lcolor(gs8) lpattern(dash)) ///
    (line unemployment month if geography == "Canada", lcolor(black) lwidth(medthick)) ///
    (line unemployment month if geography == "Alberta", lcolor(orange_red) lwidth(thick)), ///
    legend(order(5 "Alberta" 4 "Canada" 1 "Quebec" 2 "Ontario" 3 "BC") rows(1) position(6)) ///
    title("Unemployment rate, 15 years and over") ytitle("Percent") xtitle("") note("`source'")
graph export "lfs_unemployment.png", replace width(1600)

* Alberta minus Canada, in percentage points
keep if inlist(geography, "Alberta", "Canada")
sort month geography
foreach rate in unemployment participation employment {
    by month: generate gap_`rate' = `rate'[1] - `rate'[2]
}
by month: keep if _n == 1

twoway line gap_unemployment gap_participation gap_employment month, yline(0) ///
    legend(order(1 "Unemployment" 2 "Participation" 3 "Employment") rows(1) position(6)) ///
    title("Alberta minus Canada") ytitle("Percentage points") xtitle("") note("`source'")
graph export "lfs_alberta_gap.png", replace width(1600)
