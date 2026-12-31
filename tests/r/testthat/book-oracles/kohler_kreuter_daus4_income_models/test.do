* Kohler, Kreuter, and Haensch, Data Analysis Using Stata, 4th ed.
* Companion do-file anincome.do: nested income regressions.
* The esttab table export is omitted.
version 19.5
use data1, clear
generate men = sex==1
replace emp = . if emp==5
levelsof emp, local(K)
foreach k of local K {
    generate emp`k' = emp==`k' if !missing(emp)
}
generate age = 2020 - ybirth
mark touse
markout touse men emp yedu age income
summarize age if touse, meanonly
replace age = age-r(mean)
summarize yedu if touse, meanonly
replace yedu = yedu - r(mean)
generate menage = men*age
reg income men age if touse
reg income men age emp2 emp4 yedu if touse
reg income men age emp2 emp4 yedu menage if touse
