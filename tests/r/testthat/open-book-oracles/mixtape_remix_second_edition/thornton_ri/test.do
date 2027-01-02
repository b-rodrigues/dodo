* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
use "thornton_hiv.dta", clear

* Keep respondents with a known treatment assignment.
drop if missing(any)

tempfile hiv
save "`hiv'", replace

* Calculate the observed signed difference in means (SDO).

egen 	te1 = mean(got) if any==1
egen 	te0 = mean(got) if any==0

collapse (mean) te1 te0
gen 	sdo = te1-te0
keep 	sdo
gen iteration = 1

tempfile permute1
save "`permute1'", replace

* Create 999 datasets with randomized treatment assignments.

forvalues i = 2/1000 {

use "`hiv'", clear

drop any // drop the treatment assignment
set seed `i'
gen random_`i' = runiform()
sort random_`i'
gen one=_n
drop random*
sort one

gen 	any = 0 // create a new one based on randomization
replace any = 1 in 1/2222

* Calculate the signed SDO for this assignment.
egen 	te1 = mean(got) if any==1
egen 	te0 = mean(got) if any==0

collapse (mean) te1 te0
gen 	sdo = te1-te0
keep 	sdo

gen 	iteration = `i'
tempfile permute`i'
save "`permute`i''", replace

}

use "`permute1'", clear
forvalues i = 2/1000 {
    append using "`permute`i''"
}

tempfile final
save "`final'", replace

* Calculate the approximate upper-tail p-value.
* Put the observed assignment last among ties so every tie counts in the tail.
gsort -sdo -iteration
gen rank = _n
sum rank if iteration==1
gen pvalue = (`r(mean)'/1000)
list if iteration==1

