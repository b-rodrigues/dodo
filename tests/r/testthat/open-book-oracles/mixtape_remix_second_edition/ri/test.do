* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
use ri.dta, clear

tempfile ri
gen id = _n
save "`ri'", replace

* Create combinations
* ssc install percom
combin id, k(4)
gen permutation = _n
tempfile combo
save "`combo'", replace

forvalue i =1/4 {
	ren id_`i' treated`i'
}


destring treated*, replace
cross using `ri'
sort permutation name
replace d = 1 if id == treated1 | id == treated2 | id == treated3 | id == treated4
replace d = 0 if ~(id == treated1 | id == treated2 | id == treated3 | id == treated4)

* Calculate the absolute treated-control difference for each assignment.
egen 	te1 = mean(y) if d==1, by(permutation)
egen 	te0 = mean(y) if d==0, by(permutation)

collapse (mean) te1 te0, by(permutation)
gen statistic = abs(te1-te0)

* The observed assignment treats the first four rows (permutation 1).
quietly summarize statistic if permutation == 1, meanonly
scalar observed = r(mean)
generate at_least_as_extreme = statistic >= observed
quietly summarize at_least_as_extreme, meanonly
display "Observed statistic: " observed
display "Exact two-sided p-value: " %6.4f r(mean)
