* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* nearest neighbor match with two confounders

use "nnmatch_distance.dta", clear

* Estimate ATT using nearest neighbor match
teffects nnmatch (earnings age gpa) (treat), atet gen(osample) metric(euclidean) // ATT = 1607.50

gen matched_outcome = .

* Find the matched control unit using osample1
replace matched_outcome = earnings[osample1[_n]] if treat == 1

gen diff_in_means = earnings-matched_outcome

* Display results to verify
list unitid age gpa earnings diff_in_means treat osample1 matched_outcome  if treat == 1

sum diff_in_means // ATT = 1607.50

* Estimate ATT using nearest neighbor match with Mahalanobis distance
teffects nnmatch (earnings age gpa) (treat), atet metric(maha)
