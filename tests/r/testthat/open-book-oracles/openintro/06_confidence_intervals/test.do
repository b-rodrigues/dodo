* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code extracted from OpenIntroStat_oilabs-stata/06_confidence_intervals/confidence_intervals_stata.Rmd
use "ames.dta"

preserve
sample 60, count

display invnormal(0.975)

restore, preserve
summarize area

mean area

bootstrap mean=r(mean) sd=r(sd), saving("confint.dta", replace) size(60) reps(50): summarize area

use "confint.dta", clear
generate se = sd / sqrt(60)
generate lower = mean - 1.96 * se
generate upper = mean + 1.96 * se

generate capturemu = "no" 
replace capturemu = "yes" if lower < 1499.69 & upper > 1499.69

generate id = _n
serrbar mean se id, scale (1.96)
