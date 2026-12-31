* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code extracted from OpenIntroStat_oilabs-stata/07_inf_for_numerical_data/inf_for_numerical_data_stata.Rmd
use "nc.dta"

summarize gained

bysort weight: summarize weight

ttest weight, by(habit)

generate nonsmoker = 1 if habit == 1
replace nonsmoker = 0 if habit == 2
ttest weight, by(nonsmoker)
