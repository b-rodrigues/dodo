* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code extracted from OpenIntroStat_oilabs-stata/04_probability/probability_stata.Rmd
use "kobe_streak.dta"

use "kobe_streak.dta", clear
qnorm length

clear

set obs 100

generate sample = rbinomial(1, 0.5)

clear
set obs 100
generate sample = rbinomial(1, 0.5)
table sample

generate sample2 = rbinomial(100, 0.2)

set seed 35797                  # make sure to change the seed

help rbinomial

use "kobe_basket.dta", clear
