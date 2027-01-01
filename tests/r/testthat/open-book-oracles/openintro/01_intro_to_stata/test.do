* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code extracted from OpenIntroStat_oilabs-stata/01_intro_to_stata/intro_to_stata.Rmd
use "arbuthnot.dta"

codebook

codebook girls

* [reduced: scatter] scatter girls year
* [reduced: graph] graph export "girls.png", replace

* [reduced: scatter] scatter girls year, mcolor("red")

display 5218 + 4683

generate total = boys + girls

* [reduced: scatter] scatter total year

display 5218 / 4683

generate ratio = boys / girls

display 5218 / (5218 + 4683)

generate boyratio = boys / total

generate moreboys = boys > girls

clear
use "present.dta"

unlink("profile.do")
