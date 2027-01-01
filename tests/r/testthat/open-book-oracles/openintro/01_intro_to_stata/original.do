* Stata code extracted from OpenIntroStat_oilabs-stata/01_intro_to_stata/intro_to_stata.Rmd
use "arbuthnot.dta"

codebook

codebook girls

scatter girls year
graph export "girls.png", replace

scatter girls year, mcolor("red")

display 5218 + 4683

generate total = boys + girls

scatter total year

display 5218 / 4683

generate ratio = boys / girls

display 5218 / (5218 + 4683)

generate boyratio = boys / total

generate moreboys = boys > girls

clear
use "present.dta"

unlink("profile.do")
