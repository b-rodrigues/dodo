* Stata code extracted from OpenIntroStat_oilabs-stata/02_intro_to_data/intro_to_data_stata.Rmd
use "nycflights.dta"

codebook month

histogram dep_delay
graph export histdelay.png, replace

histogram dep_delay, bin(15)
graph export histdelay15.png, replace

histogram dep_delay, bin(150)
graph export histdelay150.png, replace

histogram dep_delay if dest == "LAX"
graph export lax.png, replace

summarize dep_delay

summarize dep_delay, detail

summarize dep_delay if dest == "LAX"
summarize dep_delay if dest == "LAX", detail

summarize dep_delay if dest == "SFO" & month == 2

bysort origin: summarize dep_delay if dest == "SFO" & month == 2

bysort month: summarize dep_delay

generate dep_type = 1 if dep_delay < 5
replace dep_type = 0 if dep_delay >= 5

bysort origin: summarize dep_type

generate dep_type = 1 if dep_delay < 5
replace dep_type = 0 if dep_delay >= 5
graph bar, over(dep_type) over(origin)
graph export depbar.png, replace

generate dep_type = 1 if dep_delay < 5
replace dep_type = 0 if dep_delay >= 5
scatter arr_delay dep_delay if carrier == "AA" | carrier == "DL" | carrier == "UA"
graph export scatterdelay.png, replace

unlink("profile.do")
