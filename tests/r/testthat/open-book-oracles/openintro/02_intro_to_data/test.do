* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code extracted from OpenIntroStat_oilabs-stata/02_intro_to_data/intro_to_data_stata.Rmd
use "nycflights.dta"

codebook month

* [reduced: histogram] histogram dep_delay
* [reduced: graph] graph export histdelay.png, replace

* [reduced: histogram] histogram dep_delay, bin(15)
* [reduced: graph] graph export histdelay15.png, replace

* [reduced: histogram] histogram dep_delay, bin(150)
* [reduced: graph] graph export histdelay150.png, replace

* [reduced: histogram] histogram dep_delay if dest == "LAX"
* [reduced: graph] graph export lax.png, replace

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
* [reduced: graph] graph bar, over(dep_type) over(origin)
* [reduced: graph] graph export depbar.png, replace

generate dep_type = 1 if dep_delay < 5
replace dep_type = 0 if dep_delay >= 5
* [reduced: scatter] scatter arr_delay dep_delay if carrier == "AA" | carrier == "DL" | carrier == "UA"
* [reduced: graph] graph export scatterdelay.png, replace

unlink("profile.do")
