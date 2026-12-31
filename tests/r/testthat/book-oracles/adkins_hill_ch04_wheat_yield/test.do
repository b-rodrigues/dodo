* Adkins and Hill, Using Stata for Principles of Econometrics, 3rd ed.
* Companion do-file chap04.do: wheat yield on time, then on a cubic time term.
version 10.0
use wa-wheat, clear
rename greenough yield
reg yield time
generate timecube = (time^3)/1000000
reg yield timecube
