* Adkins and Hill, Using Stata for Principles of Econometrics, 3rd ed.
* Companion do-file chap04.do: log-linear wage equation.
version 10.0
use cps_small, clear
gen lwage = log(wage)
reg lwage educ
