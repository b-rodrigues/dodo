clear
cd "K:/capstone/"
capture log close
global out "C:/Users/`c(username)'/Documents/stata_out"
*I'm choosing to use a global macro here so that I can define it once in the master do-file and it wil pass through to all of the do-files
capture mkdir "${out}"
log using "${out}/capstone.log", replace
do "do/01_clean.do"
do "do/02_table1.do"
do "do/03_table4.do"
log close
