* Stack the state results from synth_5.do and plot their RMSPE ratios
local statelist 1 2 4 5 6 8 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 44 45 46 47 48 49 50 51 53 54 55 56
tempname results
foreach i of local statelist {
    matrix `results' = nullmat(`results') \ (`i', state`i')
}
matrix colnames `results' = state rmspe_pre rmspe_post ratio
clear
svmat double `results', names(col)

gsort -ratio
generate rank = _n
generate double p = rank / _N
capture mkdir ../inference
export excel using ../inference/rmspe_bmprate.xls, firstrow(variables) replace

quietly summarize ratio if state == 48, meanonly
local texas_ratio = r(mean)
histogram ratio, bin(20) frequency fcolor(gs13) lcolor(black) ///
    xtitle("Post/pre RMSPE ratio") xline(`texas_ratio', lpattern(dash) lcolor(black))
list state ratio rank p if state == 48
