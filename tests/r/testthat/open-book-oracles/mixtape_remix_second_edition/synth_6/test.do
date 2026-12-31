* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor synth_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Estimation 1: Texas model of Black male prisoner counts
use texas.dta, clear
capture which synth
if _rc ssc install synth
capture mkdir ../data
capture mkdir ../data/synth
capture mkdir ../Figures

#delimit; 
* [reduced: synth] synth 	bmprison  
			bmprison(1990) bmprison(1992) bmprison(1991) bmprison(1988)
			alcohol(1990) aidscapita(1990) aidscapita(1991) 
			income ur poverty black(1990) black(1991) black(1992) 
			perc1519(1990)
			,		
		trunit(48) trperiod(1993) unitnames(state) 
		xperiod(1985(1)1992) mspeperiod(1985(1)1992) resultsperiod(1985(1)2000)
		keep(../data/synth/synth_bmprate.dta) replace fig;
		mat list e(V_matrix);
		#delimit cr
* [reduced: graph] 		graph save Graph ../Figures/synth_tx.gph, replace

* Inspect the donor weights.
matrix list e(W_weights)

* --- predecessor synth_2 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Plot the gap in predicted error
use ../data/synth/synth_bmprate.dta, clear
keep _Y_treated _Y_synthetic _time
drop if _time==.
rename _time year
rename _Y_treated  treat
rename _Y_synthetic counterfact
gen gap48=treat-counterfact
sort year
#delimit ; 
* [reduced: twoway] twoway (line gap48 year,lp(solid)lw(vthin)lcolor(black)), yline(0, lpattern(shortdash) lcolor(black)) 
	xline(1993, lpattern(shortdash) lcolor(black)) xtitle("",si(medsmall)) xlabel(#10) 
	ytitle("Gap in Black male prisoner counts", size(medsmall)) legend(off);
	#delimit cr
	save ../data/synth/synth_bmprate_48.dta, replace

* --- predecessor synth_3 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Inference 1 placebo test  
#delimit; 
set more off; 
use texas.dta, clear;
local statelist 1 2 4 5 6 8 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 44 45 46 47 48 49 50 51 53 54 55 56;
foreach i of local statelist {;
* [reduced: synth] synth 	bmprison  
		bmprison(1990) bmprison(1992) bmprison(1991) bmprison(1988) 
		alcohol(1990) aidscapita(1990) aidscapita(1991)  
		income ur poverty black(1990) black(1991) black(1992)  
		perc1519(1990) 
		,		 
			trunit(`i') trperiod(1993) unitnames(state)  
			xperiod(1985(1)1992) mspeperiod(1985(1)1992) resultsperiod(1985(1)2000)
			keep(../data/synth/synth_bmprate_`i'.dta) replace;
			matrix state`i' = e(RMSPE);
};

foreach i of local statelist {; 
matrix rownames state`i'=`i'; 
matlist state`i', names(rows); 
};
#delimit cr

* --- predecessor synth_4 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
local statelist 1 2 4 5 6 8 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 44 45 46 47 48 49 50 51 53 54 55 56
 foreach i of local statelist {
 	use ../data/synth/synth_bmprate_`i' ,clear
 	keep _Y_treated _Y_synthetic _time
 	drop if _time==.
	rename _time year
 	rename _Y_treated  treat`i'
 	rename _Y_synthetic counterfact`i'
 	gen gap`i'=treat`i'-counterfact`i'
 	sort year 
 	save ../data/synth/synth_gap_bmprate`i', replace
	}
use ../data/synth/synth_gap_bmprate48.dta, clear
save ../data/synth/placebo_bmprate48.dta, replace

foreach i of local statelist {
    if `i' != 48 {
        merge 1:1 year using ../data/synth/synth_gap_bmprate`i', ///
            assert(match) nogen
    }
}
save ../data/synth/placebo_bmprate.dta, replace

* --- predecessor synth_5 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Inference 2: Calculate the post/pre RMSPE ratio for each state
local statelist 1 2 4 5 6 8 9 10 11 12 13 15 16 17 18 19 20 21 22 23 24 25 26 27 28 29 30 31 32 33 34 35 36 37 38 39 40 41 42 44 45 46 47 48 49 50 51 53 54 55 56
foreach i of local statelist {
    use ../data/synth/synth_gap_bmprate`i', clear
    generate double gap_sq = gap`i'^2
    egen double pre_mspe = mean(cond(year <= 1992, gap_sq, .))
    egen double post_mspe = mean(cond(year > 1992, gap_sq, .))
    generate double rmspe_pre = sqrt(pre_mspe)
    generate double rmspe_post = sqrt(post_mspe)
    generate double ratio = rmspe_post / rmspe_pre
    mkmat rmspe_pre rmspe_post ratio if year == 1993, matrix(state`i')
}

* --- this case synth_6 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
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
* [reduced: histogram] histogram ratio, bin(20) frequency fcolor(gs13) lcolor(black) ///
    xtitle("Post/pre RMSPE ratio") xline(`texas_ratio', lpattern(dash) lcolor(black))
list state ratio rank p if state == 48
