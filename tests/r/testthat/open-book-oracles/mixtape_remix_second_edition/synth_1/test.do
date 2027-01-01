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
