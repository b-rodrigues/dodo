* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Estimation 1: Texas model of black male prisoners (per capita) 
use texas.dta, clear
* [reduced: ssc] ssc install synth 
* [reduced: ssc] ssc install mat2txt
#delimit; 
* [reduced: synth] synth 	bmprison  
			bmprison(1990) bmprison(1992) bmprison(1991) bmprison(1988)
			alcohol(1990) aidscapita(1990) aidscapita(1991) 
			income ur poverty black(1990) black(1991) black(1992) 
			perc1519(1990)
			,		
		trunit(48) trperiod(1993) unitnames(state) 
		mspeperiod(1985(1)1993) resultsperiod(1985(1)2000)
		keep(../data/synth/synth_bmprate.dta) replace fig;
		mat list e(V_matrix);
		#delimit cr
* [reduced: graph] 		graph save Graph ../Figures/synth_tx.gph, replace}
