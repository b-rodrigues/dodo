* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Name: texas_allsynth.do

* net from https://justinwiltshire.com/s
* net install allsynth, replace
* ssc install distinct
* ssc install elasticregress

* Load Smoking data -- Worse fit
use synth_smoking.dta, clear

tsset state year

* Define a temporary file to hold the keep results
tempfile allsynth_smoking

* Run allsynth with ridge bias correction, saving to a temporary file
* [reduced: allsynth] allsynth cigsale ///
    cigsale(1988) cigsale(1987) cigsale(1986) cigsale(1985) cigsale(1984) ///
    cigsale(1983) cigsale(1982) cigsale(1981) cigsale(1980) ///
    cigsale(1979) cigsale(1978) cigsale(1977) cigsale(1976) ///
    cigsale(1975) cigsale(1974) cigsale(1973) cigsale(1972) ///
    cigsale(1971) cigsale(1970), ///
    trunit(3) trperiod(1989) ///
    bcorrect(merge ridge figure) ///
    keep(`allsynth_smoking', replace)

* Plot the two gap series and mark 1988, the last pretreatment year.
use `allsynth_smoking', clear
* [reduced: twoway] twoway (line gap _time, sort lcolor(navy) lwidth(medthick)) ///
       (line gap_bc _time, sort lcolor(maroon) lpattern(dash) lwidth(medthick)), ///
    xline(1988, lpattern(shortdash) lcolor(gs8)) yline(0, lcolor(gs10)) ///
    xlabel(1970(5)2000) xtitle("Year") ytitle("Gap in cigarette packs per capita") ///
    legend(order(1 "Classic" 2 "Ridge bias-corrected")) name(smoking_gaps, replace)

	
* Load Texas data -- perfect fit
use texas.dta, clear

* Declare dataset as a panel
tsset statefip year

* allsynth drops lagged predictors containing zeros. Add one to all
* counts so the lags are retained. This leaves the plotted gaps unchanged.
generate double bm_shift = bmprison + 1

* Define a temporary file to hold the keep results
tempfile allsynth_bmprate

* Run allsynth with ridge bias correction, saving to a temporary file
* [reduced: allsynth] allsynth bm_shift ///
    bm_shift(1992) bm_shift(1991) bm_shift(1990) bm_shift(1989) ///
    bm_shift(1988) bm_shift(1987) bm_shift(1986) bm_shift(1985), ///
    trunit(48) trperiod(1993) ///
    bcorrect(merge ridge figure) ///
    gapfigure(classic bcorrect lineback) ///
    keep(`allsynth_bmprate', replace)
