* poster_jackknife.do -- the replication route in official Stata, timed on NHANES E1
* (section 1 of the poster). Linearized svy refuses teffects (r(322)), but
* svy jackknife accepts it when the expression list _b is given; it then refits
* teffects once per PSU (184 times here).
*
* Run from this folder (docs/poster/analysis); takes about 2-3 hours:
*     "C:\Program Files\Stata15\StataSE-64.exe" /e do poster_jackknife.do
* Inputs : <root>/cert/fixtures/N1_nhanes_E1.dta (see poster_analysis.do)
* Outputs: poster_jackknife.csv (key, value, note)

version 15
clear all
set more off
args root
if `"`root'"' == "" local root "../../.."

use "`root'/cert/fixtures/N1_nhanes_E1.dta", clear
svyset SDMVPSU [pweight=WTMEC_POOLED], strata(SDMVSTRA)
local W age i.sex i.race i.educ pir i.cycle i.smk i.married i.pa phq

timer clear
timer on 1
svy jackknife _b, subpop(inpop) nodots: ///
    teffects ipwra (Y `W', logit) (A `W')
timer off 1
quietly timer list 1

tempname P
tempfile out
postfile `P' str24 key double value str90 note using `out', replace
post `P' ("jk_ate")  (_b[ATE:r1vs0.A])  ("svy jackknife _b: teffects ipwra -- ATE")
post `P' ("jk_se")   (_se[ATE:r1vs0.A]) ("svy jackknife _b: teffects ipwra -- jackknife SE")
post `P' ("jk_df")   (e(df_r))          ("design df")
post `P' ("jk_reps") (e(N_reps))        ("replicates (teffects refits)")
post `P' ("jk_secs") (r(t1))            ("run time, seconds (this machine)")
postclose `P'
use `out', clear
format value %20.12g
list, noobs sep(0) abbrev(24)
export delimited using "poster_jackknife.csv", replace
di as res "POSTER JACKKNIFE DONE"
