* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Extracted from https://theeffectbook.net/ch-PartialIdentification.html
* --- Stata block 1 ---
* ssc install sensemakr
use ccdrug.dta, clear

* Any comparison/benchmark covariate needs to be pre-made
* into binary indicators
xi i.drgi_culpability, pre(cul_)
xi i.drgi_class, pre(cla_)
xi i.age, pre(age_)
xi i.offense, pre(off_)
xi i.prev_convictions, pre(pre_)

local allcovs "male age_* off_* first_offense pre_* cla_* cul_* drg_*"

* The Stata version won't do all sets of benchmarks on one graph
* So we run three times. Need a big graph range for AllCovariates
sensemakr custody `allcovs', treat(male) gbenchmark(`allcovs') ///
    gname(AllCovariates) kd(1) contourplot clim(0 1)
sensemakr custody `allcovs', treat(male) gbenchmark(cul_*) ///
    gname(DrugCulpability) kd(1) contourplot
sensemakr custody `allcovs', treat(male) gbenchmark(cla_*) ///
    gname(DrugClass) kd(1) contourplot

* Extreme-case plot
* this will also give us the robustness value in the RV_q table column
sensemakr custody `allcovs', treat(male) extremeplot

* --- Stata block 2 ---
* ssc install rbounds
* ssc install rmhbounds
* ssc install psmatch2
use ccdrug.dta, clear

* rmhbounds expects our matching to be done by psmatch2
* [reduced: psmatch2] psmatch2 male i.drgi_culpability i.drgi_class i.age i.offense ///
    i.prev_convictions first_offense, outcome(custody)
* Difference in the outcomes for rbounds later
g diff = custody-_custody if _treat==1 & _support==1

* psmatch2 produced the _weight matching variable indicating the number of times
* each observation was matched, which we need for rmhbounds, and 
* _treated, which we already have male for, but _treated is automatically used
rmhbounds custody, gamma(1(.1)2)

* Pretending we have a continuous outcome
* Note the outcome here is garbage; rbounds is very confused
* by a binary outcome. Just take this as example code.
rbounds diff, gamma(1(.1)2)
