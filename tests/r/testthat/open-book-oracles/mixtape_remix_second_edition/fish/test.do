* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* fish.do. Estimate a simple 2SLS model using storms as an instrument for price

* ssc install ivreg2
* ssc install weakivtest
* ssc install twostepweakiv
* ssc install moremata

*-> Fulton Fish Market `Stormy' instrument
use "Fulton.dta", clear

label variable q "Log quantity of whiting sold in pounds"
label variable p "Log average daily price per pound"

reg q p i.Mon i.Tue i.Wed i.Thu, robust
ivregress 2sls q i.Mon i.Tue i.Wed i.Thu (p = Stormy), robust first
weakivtest
twostepweakiv 2sls q (p = Stormy ) i.Mon i.Tue i.Wed i.Thu, robust
  
