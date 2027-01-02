* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* weakiv.do.  

clear
capture log close

use card.dta, clear

ivregress 2sls lwage (educ=nearc4), first robust

weakivtest // Olea-Pflueger effective F statistic
twostepweakiv 2sls lwage (educ = nearc4), robust // Anderson-Rubin confidence intervals

