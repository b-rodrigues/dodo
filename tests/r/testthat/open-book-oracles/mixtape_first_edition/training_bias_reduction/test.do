* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
use training_bias_reduction.dta, clear
reg Y X
gen muhat = _b[_cons] + _b[X]*X
list
