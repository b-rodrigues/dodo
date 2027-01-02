* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Extracted from remlapmot/cibookex-r Stata companion, Program 16.3
use ./data/nhefs-highprice, clear

gen psi = 2.396
gen hspi = wt82_71-psi*qsmk

logit highprice hspi
