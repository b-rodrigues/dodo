* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- predecessor lmb_2 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- this case lmb_2 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
reg score lagdemocrat, cluster(id)
reg score democrat, cluster(id)
reg democrat lagdemocrat, cluster(id)

* --- predecessor lmb_3 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- predecessor lmb_2 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- this case lmb_2 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
reg score lagdemocrat, cluster(id)
reg score democrat, cluster(id)
reg democrat lagdemocrat, cluster(id)

* --- this case lmb_3 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
gen demvoteshare_c = demvoteshare - 0.5
reg score lagdemocrat demvoteshare_c, cluster(id)
reg score democrat demvoteshare_c, cluster(id)
reg democrat lagdemocrat demvoteshare_c, cluster(id)

* --- predecessor lmb_4 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- predecessor lmb_2 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- this case lmb_2 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
reg score lagdemocrat, cluster(id)
reg score democrat, cluster(id)
reg democrat lagdemocrat, cluster(id)

* --- predecessor lmb_3 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- predecessor lmb_2 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- this case lmb_2 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
reg score lagdemocrat, cluster(id)
reg score democrat, cluster(id)
reg democrat lagdemocrat, cluster(id)

* --- this case lmb_3 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
gen demvoteshare_c = demvoteshare - 0.5
reg score lagdemocrat demvoteshare_c, cluster(id)
reg score democrat demvoteshare_c, cluster(id)
reg democrat lagdemocrat demvoteshare_c, cluster(id)

* --- this case lmb_4 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
xi: reg score i.lagdemocrat*demvoteshare_c , cluster(id)
xi: reg score i.democrat*demvoteshare_c , cluster(id)
xi: reg democrat i.lagdemocrat*demvoteshare_c , cluster(id)

* --- predecessor lmb_5 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- predecessor lmb_2 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- this case lmb_2 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
reg score lagdemocrat, cluster(id)
reg score democrat, cluster(id)
reg democrat lagdemocrat, cluster(id)

* --- predecessor lmb_3 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- predecessor lmb_2 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- this case lmb_2 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
reg score lagdemocrat, cluster(id)
reg score democrat, cluster(id)
reg democrat lagdemocrat, cluster(id)

* --- this case lmb_3 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
gen demvoteshare_c = demvoteshare - 0.5
reg score lagdemocrat demvoteshare_c, cluster(id)
reg score democrat demvoteshare_c, cluster(id)
reg democrat lagdemocrat demvoteshare_c, cluster(id)

* --- predecessor lmb_4 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- predecessor lmb_2 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- this case lmb_2 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
reg score lagdemocrat, cluster(id)
reg score democrat, cluster(id)
reg democrat lagdemocrat, cluster(id)

* --- predecessor lmb_3 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- predecessor lmb_2 ---
* This test.do prepends earlier scripts in the same sequence because the original continues from them.
* --- predecessor lmb_1 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
use lmb-data.dta, clear

* Replicating Table 1 of Lee, Moretti and Butler (2004)
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)

* --- this case lmb_2 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
reg score lagdemocrat, cluster(id)
reg score democrat, cluster(id)
reg democrat lagdemocrat, cluster(id)

* --- this case lmb_3 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
gen demvoteshare_c = demvoteshare - 0.5
reg score lagdemocrat demvoteshare_c, cluster(id)
reg score democrat demvoteshare_c, cluster(id)
reg democrat lagdemocrat demvoteshare_c, cluster(id)

* --- this case lmb_4 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
xi: reg score i.lagdemocrat*demvoteshare_c , cluster(id)
xi: reg score i.democrat*demvoteshare_c , cluster(id)
xi: reg democrat i.lagdemocrat*demvoteshare_c , cluster(id)

* --- this case lmb_5 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
gen demvoteshare_sq = demvoteshare_c^2
xi: reg score lagdemocrat##c.(demvoteshare_c demvoteshare_sq), cluster(id)
xi: reg score democrat##c.(demvoteshare_c demvoteshare_sq), cluster(id)
xi: reg democrat lagdemocrat##c.(demvoteshare_c demvoteshare_sq), cluster(id)

* --- this case lmb_6 ---
* Alternative aligned to the R filter on demvoteshare.
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
xi: reg score lagdemocrat##c.(demvoteshare_c demvoteshare_sq) if demvoteshare>.45 & demvoteshare<.55 , cluster(id)
xi: reg score democrat##c.(demvoteshare_c demvoteshare_sq) if demvoteshare>.45 & demvoteshare<.55 , cluster(id)
xi: reg democrat lagdemocrat##c.(demvoteshare_c demvoteshare_sq) if demvoteshare>.45 & demvoteshare<.55 , cluster(id)
