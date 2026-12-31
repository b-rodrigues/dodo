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

* --- predecessor lmb_6 ---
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
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
xi: reg score lagdemocrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55 , cluster(id)
xi: reg score democrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55 , cluster(id)
xi: reg democrat lagdemocrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55 , cluster(id)

* --- predecessor lmb_7 ---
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

* --- predecessor lmb_6 ---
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
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
xi: reg score lagdemocrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55 , cluster(id)
xi: reg score democrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55 , cluster(id)
xi: reg democrat lagdemocrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55 , cluster(id)

* --- this case lmb_7 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
* [reduced: ssc] ssc install cmogram
* [reduced: cmogram] cmogram score lagdemvoteshare, cut(0.5) scatter line(0.5) qfitci
* [reduced: cmogram] cmogram score lagdemvoteshare, cut(0.5) scatter line(0.5) lfit
* [reduced: cmogram] cmogram score lagdemvoteshare, cut(0.5) scatter line(0.5) lowess

* --- predecessor lmb_8 ---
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

* --- predecessor lmb_6 ---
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
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
xi: reg score lagdemocrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55 , cluster(id)
xi: reg score democrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55 , cluster(id)
xi: reg democrat lagdemocrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55 , cluster(id)

* --- predecessor lmb_7 ---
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

* --- predecessor lmb_6 ---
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
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
xi: reg score lagdemocrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55 , cluster(id)
xi: reg score democrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55 , cluster(id)
xi: reg democrat lagdemocrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55 , cluster(id)

* --- this case lmb_7 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
* [reduced: ssc] ssc install cmogram
* [reduced: cmogram] cmogram score lagdemvoteshare, cut(0.5) scatter line(0.5) qfitci
* [reduced: cmogram] cmogram score lagdemvoteshare, cut(0.5) scatter line(0.5) lfit
* [reduced: cmogram] cmogram score lagdemvoteshare, cut(0.5) scatter line(0.5) lowess

* --- this case lmb_8 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
capture drop sdem* x1 x0
* [reduced: lpoly] lpoly score demvoteshare if democrat == 0, nograph kernel(triangle) gen(x0 sdem0) bwidth(0.1)}
* [reduced: lpoly] lpoly score demvoteshare if democrat == 1, nograph kernel(triangle) gen(x1 sdem1)  bwidth(0.1)}
* [reduced: scatter] scatter sdem1 x1, color(red) msize(small) || scatter sdem0 x0, msize(small) color(red) xline(0.5,lstyle(dot)) legend(off) xtitle("Democratic vote share") ytitle("ADA score")


* --- this case lmb_9 ---
* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Stata code attributed to Marcelo Perraillon.
* [reduced: ssc] ssc install rdrobust, replace
* [reduced: rdrobust] rdrobust score demvoteshare, c(0.5)
