* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* load the baker dataset
use baker.dta, clear

* Install packages
* [reduced: net] net install csdid2, from("https://friosavila.github.io/stpackages")
* [reduced: ssc] ssc install csdid, replace
* [reduced: ssc] ssc install drdid, replace

csdid2 y, ivar(id) time(year) gvar(treat_date) notyet method(stdipw) long2 cluster(state)
estat attgt, wboot 	// list all group-time ATT(g,t) with wild bootstrap
estat simple, wboot  	// simple average over all ATT(g,t)
estat group, wboot 	// averaging the group-averaged ATT(g)
estat calendar, wboot 	// calendar time average, ATT(t), over all group-time ATT(g,t)
estat event, wboot 	// relative event time average, ATT(l), over all ATT(g,t)
estat plot 		// plot the last aggregation (e.g., event)
