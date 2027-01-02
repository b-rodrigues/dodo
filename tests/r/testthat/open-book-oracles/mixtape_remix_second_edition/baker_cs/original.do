* load the baker dataset
use https://github.com/scunning1975/mixtape/raw/master/baker.dta, clear

* Install packages
net install csdid2, from("https://friosavila.github.io/stpackages")
ssc install csdid, replace
ssc install drdid, replace

csdid2 y, ivar(id) time(year) gvar(treat_date) notyet method(stdipw) long2 cluster(state)
estat attgt, wboot 	// list all group-time ATT(g,t) with wild bootstrap
estat simple, wboot  	// simple average over all ATT(g,t)
estat group, wboot 	// averaging the group-averaged ATT(g)
estat calendar, wboot 	// calendar time average, ATT(t), over all group-time ATT(g,t)
estat event, wboot 	// relative event time average, ATT(l), over all ATT(g,t)
estat plot 		// plot the last aggregation (e.g., event)
