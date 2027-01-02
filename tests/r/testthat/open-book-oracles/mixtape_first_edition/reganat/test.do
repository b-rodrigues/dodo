* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* -reganat- is a user-created package by @Filoso2013. 
* [reduced: ssc] ssc install reganat, replace
sysuse auto.dta, clear
regress price length
regress price length weight headroom mpg
reganat price length weight headroom mpg, dis(length) biline
