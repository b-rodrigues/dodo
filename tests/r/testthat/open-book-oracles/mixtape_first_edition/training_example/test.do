* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
use training_example.dta, clear
* [reduced: histogram] histogram age_treat, bin(10) frequency
* [reduced: histogram] histogram age_control, bin(10) frequency
su age_treat age_control
su earnings_treat earnings_control

* [reduced: histogram] histogram age_treat, bin(10) frequency
* [reduced: histogram] histogram age_matched, bin(10) frequency
su age_treat age_control
su earnings_matched earnings_matched
