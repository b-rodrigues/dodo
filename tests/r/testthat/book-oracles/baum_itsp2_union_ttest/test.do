* Christopher F. Baum, An Introduction to Stata Programming, 2nd ed.
* Companion do-file chapter5.do: two-sample t test of age by union status.
use uniont, clear
ttest age, by(union)
return list
