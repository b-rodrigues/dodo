* Christopher F. Baum, An Introduction to Stata Programming, 2nd ed.
* Companion do-file chapter10.do: housing price regression.
use hprice2a, clear
regress price nox dist rooms stratio proptax
