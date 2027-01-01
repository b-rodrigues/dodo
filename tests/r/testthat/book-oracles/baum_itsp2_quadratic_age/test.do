* Christopher F. Baum, An Introduction to Stata Programming, 2nd ed.
* Companion do-file chapter3.do: quadratic regression of weight on age.
use fem2, clear
regress weight c.age##c.age
