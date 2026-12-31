* Christopher F. Baum, An Introduction to Stata Programming, 2nd ed.
* Companion do-file chapter12.do: Grunfeld fixed-effects regression.
use grunfeld, clear
xtset company year
xtreg invest mvalue kstock, fe
