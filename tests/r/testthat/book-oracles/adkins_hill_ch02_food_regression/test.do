* Adkins and Hill, Using Stata for Principles of Econometrics, 3rd ed.
* Companion do-file chap02.do: least squares regression of food expenditure on income.
* Graphs, browse, edit, and the extra prediction observation are omitted.
version 10.0
use food, clear
summarize food_exp income
regress food_exp income
