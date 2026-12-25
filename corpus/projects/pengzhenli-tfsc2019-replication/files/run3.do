clear all
set more off
* run from the repository root (see README)
log using output/table3_results.log, replace text
do table3.do
log close
