* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
***************************************************************************
* name: giffen.do
* author: robert jensen and nolan miller (changes made by scott cunningham)
* description: replicating tables and regressions from their aer on giffen behavior
* last updated: december 22, 2022
***************************************************************************

/*.do file to replicate parts of table 3 from "Giffen Behavior and Subsistence Consumption," by Robert Jensen and Nolan Miller. See readme.pdf for data description.*/

clear
capture log close
use Giffen.dta, clear

* Jensen and Miller 2008, portions of Table 3, Hunan regression, rice.

* Column 1: Full sample
areg pct_ch_hh_rice pct_ch_sub_rice_arc pct_ch_hh_pay pct_ch_hh_nonwage pct_ch_hh_people if province=="Hunan" & person_id==min_p, absorb(county_time) cluster(hhid)

* Column 2: Calorie share less than or equal to 0.8		
areg pct_ch_hh_rice pct_ch_sub_rice_arc pct_ch_hh_pay pct_ch_hh_nonwage pct_ch_hh_people  if province=="Hunan"&person_id==min_p & hh_staple_calorie_share_1<=.8, absorb(county_time) cluster(hhid)

* Column 3: Calorie share more than 0.8		
areg pct_ch_hh_rice pct_ch_sub_rice_arc pct_ch_hh_pay pct_ch_hh_nonwage pct_ch_hh_people  if province=="Hunan"&person_id==min_p & hh_staple_calorie_share_1>.8, absorb(county_time) cluster(hhid)

* Column 4: Calorie share between 0.6 and 0.8		
areg pct_ch_hh_rice pct_ch_sub_rice_arc pct_ch_hh_pay pct_ch_hh_nonwage pct_ch_hh_people  if province=="Hunan"&person_id==min_p & hh_staple_calorie_share_1>=.6 & hh_staple_calorie_share_1<=.8, absorb(county_time) cluster(hhid)

capture log close
exit
