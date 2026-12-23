use "data/raw/lakisha_aer.dta", clear
describe
assert race=="w" | race=="b"
generate black=0 if race=="w"
replace black=1 if race=="b"
tabulate black race
drop race
label variable black "African American name on resume"
label define race_lbl 0 "White" 1 "Black"
label values black race_lbl
assert sex=="f" | sex=="m"
generate female=0 if sex=="m"
replace female=1 if sex=="f"
tabulate female sex
drop sex
label variable female "Female name on resume"
label define sex_lbl 0 "Male" 1 "Female"
label values female sex_lbl
assert call==0 | call==1
label define call_lbl 0 "No callback" 1 "Callback"
label values call call_lbl
label variable call "Received a callback"
generate good_resume=1 if h==1
replace good_resume=0 if l==1
tabulate good_resume h
tabulate good_resume l
drop h l
label variable good_resume "Applicant had a high quality resume"
label define resume_lbl 0 "Low quality" 1 "High quality"
label values good_resume resume_lbl
assert city=="c" | city=="b"
generate boston=0 if city=="c"
replace boston=1 if city=="b"
tabulate boston city
drop city
label define city_lbl 0 "Chicago" 1 "Boston"
label values boston city_lbl
label variable boston "=1 if job opening was in Boston"
assert kind=="a" | kind=="s"
generate admin=0 if kind=="s"
replace admin=1 if kind=="a"
tabulate admin kind
drop kind
label define job_lbl 0 "Sales" 1 "Administrative"
label values admin job_lbl
label variable admin "The applicant applied to an administrative job"
foreach v of varlist black female call good_resume boston admin {
	assert `v'==1 | `v'==0
}
assert _N==4870
label variable yearsexp "Years of experience"
label variable honors "Honors"
label variable volunteer "Volunteer experience"
label variable military "Military experience"
label variable empholes "Employment gaps"
label variable workinschool "Worked while in school"
label variable email "Email address"
label variable computerskills "Computer skills"
label variable specialskills "Special skills"
dtable yearsexp honors volunteer military empholes workinschool email computerskills specialskills, by(black, test nototals) note("Means with standard deviations in parentheses. All characteristics except years of experience are 0/1 indicators, so their means are shares") title("Appendix Table A1: Resume characteristics by race of name") export("${out}/balance_table.docx", replace)
regress call black computerskills, vce(robust)
save "${out}/capstone_cleaned", replace