use "${out}/capstone_cleaned", clear
*for each category we want the percent callback for white and african-american names, the ratio between them, and the percent difference (and the p-value that this difference is by chance i.e. that the null hypothesis that the callback rates are equal across racial classifications). The categories are as follows: all applicants, boston, chicago, females, females in administrative jobs, females in sales jobs, and males.
local c1 "1"
local c2 "boston==0"
local c3 "boston==1"
local c4 "female==1"
local c5 "female==1 & admin==1"
local c6 "female==1 & admin==0"
local c7 "female==0"
local n1 "all"
local n2 "Chicago"
local n3 "Boston"
local n4 "Female"
local n5 "Female_admin"
local n6 "Female_sales"
local n7 "Male"
forvalues i = 1/7 {
	regress call black if `c`i'', vce(robust)
	display "`n`i''"  " White " %5.2f 100*_b[_cons] " Black " %5.2f 100*(_b[_cons] + _b[black])
	estimates store `n`i''
	}
forvalues i = 1/7 {
	prtest call if `c`i'', by(black)
	display "`n`i'' " %6.4f r(p)
}
etable, estimate(all Chicago Boston Female Female_admin Female_sales Male) column(estimates) title("Table 1") cstat(_r_b, nformat(%6.4f)) cstat(_r_se, nformat(%6.4f)) cstat(_r_p, nformat(%6.4f) sformat("[%s]"))  note("Coefficients are from a linear probability model of callback on African-American name indicator. Robust standard errors in parentheses, p-values in square brackets. The intercept is the white-name callback rate. The column headers are subsamples that the regression was run on. Female_admin means females applying to an administrative job and Female_sales means females applying to a sales job.") export("${out}/Table_1.docx", replace)

