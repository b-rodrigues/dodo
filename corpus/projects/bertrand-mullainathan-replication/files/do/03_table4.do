use "${out}/capstone_cleaned", clear
local c1 "black==0"
local c2 "black==1"
local n1 "White_names"
local n2 "African_American_names"
forvalues i = 1/2 {
	regress call good_resume if `c`i'', vce(robust)
	display "`n`i''"  " Low " %5.2f 100*_b[_cons] " High " %5.2f 100*(_b[_cons] + _b[good_resume])
	estimates store `n`i''
}
forvalues i= 1/2 {
	prtest call if `c`i'', by(good_resume)
	display "`n`i'' " %6.4f r(p)
}
etable, estimate(White_names African_American_names) column(estimates) title("Table 4") cstat(_r_b, nformat(%6.4f)) cstat(_r_se, nformat(%6.4f)) cstat(_r_p, nformat(%6.4f) sformat("[%s]"))  note("Coefficients are from a linear probability model of callback on resume quality. Robust standard errors in parentheses, p-values in square brackets. The intercept is the low-quality resume callback rate. Each column represents a different subsample the regression was performed on.")  export("${out}/Table_4.docx", replace) 