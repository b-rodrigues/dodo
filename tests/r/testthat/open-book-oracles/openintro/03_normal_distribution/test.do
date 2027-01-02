* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Added local data load because the lab text says to open bdims.dta, and the extracted chunks start after that step.
use "bdims.dta", clear
* Stata code extracted from OpenIntroStat_oilabs-stata/03_normal_distribution/normal_distribution_stata.Rmd
* [reduced: histogram] histogram hgt

keep if sex == 1
* [reduced: histogram] histogram hgt, density
* [reduced: graph] graph export hgt.png, replace

keep if sex == 1
* [reduced: histogram] histogram hgt, normal density

keep if sex == 1
qnorm hgt
* [reduced: graph] graph export qqhgt.png, replace

keep if sex == 1
summarize hgt

generate simnorm = rnormal(164.9, 6.5)

display (182 - 164.9) / 6.5

display normal(2.63)


display 1 - normal(2.63)

keep if sex == 1
count if hgt > 182

summarize bii_di
generate sbii = (bii_di - 27.58154) / 2.307476 
summarize elb_di
generate selb = (elb_di - 12.36692) / .8363728
summarize age
generate sage = (age -  28.76923) / 8.85319 
summarize che_de
generate sche = (che_de -  17.72462) / 1.832064 
* [reduced: histogram] histogram sbii, title("Histogram for female bii_di")
* [reduced: graph] graph export more/histbii.png, replace

* [reduced: histogram] histogram selb, title("Histogram for female elb_di")
* [reduced: graph] graph export more/histelb.png, replace

* [reduced: histogram] histogram sage, title("Histogram for female general age")
* [reduced: graph] graph export more/histage.png, replace

* [reduced: histogram] histogram sche, title("Histogram for female che_de")
* [reduced: graph] graph export more/histche.png, replace

qnorm sbii, ytitle("") title("Normal QQ plot B")
* [reduced: graph] graph export more/qqb.png, replace

qnorm selb, ytitle("") title("Normal QQ plot C")
* [reduced: graph] graph export more/qqc.png, replace

qnorm sage, ytitle("") title("Normal QQ plot D")
* [reduced: graph] graph export more/qqd.png, replace

qnorm sche, ytitle("") title("Normal QQ plot A")
* [reduced: graph] graph export more/qqa.png, replace

