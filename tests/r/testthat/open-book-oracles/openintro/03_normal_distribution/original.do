* Stata code extracted from OpenIntroStat_oilabs-stata/03_normal_distribution/normal_distribution_stata.Rmd
histogram hgt

keep if sex == 1
histogram hgt, density
graph export hgt.png, replace

keep if sex == 1
histogram hgt, normal density

keep if sex == 1
qnorm hgt
graph export qqhgt.png, replace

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
histogram sbii, title("Histogram for female bii_di")
graph export more/histbii.png, replace

histogram selb, title("Histogram for female elb_di")
graph export more/histelb.png, replace

histogram sage, title("Histogram for female general age")
graph export more/histage.png, replace

histogram sche, title("Histogram for female che_de")
graph export more/histche.png, replace

qnorm sbii, ytitle("") title("Normal QQ plot B")
graph export more/qqb.png, replace

qnorm selb, ytitle("") title("Normal QQ plot C")
graph export more/qqc.png, replace

qnorm sage, ytitle("") title("Normal QQ plot D")
graph export more/qqd.png, replace

qnorm sche, ytitle("") title("Normal QQ plot A")
graph export more/qqa.png, replace

