* Stata code extracted from OpenIntroStat_oilabs-stata/10_multiple_regression/multiple_regression_stata.Rmd
use "evals.dta"

twoway scatter score bty_avg

twoway scatter score bty_avg, jitter(5)

twoway scatter score bty_avg || lfit score bty_avg

twoway scatter bty_avg bty_f1lower
cor bty_avg bty_f1lower

graph matrix bty_f1lower bty_f1upper bty_f2upper bty_m1lower bty_m1upper bty_m2upper bty_avg

regress score bty_avg i.gender

regress score bty_avg ib2.gender

regress score rank ethnicity gender language age cls_perc_eval cls_students  cls_level cls_profs cls_credits bty_avg pic_outfit pic_color
