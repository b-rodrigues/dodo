*clase de mis amores unitec 
describe 

*describe la base de datos
 describe

Contains data from C:\Program Files\Stata17\ado\base/l/lifeexp.dta
 Observations:            68                  Life expectancy, 1998
    Variables:             6                  26 Mar 2020 09:40
                                              (_dta has notes)
--------------------------------------------------------------------------------------------------------
Variable      Storage   Display    Value
    name         type    format    label      Variable label
--------------------------------------------------------------------------------------------------------
region          byte    %16.0g     region     Region
country         str28   %28s                  Country
popgrowth       float   %9.0g               * Avg. annual % growth
lexp            byte    %9.0g               * Life expectancy at birth
gnppc           float   %9.0g               * GNP per capita
safewater       byte    %9.0g               * Safe water
                                            * indicated variables have notes
--------------------------------------------------------------------------------------------------------
Sorted by: 

. edit

. sum lexp safewater

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
        lexp |         68    72.27941    4.715315         54         79
   safewater |         40        76.1    17.89112         28        100

. sum lexp safewater gnppc

    Variable |        Obs        Mean    Std. dev.       Min        Max
-------------+---------------------------------------------------------
        lexp |         68    72.27941    4.715315         54         79
   safewater |         40        76.1    17.89112         28        100
       gnppc |         63    8674.857    10634.68        370      39980
*renombra las variables
. rename lexp esperanzaVida

. rename gnppc ingreso
*genera grafica de scatter
. graph twoway scatter  esperanzaVida ingreso
*crea una nueva variables
.  gen logingreso=log(ingreso)
*Genera grafica de scatter con la tendencia de log 
. graph twoway ( scatter  esperanzaVida logingreso) (lfit esperanzaVida logingreso)
*grafica de Regresion 
regress esperanzaVida logingreso

