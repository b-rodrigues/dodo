* Reduced runnable copy for Dodo. Original script is original.do.
* Remote data URLs were rewritten to local files.
* Graph commands and community commands Dodo may not have are commented out.
* Extracted from https://theeffectbook.net/ch-FixedEffects.html
* --- Stata block 1 ---
use gapminder.dta, clear

* Get log GDP per capita since GDP per capita is very skewed
g logGDPpercap = log(gdppercap)

* Get mean life expectancy and log GDP per capita by country
by country, sort: egen lifeexp_mean = mean(lifeexp)
by country, sort: egen logGDPpercap_mean = mean(logGDPpercap)

* Subtract out that mean to get within variation
g lifeexp_within = lifeexp-lifeexp_mean
g logGDPpercap_within = logGDPpercap-logGDPpercap_mean

* Analyze the within variation
regress lifeexp_within logGDPpercap_within

* --- Stata block 2 ---
use gapminder.dta, clear
g logGDPpercap = log(gdppercap)

* Stata requires variables to be numbers before
* automatically making binary variables. So we encode.
encode country, g(country_number)
regress lifeexp logGDPpercap i.country_number

* --- Stata block 3 ---
use gapminder.dta, clear
g logGDPpercap = log(gdppercap)

* We will use reghdfe which must be installed with
* ssc install reghdfe
* [reduced: reghdfe] reghdfe lifeexp logGDPpercap, a(country year)

* --- Stata block 4 ---
use gapminder.dta, clear
g logGDPpercap = log(gdppercap)

* We will use reghdfe which must be installed with ssc install reghdfe
* [reduced: reghdfe] reghdfe lifeexp logGDPpercap, a(country) vce(cluster country)
