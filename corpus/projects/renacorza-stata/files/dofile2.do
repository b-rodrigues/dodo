pwd

cd "C:\Users\rato2\OneDrive\Documentos\Programación\STATA"

confirm file "data/raw/casen.dta"
confirm file "data/raw/casen_reducido.csv"

use "data/raw/casen.dta", clear

import delimited "data/raw/casen_reducido.csv", clear varnames(1) encoding("utf-8")

import delimited "data/raw/casen_ingresos.csv", clear varnames(1) encoding("utf-8")

import delimited "data/raw/casen_sucio.csv", clear varnames(1) encoding("utf-8")

---------------------------------------------------------------------------

count if ingreso > 500000
count if ingreso > 500000 & !missing(ingreso)

use "data/raw/casen.dta", clear

rename educ anios_educ
describe, short
rename anios_educ educ


rename *, lower

---------------------------------------------------------------------------

gen ingreso_miles = ingreso / 1000
gen experiencia = edad - educ - 6
replace experiencia = 0 if experiencia < 0

gen pobre_mal = (ingreso < 216000)
gen pobre     = (ingreso < 216000) if !missing(ingreso)

drop pobre_mal

gen mujer = (genero == "F")
tabulate mujer

bysort sector: egen ing_medio_sector = mean(ingreso)

---------------------------------------------------------------------------

import delimited "data/raw/casen_sucio.csv", clear varnames(1) encoding("utf-8")
list sector_region 1/3

split sector_region, parse("_") gen(parte)
rename (parte1 parte2) (sector region)

gen pos = strpos(sector_region, "_")
gen sector2 = substr(sector_region, 1, pos-1)
assert sector == sector2

gen etiqueta = sector + " (" + region + ")"

gen region_ascii = subinstr(region, "í", "i", .)

tostring educ, gen(educ_txt)

display "[" strtrim("   Maule   ") "]"

---------------------------------------------------------------------------
use "data/raw/casen.dta", clear


label variable ingreso "Ingreso mensual ($)"
label variable experiencia "Experiencia potencial (años)"

label define sino 0 "No pobre" 1 "Pobre"
label values pobre sino

tabulate pobre

encode sector, gen (sector_n)
decode sector_n, gen (sector_txt)
assert sector_txt == sector

recode educ (1/8 = 1 "Básica") (9/12 = 2 "Media") (13/max = 3 "Superior"), gen (nivel_educ)

---------------------------------------------------------------------------

regress ingreso educ
regress ingreso educ if sector != "Agricultura"

regress ingreso educ i.sector_n








