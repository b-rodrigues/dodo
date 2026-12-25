
pwd


cd "C:\Users\rato2\OneDrive\Documentos\Programación\semana12"

confirm file "data/raw/casen.dta"
confirm file "data/raw/casen_reducido.csv"

display "hola hola"
display 2+2
di 2+2

use "data/raw/casen.dta", clear
keep if edad>30                 //keep vs drop     
generate y = ingreso/1000

preserve
keep if sector == "Agricultura"
count
restore
count

*Estructura proyecto
* cd "ruta al proyecto"
* clear all
* set more off
*1. Cargar datos
* import delimited "data/raw/casen_reducido.csv", clear
*2. Limpiar y crear variables
*3. Analizar 

import delimited "data/raw/casen_reducido.csv", clear varnames(1) encoding("utf-8")
describe, short

list in 1/10

import delimited "data/raw/casen_ingresos.csv", clear varnames(1) encoding("utf-8")
describe ing*

destring ing_trabajo ing_subsidios ing_capital ing_total, replace ignore("NA")
summarize ing*

import delimited "data/raw/casen_sucio.csv", clear varnames(1) encoding("utf-8")

*capture noisily destring ingreso, generate(ingreso_num) ignore("$.") *No sirve

tabulate ingreso if strpos(ingreso, "$") == 0, missing

replace ingreso = subinstr(ingreso, "$", "", .)
replace ingreso = subinstr(ingreso, ".", "", .)
replace ingreso = "" if ingreso == "s/i"
destring ingreso, replace


























