pwd
cd "C:\Users\rato2\OneDrive\Documentos\Programación\STATA"

* ============================================================
* A5 — Limpieza y descriptivos de CASEN
* Autor: Renato Cortez Zapata Fecha: 14-11-26
* ============================================================
clear all
set more off
capture mkdir "output"
capture log close
log using "output/tarea_a5.log", replace text

import delimited "data/raw/casen_reducido.csv", clear varnames(1) encoding("utf-8")
describe
summarize

generate experiencia = max(edad - educ - 6, 0)
generate mujer = (genero == "F")
replace experiencia = 0 if experiencia < 0

label variable experiencia "Experiencia potencial (años)"
label variable mujer "Mujer (1 = sí)"

count if missing(ingreso)

summarize ingreso

*summarize ingreso no consiera los missing, pero count if ingreso > 500000 sí lo hace, ya que los missing se consideran mayores que cualquier número.

summarize educ
summarize edad
summarize ingreso
summarize experiencia
tabulate sector
summarize ingreso if edad > 35
correlate ingreso educ experiencia

summarize ingreso
scalar media_ingreso = r(mean)
display media_ingreso

log close

*Con summarize se muestra cada variable numérica con 60 observacones, excepto en ingreso donde hay 5 valores perdidos. Tabulate muestra la cantidad de veces que aparece cada sector. El summarize ingreso con condición de edad > 35 muestra una media menor a la de toda la muestra.



