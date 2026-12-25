*variable para conocer comportamito
tab clase2
*mostrar los datos de la tabla 
edit eda
*eliminar de la tabla la edad menor o igual 14 años
drop if eda<=14 
tab clase2 [iw=fac_tri]

*******Empieza un modelo logic ************
*generar variable informalidad*
gen informalidad= emp_ppal==1


*****
edit sex

recode sex (2=0) (1=1), gen(sexo)

tab sexo [iw=fac_tri]

destring informalidad sexo eda e_con niv_ins, replace 



gen edo_civil=.
replace edo_civil=1 if e_con==1 | e_con==5
replace edo_civil=0 if e_con==2 | e_con==3 | e_con==4 | e_con==6 | e_con==6 | e_con==6 | e_con==7 
label var edo_civil "estado civil"
label define edo_civil 1 "Casados o union libre" 0 "solteros o sin pareja"
label value edo_civil edo_civil
tab edo_civil [iw=fac_tri]

**modelo de logic**
logit informalidad eda sexo edo_civil niv_ins
*genera una variable, este comando no se puede generar sin haber echo el comando de regresion*
predict informalidad_prob 
*generar *
browse informalidad eda sexo edo_civil niv_ins	informalidad_prob

*marca una razon de porbabilidad en or radio si es mas de uno se usa esa parte y si es menor a uno se saca la inversa es decir 1- lo que salio en or radio*
logit informalidad eda sexo edo_civil niv_ins, or

*modelo de velas para inversiones en bolsa *
*tarea nomas de una cuartilla importancia en en estadistica el trabajo  en mi vida profesional**
