*********************************************************
*Prova Parziale 2026 - Dataset brca
*Studio di Coorte. Modello di Cox
*2982 donne con tumore della mammella
*Kaplan-Meier, log-rank, modello di Cox
*********************************************************

cd "/Users/leonardomichi/Desktop/epidemiologia/Sera"

use "Datasets 2026-2027/brca.dta", clear

log using "brca_Cox.log", replace

describe
codebook, compact

*********************************************************
*1. Descrizione delle variabili all'arruolamento
*********************************************************
*Variabili qualitative
tab meno, mi
tab size, mi
tab grade, mi
tab hormon, mi
tab chemo, mi

*Variabili quantitative
summarize year, detail
summarize age, detail
summarize nodes, detail
summarize pr, detail
summarize er, detail

* Some data managment: transform continuos variables into categorical
*Eta' alla diagnosi: classi decennali vicine ai quartili (45, 54, 65)
egen agecat=cut(age), at(0,45,55,65,100) icodes
label define lab1 0 "<45" 1 "45-54" 2 "55-64" 3 "65+"
label values agecat lab1
tab agecat, mi

*Linfonodi positivi: classi cliniche 0, 1-3, 4-9, 10+
egen nodescat=cut(nodes), at(0,1,4,10,100) icodes
label define lab2 0 "0" 1 "1-3" 2 "4-9" 3 "10+"
label values nodescat lab2
tab nodescat, mi

*Recettori del progesterone: quartili (4, 41, 198)
egen prcat=cut(pr), at(0,4,41,198,10000) icodes
label define lab3 0 "0-3" 1 "4-40" 2 "41-197" 3 "198+"
label values prcat lab3
tab prcat, mi

*Recettori degli estrogeni: quartili (11, 61, 203)
egen ercat=cut(er), at(0,11,61,203,10000) icodes
label define lab4 0 "0-10" 1 "11-60" 2 "61-202" 3 "203+"
label values ercat lab4
tab ercat, mi

*Anno di diagnosi: quartili (1986, 1988, 1990)
egen yearcat=cut(year), at(1978,1986,1988,1990,1994) icodes
label define lab5 0 "1978-85" 1 "1986-87" 2 "1988-89" 3 "1990-93"
label values yearcat lab5
tab yearcat, mi

*Esito: xst e' codificata 1=Alive 2=Dead, serve una variabile 0/1
gen dead=xst-1
label define lab6 0 "Alive" 1 "Dead"
label values dead lab6
tab xst dead, mi

*********************************************************
*2. Definizione dello studio di sopravvivenza
*********************************************************
*Summary of data.
*Calculate the percentage of deaths as well as the average follow up time.
tab dead
summ tox, detail

*Define the st structure, time axis follow-up (anni dalla diagnosi)
stset tox, fail(dead)
stdes
*Note this is equivalent to
stset tox, fail(xst==2)
stdes
*Attenzione: stset tox, fail(xst) conterebbe 2982 decessi (xst vale 1 o 2)

*Tasso di mortalita' per 100 anni-persona
strate, per(100)

*Sopravvivenza K-M
sts list, at(1 3 5 10 15)
sts graph, ci
graph export "brca_km_totale.png", replace
stsum

*Cumulative incidence K-M (1-S): esito morte per tutte le cause, nessun rischio competitivo
sts list, failure at(1 3 5 10 15)
sts graph, ci failure

*********************************************************
*3. Fattori prognostici. Analisi univariata
*********************************************************
*Eta'
strate agecat, per(100)
sts list, by(agecat) at(5 10)
sts graph, by(agecat) ci
sts test agecat
stcox i.agecat

*Stato menopausale
strate meno, per(100)
sts list, by(meno) at(5 10)
sts graph, by(meno) ci
sts test meno
stcox i.meno

*Dimensione del tumore
strate size, per(100)
sts list, by(size) at(5 10)
sts graph, by(size) ci
graph export "brca_km_size.png", replace
sts test size
*Log-rank per il trend (classi ordinate)
sts test size, trend
stcox i.size

*Grado
strate grade, per(100)
sts list, by(grade) at(5 10)
sts graph, by(grade) ci
sts test grade
stcox i.grade

*Linfonodi positivi
strate nodescat, per(100)
sts list, by(nodescat) at(5 10)
sts graph, by(nodescat) ci
graph export "brca_km_nodes.png", replace
sts test nodescat
sts test nodescat, trend
stcox i.nodescat

*Recettori del progesterone
strate prcat, per(100)
sts list, by(prcat) at(5 10)
sts graph, by(prcat) ci
sts test prcat
sts test prcat, trend
stcox i.prcat

*Recettori degli estrogeni
strate ercat, per(100)
sts list, by(ercat) at(5 10)
sts graph, by(ercat) ci
sts test ercat
stcox i.ercat

*Terapia ormonale
strate hormon, per(100)
sts list, by(hormon) at(5 10)
sts graph, by(hormon) ci
sts test hormon
stcox i.hormon

*Chemioterapia
strate chemo, per(100)
sts list, by(chemo) at(5 10)
sts graph, by(chemo) ci
sts test chemo
stcox i.chemo

*Anno di diagnosi
strate yearcat, per(100)
sts list, by(yearcat) at(5 10)
sts graph, by(yearcat) ci
sts test yearcat
stcox i.yearcat

*********************************************************
*4. Fattori prognostici. Analisi multivariabile
*********************************************************
*Possibili confondenti dell'effetto dei trattamenti
*(i trattamenti sono dati alle donne a prognosi peggiore)
*Confondente: associato all'esposizione (tab, chi) e all'esito (sts test),
*non intermedio fra trattamento ed esito (misurato alla diagnosi)
*Terapia ormonale
tab nodescat hormon, chi row
tab agecat hormon, chi row
tab meno hormon, chi row
tab size hormon, chi row
tab grade hormon, chi row
tab prcat hormon, chi row
tab ercat hormon, chi row
tab yearcat hormon, chi row

*Chemioterapia
tab nodescat chemo, chi row
tab agecat chemo, chi row
tab meno chemo, chi row
tab size chemo, chi row
tab grade chemo, chi row
tab prcat chemo, chi row
tab ercat chemo, chi row
tab yearcat chemo, chi row

*Confondente: fattore di rischio per l'esito anche fra le non esposte
sts test nodescat if hormon==1
sts test agecat if hormon==1
sts test nodescat if chemo==1
sts test agecat if chemo==1

*Eta' e menopausa
tab agecat meno, chi row

*Dimensione e linfonodi
tab size nodescat, chi row

*Kaplan-Meier entro classi di linfonodi (nessuna donna con 0 linfonodi e' trattata)
*Terapia ormonale
sts list if nodescat>0, by(nodescat hormon) at(5 10)
sts graph if nodescat==1, by(hormon) ci
sts graph if nodescat==2, by(hormon) ci
sts graph if nodescat==3, by(hormon) ci
sts test hormon, strata(nodescat)
sts test hormon, strata(nodescat agecat)

*Chemioterapia
sts list if nodescat>0, by(nodescat chemo) at(5 10)
sts graph if nodescat==1, by(chemo) ci
sts graph if nodescat==2, by(chemo) ci
sts graph if nodescat==3, by(chemo) ci
sts test chemo, strata(nodescat)
sts test chemo, strata(nodescat agecat)

*Rate Ratios di Mantel-Haenszel (RR-MH): grezzo e aggiustato per stratificazione
*Terapia ormonale
stmh hormon, compare(2,1)
stmh hormon nodescat, compare(2,1)
stmh hormon nodescat agecat, compare(2,1)
*Chemioterapia
stmh chemo, compare(2,1)
stmh chemo nodescat, compare(2,1)
stmh chemo nodescat agecat, compare(2,1)

*HR dei trattamenti entro classi di linfonodi
stcox i.hormon if nodescat==1
stcox i.hormon if nodescat==2
stcox i.hormon if nodescat==3
stcox i.chemo if nodescat==1
stcox i.chemo if nodescat==2
stcox i.chemo if nodescat==3

* Cox model
*Terapia ormonale: grezzo e aggiustato
stcox i.hormon
stcox i.hormon i.agecat
stcox i.hormon i.nodescat
stcox i.hormon i.agecat i.nodescat

*Chemioterapia: grezzo e aggiustato
stcox i.chemo
stcox i.chemo i.agecat
stcox i.chemo i.nodescat
stcox i.chemo i.agecat i.nodescat

*Stato menopausale: grezzo e aggiustato per eta'
stcox i.meno
stcox i.meno i.agecat

*Modello con tutti i fattori prognostici
stcox i.agecat i.meno i.size i.grade i.nodescat i.prcat i.ercat i.hormon i.chemo
estimates store A

*Likelihood ratio test: recettori degli estrogeni
stcox i.agecat i.meno i.size i.grade i.nodescat i.prcat i.hormon i.chemo
estimates store B
lrtest A B, stats

*Modello finale (B) e likelihood ratio test di ciascun fattore
*Eta'
stcox i.meno i.size i.grade i.nodescat i.prcat i.hormon i.chemo
estimates store C1
lrtest B C1
*Stato menopausale
stcox i.agecat i.size i.grade i.nodescat i.prcat i.hormon i.chemo
estimates store C2
lrtest B C2
*Dimensione
stcox i.agecat i.meno i.grade i.nodescat i.prcat i.hormon i.chemo
estimates store C3
lrtest B C3
*Grado
stcox i.agecat i.meno i.size i.nodescat i.prcat i.hormon i.chemo
estimates store C4
lrtest B C4
*Linfonodi
stcox i.agecat i.meno i.size i.grade i.prcat i.hormon i.chemo
estimates store C5
lrtest B C5
*Recettori del progesterone
stcox i.agecat i.meno i.size i.grade i.nodescat i.hormon i.chemo
estimates store C6
lrtest B C6
*Terapia ormonale
stcox i.agecat i.meno i.size i.grade i.nodescat i.prcat i.chemo
estimates store C7
lrtest B C7
*Chemioterapia
stcox i.agecat i.meno i.size i.grade i.nodescat i.prcat i.hormon
estimates store C8
lrtest B C8

*Modello finale
stcox i.agecat i.meno i.size i.grade i.nodescat i.prcat i.hormon i.chemo

*Anno di diagnosi aggiunto al modello finale
stcox i.agecat i.meno i.size i.grade i.nodescat i.prcat i.hormon i.chemo i.yearcat
estimates store D
lrtest D B

*Test interazione moltiplicativa: terapia ormonale e linfonodi
*(nessuna donna con 0 linfonodi e' trattata: Stata omette _IhorXnod_2_3,
*quindi _Ihormon_2 e' l'HR della terapia nelle donne con 10+ linfonodi)
xi: stcox i.hormon*i.nodescat i.agecat i.meno i.size i.grade i.prcat i.chemo
*HR della terapia ormonale con 1-3 e 4-9 linfonodi: exp(b_hormon + b_interazione)
lincom _Ihormon_2 + _IhorXnod_2_1, hr
lincom _Ihormon_2 + _IhorXnod_2_2, hr
estimates store E
lrtest E B, stats

*Test interazione moltiplicativa: chemioterapia e linfonodi
xi: stcox i.chemo*i.nodescat i.agecat i.meno i.size i.grade i.prcat i.hormon
estimates store F
lrtest F B, stats

*Modello con le covariate in continuo
stcox age i.meno i.size i.grade nodes prtr i.hormon i.chemo
*I linfonodi lineari non colgono il salto fra 0 e 1+: aggiungo l'indicatore
gen npos=nodes>0
stcox age i.meno i.size i.grade nodes npos prtr i.hormon i.chemo

*********************************************************
*Verifica della proporzionalita' degli hazard
*********************************************************
stcox i.agecat i.meno i.size i.grade i.nodescat i.prcat i.hormon i.chemo
estat phtest, detail
stphplot, by(nodescat)
graph export "brca_phplot_nodes.png", replace
stphplot, by(prcat)
graph export "brca_phplot_pr.png", replace

*HR nei primi 5 anni e dopo i 5 anni dalla diagnosi
*(stsplit richiede l'identificativo del soggetto)
stset tox, fail(dead) id(pid)
stsplit periodo, at(5)
stcox i.agecat i.meno i.size i.grade i.nodescat i.prcat i.hormon i.chemo if periodo==0
stcox i.agecat i.meno i.size i.grade i.nodescat i.prcat i.hormon i.chemo if periodo==5

clear
log close
*FINE
