---
title: "Dataset brca: studio di coorte e modello di Cox"
subtitle: "Prova parziale 2026 · Relazione con lo script Stata"
author: "Leonardo Michi"
date: "4 dicembre 2026"
lang: it
documentclass: article
fontsize: 11pt
geometry: "a4paper, margin=2.3cm"
mainfont: "TeX Gyre Pagella"
sansfont: "TeX Gyre Heros"
monofont: "DejaVu Sans Mono"
monofontoptions: "Scale=0.8"
linestretch: 1.1
toc: true
toc-depth: 2
colorlinks: true
linkcolor: "black"
urlcolor: "blue"
header-includes: |
  \usepackage{fvextra}
  \DefineVerbatimEnvironment{Highlighting}{Verbatim}{breaklines,breakanywhere,commandchars=\\\{\}}
  \usepackage{etoolbox}
  \AtBeginEnvironment{longtable}{\small}
  \usepackage{caption}
  \captionsetup{font=small,labelfont=bf}
  \usepackage{float}
  \floatplacement{figure}{H}
  \usepackage{sectsty}
  \allsectionsfont{\sffamily}
  \setlength{\parskip}{0.45em}
  \setlength{\parindent}{0pt}
---

# Sintesi {-}

Nella coorte brca (2.982 donne, 1.272 decessi in 21.271 anni-persona) il fattore prognostico più forte è il numero di linfonodi positivi: HR 4,73 per 10 o più linfonodi rispetto a nessuno. Contano anche dimensione, grado, recettori del progesterone, età e menopausa. Terapia ormonale e chemioterapia sembrano dannose o inutili nell'analisi grezza (HR 1,51 e 1,05) e diventano protettive dopo l'aggiustamento (HR 0,71 e 0,70): è confondimento per indicazione.

# Obiettivo e metodo {-}

La consegna della prova parziale chiede quattro passaggi: descrivere le variabili all'arruolamento, definire lo studio di sopravvivenza (tempo `tox`, esito `xst`), valutare i fattori prognostici con un'analisi univariata e poi multivariabile (Kaplan-Meier e modello di Cox). La relazione segue quest'ordine e, per ogni passaggio, riporta il pezzo corrispondente del do-file `brca_Cox.do`.

L'analisi procede così: variabili continue trasformate in classi con `egen cut`, `stset`, sopravvivenza e incidenza cumulativa di Kaplan-Meier, `sts graph` e `sts test` per ogni fattore, tabelle `tab ..., chi row` per i possibili confondenti, poi `stcox`. Per il confondimento si usano anche i rate ratio di Mantel-Haenszel (`stmh`), i criteri per riconoscere un confondente e un DAG delle ipotesi causali. Il confronto fra modelli usa `estimates store` e `lrtest`.

**Come sono stati ottenuti i numeri.** Tutti i valori riportati vengono dall'output di Stata del do-file completo (`brca_Cox.log`, eseguito il 4 dicembre). Le curve di Kaplan-Meier sono ridisegnate a partire dagli stessi dati e hanno un aspetto diverso da quelle prodotte da `sts graph`; i grafici log-log sono quelli esportati da Stata e il DAG è uno schema delle ipotesi causali.

Intestazione del do-file: cartella di lavoro, dati e file di log.

```stata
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
```

# 1. Variabili all'arruolamento {-}

Alla diagnosi l'età mediana è 54 anni, il 56% delle donne è in post-menopausa, il 73% ha un tumore di grado 3 e il 52% ha almeno un linfonodo positivo. Nessuna variabile rilevata all'arruolamento ha valori mancanti.

```stata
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
```

**Variabili qualitative** (`tab`)

| Variabile | Categoria | N | % |
|:------------------------------|:------------|------:|-----:|
| Stato menopausale (`meno`) | pre | 1.312 | 44,0 |
| | post | 1.670 | 56,0 |
| Dimensione del tumore (`size`) | ≤20 mm | 1.387 | 46,5 |
| | >20-50 mm | 1.291 | 43,3 |
| | >50 mm | 304 | 10,2 |
| Grado (`grade`) | 2 | 794 | 26,6 |
| | 3 | 2.188 | 73,4 |
| Terapia ormonale (`hormon`) | no | 2.643 | 88,6 |
| | sì | 339 | 11,4 |
| Chemioterapia (`chemo`) | no | 2.402 | 80,5 |
| | sì | 580 | 19,5 |

**Variabili quantitative** (`summarize, detail`)

| Variabile | Media | DS | Mediana | Q1-Q3 | Min-Max |
|:------------------------------------|-------:|------:|--------:|----------:|----------:|
| Anno di diagnosi (`year`) | 1988,2 | 3,0 | 1988 | 1986-1990 | 1978-1993 |
| Età alla diagnosi (`age`), anni | 55,1 | 13,0 | 54 | 45-65 | 24-90 |
| Linfonodi positivi (`nodes`) | 2,7 | 4,4 | 1 | 0-4 | 0-34 |
| Recettori del progesterone (`pr`) | 161,8 | 291,3 | 41 | 4-198 | 0-5.004 |
| Recettori degli estrogeni (`er`) | 166,6 | 272,5 | 61 | 11-203 | 0-3.275 |

Linfonodi e recettori hanno distribuzioni molto asimmetriche a destra: la media è fino a quattro volte la mediana. Per questo le variabili continue entrano nell'analisi in classi.

```stata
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
```

**Classi usate nell'analisi** (`egen cut`)

| Variabile | Criterio | Classi (N) |
|:------------------------|:----------------------------|:----------------------------------------------------------|
| Età (`agecat`) | decenni vicini ai quartili | <45 (712), 45-54 (784), 55-64 (713), 65+ (773) |
| Linfonodi (`nodescat`) | classi cliniche | 0 (1.436), 1-3 (764), 4-9 (515), 10+ (267) |
| Progesterone (`prcat`) | quartili | 0-3 (702), 4-40 (784), 41-197 (748), 198+ (748) |
| Estrogeni (`ercat`) | quartili | 0-10 (729), 11-60 (759), 61-202 (748), 203+ (746) |
| Anno (`yearcat`) | quartili | 1978-85 (583), 1986-87 (584), 1988-89 (751), 1990-93 (1.064) |

# 2. Studio di sopravvivenza {-}

In 21.271 anni-persona di osservazione muoiono 1.272 donne su 2.982 (42,7%): il tasso di mortalità è 5,98 per 100 anni-persona e la sopravvivenza mediana è 11,0 anni.

L'asse temporale è il tempo dalla diagnosi in anni (`tox`), l'evento è la morte per tutte le cause e le donne vive all'uscita dallo studio sono censurate. La variabile `xst` è codificata 1 = Alive e 2 = Dead, quindi serve prima una variabile 0/1. Scrivere `stset tox, fail(xst)` sarebbe un errore: Stata conta come evento ogni valore diverso da zero e risulterebbero 2.982 decessi. In alternativa si può usare `stset tox, fail(xst==2)`, come mostra la nota nello script.

```stata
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
```

| Quantità (`stdes`, `strate`) | Valore |
|:------------------------------------------|:-----------------------------|
| Soggetti (un record ciascuno) | 2.982 |
| Decessi | 1.272 (42,7%) |
| Censurate | 1.710 (57,3%) |
| Tempo a rischio totale | 21.270,7 anni-persona |
| Follow-up per donna: media | 7,13 anni |
| Follow-up per donna: mediana (min-max) | 7,22 anni (0,10-19,28) |
| Tasso di mortalità (IC 95%) | 5,98 (5,66-6,32) per 100 anni-persona |

**Sopravvivenza e incidenza cumulativa di Kaplan-Meier.** L'esito è la morte per tutte le cause, quindi non ci sono rischi competitivi e 1 − S(t) è l'incidenza cumulativa di morte stimata con il metodo del prodotto limite.

```stata
*Sopravvivenza K-M
sts list, at(1 3 5 10 15)
sts graph, ci
graph export "brca_km_totale.png", replace
stsum

*Cumulative incidence K-M (1-S): esito morte per tutte le cause, nessun rischio competitivo
sts list, failure at(1 3 5 10 15)
sts graph, ci failure
```

| Anni dalla diagnosi | A rischio (*Beg. total*) | S(t) (IC 95%) | Incidenza cumulativa 1 − S(t) (IC 95%) |
|---:|---:|:---|:---|
| 1 | 2.916 | 0,980 (0,974-0,985) | 0,020 (0,015-0,026) |
| 3 | 2.507 | 0,852 (0,839-0,865) | 0,148 (0,135-0,161) |
| 5 | 2.085 | 0,744 (0,727-0,759) | 0,256 (0,241-0,273) |
| 10 | 687 | 0,552 (0,532-0,572) | 0,448 (0,428-0,468) |
| 15 | 44 | 0,391 (0,353-0,429) | 0,609 (0,571-0,647) |

Un quarto delle donne muore entro 4,9 anni dalla diagnosi e metà entro 11,0 anni (`stsum`). Dopo i 15 anni restano in osservazione solo 44 donne, quindi la coda della curva è poco precisa.

![Sopravvivenza globale di Kaplan-Meier con IC 95% (in Stata: `sts graph, ci`).](figure/fig1_km_totale.png){width=95%}

# 3. Analisi univariata {-}

Nell'analisi univariata tutti i fattori sono associati alla mortalità tranne la chemioterapia (log-rank p = 0,48). Il gradiente più forte è quello dei linfonodi: la sopravvivenza a 10 anni scende dal 71% senza linfonodi positivi al 20% con 10 o più.

Per ogni fattore lo script ripete lo stesso blocco: tasso (`strate`), sopravvivenza a 5 e 10 anni (`sts list`), curva di Kaplan-Meier (`sts graph, by()`), test log-rank (`sts test`) e modello di Cox con il solo fattore (`stcox i.fattore`). Per dimensione, linfonodi e progesterone, che hanno classi ordinate, si aggiunge il log-rank per il trend (`sts test, trend`).

```stata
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
```

Nella tabella il tasso è per 100 anni-persona; S(5) e S(10) sono le sopravvivenze di Kaplan-Meier a 5 e 10 anni.

| Fattore | Classe | N | Decessi | Tasso | S(5) | S(10) | HR grezzo (IC 95%) |
|:----------------------|:---------------|-------:|---------:|-------:|-------:|-------:|:----------------------|
| Età (anni) | <45 | 712 | 275 | 5,24 | 0,751 | 0,597 | 1 (rif.) |
| | 45-54 | 784 | 279 | 4,65 | 0,795 | 0,614 | 0,88 (0,75-1,04) |
| | 55-64 | 713 | 290 | 5,67 | 0,759 | 0,584 | 1,09 (0,92-1,28) |
| | 65+ | 773 | 428 | 8,72 | 0,670 | 0,413 | 1,69 (1,45-1,97) |
| Stato menopausale | pre | 1.312 | 468 | 4,69 | 0,786 | 0,623 | 1 (rif.) |
| | post | 1.670 | 804 | 7,11 | 0,710 | 0,496 | 1,54 (1,37-1,72) |
| Dimensione | ≤20 mm | 1.387 | 414 | 3,81 | 0,847 | 0,688 | 1 (rif.) |
| | >20-50 mm | 1.291 | 646 | 7,32 | 0,688 | 0,477 | 1,95 (1,73-2,21) |
| | >50 mm | 304 | 212 | 13,50 | 0,507 | 0,253 | 3,74 (3,17-4,42) |
| Grado | 2 | 794 | 262 | 4,14 | 0,821 | 0,665 | 1 (rif.) |
| | 3 | 2.188 | 1.010 | 6,76 | 0,716 | 0,510 | 1,66 (1,45-1,90) |
| Linfonodi positivi | 0 | 1.436 | 395 | 3,42 | 0,867 | 0,709 | 1 (rif.) |
| | 1-3 | 764 | 341 | 6,16 | 0,749 | 0,534 | 1,82 (1,57-2,10) |
| | 4-9 | 515 | 333 | 11,20 | 0,568 | 0,319 | 3,43 (2,96-3,97) |
| | 10+ | 267 | 203 | 16,59 | 0,404 | 0,202 | 5,32 (4,49-6,31) |
| Progesterone | 0-3 | 702 | 337 | 7,54 | 0,641 | 0,509 | 1 (rif.) |
| | 4-40 | 784 | 361 | 6,95 | 0,681 | 0,508 | 0,92 (0,79-1,07) |
| | 41-197 | 748 | 317 | 5,46 | 0,811 | 0,559 | 0,71 (0,61-0,83) |
| | 198+ | 748 | 257 | 4,43 | 0,838 | 0,638 | 0,58 (0,49-0,68) |
| Estrogeni | 0-10 | 729 | 330 | 6,92 | 0,643 | 0,528 | 1 (rif.) |
| | 11-60 | 759 | 315 | 5,69 | 0,743 | 0,577 | 0,82 (0,70-0,95) |
| | 61-202 | 748 | 286 | 5,12 | 0,807 | 0,586 | 0,73 (0,62-0,86) |
| | 203+ | 746 | 341 | 6,33 | 0,780 | 0,519 | 0,91 (0,78-1,06) |
| Terapia ormonale | no | 2.643 | 1.113 | 5,74 | 0,756 | 0,567 | 1 (rif.) |
| | sì | 339 | 159 | 8,44 | 0,641 | 0,392 | 1,51 (1,28-1,79) |
| Chemioterapia | no | 2.402 | 1.014 | 5,92 | 0,747 | 0,557 | 1 (rif.) |
| | sì | 580 | 258 | 6,23 | 0,728 | 0,530 | 1,05 (0,92-1,20) |
| Anno di diagnosi | 1978-85 | 583 | 377 | 7,83 | 0,684 | 0,468 | 1 (rif.) |
| | 1986-87 | 584 | 273 | 5,76 | 0,744 | 0,548 | 0,74 (0,63-0,86) |
| | 1988-89 | 751 | 306 | 5,58 | 0,759 | 0,585 | 0,72 (0,61-0,83) |
| | 1990-93 | 1.064 | 316 | 5,07 | 0,765 | 0,600 | 0,65 (0,56-0,76) |

**Test log-rank per fattore** (`sts test`)

| Fattore | Log-rank chi2 | gdl | p |
|:--------------------|------:|----:|---------:|
| Età (anni) | 90,98 | 3 | <0,0001 |
| Stato menopausale | 55,06 | 1 | <0,0001 |
| Dimensione | 280,87 | 2 | <0,0001 |
| Grado | 54,22 | 1 | <0,0001 |
| Linfonodi positivi | 541,06 | 3 | <0,0001 |
| Progesterone | 56,63 | 3 | <0,0001 |
| Estrogeni | 16,96 | 3 | 0,0007 |
| Terapia ormonale | 23,69 | 1 | <0,0001 |
| Chemioterapia | 0,49 | 1 | 0,4818 |
| Anno di diagnosi | 33,62 | 3 | <0,0001 |

Il log-rank per il trend (1 grado di libertà) dà chi2 = 267,62 per la dimensione, 519,81 per i linfonodi e 55,21 per il progesterone, tutti con p < 0,0001. Quasi tutta la differenza fra le classi segue quindi un gradiente monotono: per i linfonodi il trend vale 519,81 sui 541,06 del test complessivo, per la dimensione 267,62 su 280,87.

![Curve di Kaplan-Meier per fattore prognostico, troncate a 15 anni (in Stata: `sts graph, by(fattore)`).](figure/fig2_km_fattori.png){width=88%}

![Curve di Kaplan-Meier per recettori degli estrogeni, anno di diagnosi e trattamenti (analisi grezza).](figure/fig3_km_altri.png){width=90%}

- **Linfonodi e dimensione** mostrano un gradiente monotono: HR 5,32 per 10 o più linfonodi e 3,74 per tumori oltre 50 mm.
- **Grado 3** aumenta il rischio del 66% rispetto al grado 2.
- **Età e menopausa**: la mortalità cresce solo dai 65 anni (HR 1,69) e in post-menopausa (HR 1,54). Le due variabili sono quasi sovrapposte e vanno lette insieme nell'analisi multivariabile.
- **Recettori del progesterone**: livelli più alti sono protettivi, fino a HR 0,58 nel quartile più alto. Per gli estrogeni l'associazione è più debole e non monotona.
- **Trattamenti**: le donne in terapia ormonale muoiono di più (HR 1,51) e la chemioterapia non mostra alcun effetto (HR 1,05). È il risultato da verificare nell'analisi multivariabile, perché i trattamenti non sono assegnati a caso.
- **Anno di diagnosi**: la mortalità è più bassa per le diagnosi più recenti (HR 0,65 per il 1990-93 rispetto al 1978-85).

# 4. Analisi multivariabile {-}

A parità degli altri fattori restano prognostici linfonodi, dimensione, grado, progesterone, età e menopausa, mentre i recettori degli estrogeni non aggiungono informazione (LR p = 0,36). Terapia ormonale e chemioterapia risultano protettive: HR 0,71 e 0,70.

## Confondimento per indicazione {-}

I trattamenti sono dati alle donne con prognosi peggiore. Nessuna donna senza linfonodi positivi è trattata, e la quota di trattate cambia molto con età e menopausa. L'associazione dei possibili confondenti con l'esposizione si guarda con `tab ..., chi row`.

```stata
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
```

Per ogni fattore misurato alla diagnosi la tabella riporta la percentuale di donne trattate in ciascuna classe e il test chi-quadrato.

| Fattore | Classe | % terapia ormonale | % chemioterapia | chi2 (gdl); p terapia ormonale | chi2 (gdl); p chemioterapia |
|:-----------------|:-------------|--------------:|--------------:|:--------------------|:--------------------|
| Linfonodi | 0 | 0,0 | 0,0 | 377,4 (3); <0,001 | 795,0 (3); <0,001 |
| | 1-3 | 18,2 | 49,0 | | |
| | 4-9 | 24,7 | 26,0 | | |
| | 10+ | 27,3 | 27,0 | | |
| Età (anni) | <45 | 1,8 | 38,9 | 167,2 (3); <0,001 | 529,8 (3); <0,001 |
| | 45-54 | 6,1 | 33,0 | | |
| | 55-64 | 19,9 | 5,9 | | |
| | 65+ | 17,6 | 0,3 | | |
| Menopausa | pre | 3,1 | 37,4 | 158,0 (1); <0,001 | 483,1 (1); <0,001 |
| | post | 17,8 | 5,3 | | |
| Dimensione | ≤20 mm | 7,5 | 17,2 | 51,9 (2); <0,001 | 12,5 (2); 0,002 |
| | >20-50 mm | 13,3 | 20,4 | | |
| | >50 mm | 20,7 | 25,7 | | |
| Grado | 2 | 7,4 | 19,4 | 16,7 (1); <0,001 | 0,0 (1); 0,964 |
| | 3 | 12,8 | 19,5 | | |
| Progesterone | 0-3 | 14,1 | 15,1 | 21,9 (3); <0,001 | 15,5 (3); 0,001 |
| | 4-40 | 13,6 | 19,9 | | |
| | 41-197 | 10,4 | 19,3 | | |
| | 198+ | 7,4 | 23,3 | | |
| Estrogeni | 0-10 | 10,6 | 20,0 | 4,2 (3); 0,245 | 86,9 (3); <0,001 |
| | 11-60 | 9,9 | 26,5 | | |
| | 61-202 | 12,3 | 22,7 | | |
| | 203+ | 12,7 | 8,4 | | |
| Anno | 1978-85 | 3,4 | 21,6 | 200,6 (3); <0,001 | 4,3 (3); 0,229 |
| | 1986-87 | 4,6 | 19,5 | | |
| | 1988-89 | 7,3 | 17,2 | | |
| | 1990-93 | 22,3 | 19,8 | | |

La terapia ormonale va alle donne più anziane, in post-menopausa, con linfonodi positivi e tumori più grandi, ed è diventata molto più frequente nel tempo: 22% delle diagnosi del 1990-93 contro il 3% prima del 1986. La chemioterapia va alle donne più giovani con linfonodi positivi ed è più rara con recettori degli estrogeni alti; non dipende dal grado né dall'anno.

**Kaplan-Meier entro classi di linfonodi.** Confrontando trattate e non trattate a parità di linfonodi, il segno dell'associazione si inverte rispetto all'analisi grezza. Le sopravvivenze a 5 anni nella tabella più sotto vengono da `sts list if nodescat>0, by(nodescat hormon) at(5 10)` e dall'analogo per la chemioterapia.

```stata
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
```

![Trattate e non trattate a parità di linfonodi positivi, con HR grezzo entro classe (in Stata: `sts graph if nodescat==1, by(hormon)`).](figure/fig4_km_strati.png){width=88%}

Il test log-rank stratificato per linfonodi (`sts test, strata(nodescat)`) dà chi2(1) = 3,39 (p = 0,066) per la terapia ormonale e 33,82 (p < 0,0001) per la chemioterapia. Stratificando anche per età i valori sono 6,86 (p = 0,009) e 8,13 (p = 0,004).

**Rate ratio di Mantel-Haenszel** (`stmh`). Anche con la stratificazione il rapporto fra tassi dei trattamenti si inverte: la terapia ormonale passa da 1,47 a 0,76 stratificando per linfonodi ed età.

```stata
*Rate Ratios di Mantel-Haenszel (RR-MH): grezzo e aggiustato per stratificazione
*Terapia ormonale
stmh hormon, compare(2,1)
stmh hormon nodescat, compare(2,1)
stmh hormon nodescat agecat, compare(2,1)
*Chemioterapia
stmh chemo, compare(2,1)
stmh chemo nodescat, compare(2,1)
stmh chemo nodescat agecat, compare(2,1)
```

| Stratificazione (`stmh`) | RR terapia ormonale (IC 95%) | RR chemioterapia (IC 95%) |
|:------------------------------|:---------------------|:---------------------|
| Nessuna (grezzo) | 1,470 (1,245-1,735) | 1,053 (0,919-1,207) |
| Linfonodi | 0,847 (0,713-1,007) | 0,657 (0,567-0,761) |
| Linfonodi ed età (16 strati) | 0,760 (0,636-0,908) | 0,738 (0,597-0,911) |

Le stime di `stmh` coincidono con le formule di Mantel-Haenszel: RR~MH~ = Q/R e Var(log RR~MH~) = Σ(M~j~ T~1j~ T~0j~ / T~j~²) / QR. Gli RR~MH~ sono vicini agli HR di Cox aggiustati per le stesse variabili (0,80 e 0,71), come atteso se i tassi sono circa costanti entro strato.

**Modello di Cox.** L'HR dei trattamenti si stima prima entro ciascuna classe di linfonodi, poi in modelli via via più aggiustati. L'aggiustamento per i linfonodi porta entrambi gli HR sotto 1.

```stata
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
```

| Linfonodi positivi | Terapia ormonale: S(5) no / sì | HR (IC 95%) | Chemioterapia: S(5) no / sì | HR (IC 95%) |
|:----------|:----------------|:-----------------|:----------------|:-----------------|
| 1-3 | 0,737 / 0,801 | 0,72 (0,52-1,01) | 0,697 / 0,803 | 0,57 (0,46-0,71) |
| 4-9 | 0,551 / 0,620 | 0,79 (0,60-1,04) | 0,533 / 0,668 | 0,69 (0,53-0,89) |
| 10+ | 0,416 / 0,370 | 1,12 (0,82-1,53) | 0,391 / 0,442 | 0,76 (0,55-1,05) |

| Modello (`stcox`) | HR terapia ormonale (IC 95%) | HR chemioterapia (IC 95%) |
|:----------------------------------|:-----------------|:-----------------|
| Grezzo | 1,51 (1,28-1,79) | 1,05 (0,92-1,20) |
| + età | 1,38 (1,16-1,63) | 1,41 (1,20-1,64) |
| + linfonodi | 0,87 (0,73-1,03) | 0,63 (0,55-0,74) |
| + età e linfonodi | 0,80 (0,67-0,95) | 0,71 (0,59-0,85) |
| Modello finale (tutti i fattori) | 0,71 (0,60-0,85) | 0,70 (0,58-0,84) |

Per la chemioterapia i due confondenti agiscono in direzioni opposte. Le trattate hanno più linfonodi (prognosi peggiore) ma sono più giovani (prognosi migliore): nell'analisi grezza i due effetti si compensano e l'HR è vicino a 1.

**Criteri di confondimento.** Linfonodi ed età soddisfano la definizione classica di confondente. Sono associati ai trattamenti (chi2 da 167 a 795) e sono fattori di rischio per la morte anche fra le donne non esposte, come chiede la definizione: fra le non trattate con terapia ormonale il log-rank vale 466,26 per i linfonodi e 79,14 per l'età, fra le non trattate con chemioterapia 545,33 e 108,07, tutti con p < 0,0001. Essendo misurati alla diagnosi, non stanno sul percorso causale fra trattamento ed esito. Soddisfano anche il criterio del cambiamento della stima: aggiustando per età e linfonodi l'HR della terapia ormonale passa da 1,51 a 0,80 e quello della chemioterapia da 1,05 a 0,71, ben oltre la soglia del 10%.

**Il DAG delle ipotesi.** Il grafo qui sotto riassume le ipotesi causali: i fattori misurati alla diagnosi possono influenzare sia la scelta del trattamento sia la mortalità, mentre il trattamento non può modificarli. Togliendo la freccia trattamento → morte, ogni fattore apre un percorso backdoor trattamento ← fattore → morte. Nessun fattore è un collider o un discendente del trattamento, quindi aggiustare per tutti chiude ogni percorso backdoor senza aprirne di nuovi (criterio backdoor). Il modello finale li include tutti tranne estrogeni e anno di diagnosi, che spostano gli HR dei trattamenti di meno del 10% (si vedano «Modello finale» e «Analisi di sensibilità»).

![DAG delle ipotesi causali per l'effetto dei trattamenti: frecce scure verso il trattamento, chiare verso la morte. Ogni fattore misurato alla diagnosi apre un percorso backdoor trattamento ← fattore → morte.](figure/fig5_dag.png){width=100%}

## Età e menopausa {-}

Età e stato menopausale sono quasi la stessa informazione: sotto i 45 anni il 98,9% delle donne è in pre-menopausa, dai 65 anni il 100% è in post-menopausa (chi2(3) = 2.268,6, che Stata stampa come 2.3e+03). A parità di età la post-menopausa ha HR 1,55; nel modello finale mantiene un HR di 1,29. A parità di stato menopausale le donne di 45-64 anni hanno una prognosi migliore delle più giovani (HR 0,79 e 0,71; nel modello finale 0,82 e 0,69). Le stime dei due fattori sono però poco precise proprio perché sono collineari.

```stata
*Stato menopausale: grezzo e aggiustato per eta'
stcox i.meno
stcox i.meno i.agecat
```

## Modello finale {-}

Il modello con tutti i fattori ha log-verosimiglianza −9.197,17. Togliendo i recettori degli estrogeni si ottiene −9.198,79: il test del rapporto di verosimiglianza dà chi2(3) = 3,24, p = 0,36, quindi gli estrogeni escono dal modello. Togliendoli non cambiano nemmeno gli HR dei trattamenti (terapia ormonale 0,713 in entrambi i modelli, chemioterapia da 0,694 a 0,696): secondo il criterio del cambiamento della stima gli estrogeni non sono confondenti. Tutti gli altri fattori sono significativi al test LR: per ciascuno si stima il modello senza quel fattore e lo si confronta con il modello finale B.

```stata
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
```

| Fattore | Classe | HR grezzo | HR agg. (IC 95%) | p (Wald) | LR test del fattore: chi2 (gdl); p |
|:---------------------|:--------------|---------:|:-------------------|---------:|:----------------------------|
| Età (anni) | <45 | 1 (rif.) | 1 (rif.) | | 24,96 (3); p < 0,0001 |
| | 45-54 | 0,88 | 0,82 (0,69-0,98) | 0,032 | |
| | 55-64 | 1,09 | 0,69 (0,52-0,92) | 0,011 | |
| | 65+ | 1,69 | 0,97 (0,73-1,30) | 0,853 | |
| Stato menopausale | pre | 1 (rif.) | 1 (rif.) | | 4,32 (1); p = 0,0376 |
| | post | 1,54 | 1,29 (1,02-1,64) | 0,035 | |
| Dimensione | ≤20 mm | 1 (rif.) | 1 (rif.) | | 47,39 (2); p < 0,0001 |
| | >20-50 mm | 1,95 | 1,39 (1,22-1,58) | <0,001 | |
| | >50 mm | 3,74 | 1,85 (1,55-2,22) | <0,001 | |
| Grado | 2 | 1 (rif.) | 1 (rif.) | | 19,11 (1); p < 0,0001 |
| | 3 | 1,66 | 1,35 (1,18-1,56) | <0,001 | |
| Linfonodi positivi | 0 | 1 (rif.) | 1 (rif.) | | 278,93 (3); p < 0,0001 |
| | 1-3 | 1,82 | 2,17 (1,83-2,57) | <0,001 | |
| | 4-9 | 3,43 | 3,35 (2,83-3,96) | <0,001 | |
| | 10+ | 5,32 | 4,73 (3,89-5,74) | <0,001 | |
| Progesterone | 0-3 | 1 (rif.) | 1 (rif.) | | 31,77 (3); p < 0,0001 |
| | 4-40 | 0,92 | 0,89 (0,77-1,03) | 0,127 | |
| | 41-197 | 0,71 | 0,71 (0,61-0,83) | <0,001 | |
| | 198+ | 0,58 | 0,66 (0,56-0,78) | <0,001 | |
| Terapia ormonale | no | 1 (rif.) | 1 (rif.) | | 14,41 (1); p = 0,0001 |
| | sì | 1,51 | 0,71 (0,60-0,85) | <0,001 | |
| Chemioterapia | no | 1 (rif.) | 1 (rif.) | | 15,24 (1); p = 0,0001 |
| | sì | 1,05 | 0,70 (0,58-0,84) | <0,001 | |

Il modello finale ha 15 parametri, 2.982 donne e 1.272 decessi (LR chi2(15) = 657,25). La dimensione del tumore si attenua molto dopo l'aggiustamento (da 3,74 a 1,85 per i tumori oltre 50 mm) perché i tumori grandi hanno anche più linfonodi positivi: ha 10 o più linfonodi il 29,9% dei tumori oltre 50 mm contro il 2,8% di quelli fino a 20 mm (`tab size nodescat`, chi2(6) = 492,4).

## Interazione {-}

L'effetto della terapia ormonale sembra dipendere dal numero di linfonodi: il test LR per l'interazione moltiplicativa dà chi2(2) = 6,32, p = 0,042. Gli HR aggiustati sono 0,57 (0,41-0,79) con 1-3 linfonodi, 0,67 (0,51-0,89) con 4-9 e 1,00 (0,73-1,38) con 10 o più. È un'analisi per sottogruppi con p vicino a 0,05, da leggere con cautela. Per la chemioterapia non c'è interazione con i linfonodi (chi2(2) = 0,28, p = 0,87).

Il test ha 2 gradi di libertà e non 3 perché nessuna donna senza linfonodi positivi è trattata, quindi Stata omette `_IhorXnod_2_3`. Nell'output `_Ihormon_2` (HR 1,00) è allora l'effetto della terapia nelle donne con 10 o più linfonodi. Negli altri strati l'HR è exp(β~terapia~ + β~interazione~): lo script lo ricava con `lincom` (1,00 × 0,57 = 0,57). L'esponenziale del termine d'interazione, 0,57, è quindi il rapporto fra l'HR della terapia con 1-3 linfonodi e quello con 10 o più, cioè fra l'HR osservato e quello atteso senza interazione. Gli HR grezzi entro ciascuna classe di linfonodi, nella sezione sul confondimento, guardano la stessa interazione come eterogeneità dell'effetto fra gli strati.

```stata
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
```

## Analisi di sensibilità {-}

- **Anno di diagnosi.** Aggiunto al modello finale è significativo (LR chi2(3) = 8,90, p = 0,031) ma non cambia le conclusioni: gli HR dei trattamenti restano 0,74 e 0,70. L'anno è fortemente associato alla terapia ormonale (22% di trattate nel 1990-93 contro il 3% prima del 1986), ma l'HR della terapia cambia di meno del 10%, da 0,71 a 0,74: secondo il criterio del cambiamento della stima non è un confondente importante.
- **Covariate in continuo.** Con età, linfonodi e progesterone (`prtr`) come variabili continue, gli HR dei trattamenti tornano vicini a 1: 0,93 (0,79-1,11) e 1,06 (0,90-1,24). Il motivo è che un termine lineare per i linfonodi non coglie il salto fra 0 e almeno 1 linfonodo, e tutte le trattate hanno linfonodi positivi. Aggiungendo un indicatore per almeno 1 linfonodo (HR 2,18) si ritrovano 0,72 e 0,69. È un esempio di confondimento residuo dovuto alla forma funzionale del confondente.

```stata
*Anno di diagnosi aggiunto al modello finale
stcox i.agecat i.meno i.size i.grade i.nodescat i.prcat i.hormon i.chemo i.yearcat
estimates store D
lrtest D B

*Modello con le covariate in continuo
stcox age i.meno i.size i.grade nodes prtr i.hormon i.chemo
*I linfonodi lineari non colgono il salto fra 0 e 1+: aggiungo l'indicatore
gen npos=nodes>0
stcox age i.meno i.size i.grade nodes npos prtr i.hormon i.chemo
```

# Verifica della proporzionalità degli hazard {-}

L'assunzione di hazard proporzionali non vale per tutti i fattori: l'effetto dei linfonodi e quello del progesterone sono concentrati nei primi 5 anni dalla diagnosi. È un controllo aggiuntivo sul modello finale: si verifica che l'HR di ciascun fattore sia costante nel tempo dalla diagnosi.

Il test sui residui di Schoenfeld (`estat phtest, detail`) rifiuta la proporzionalità globale: chi2(15) = 125,18, p < 0,0001. I contributi maggiori vengono dal progesterone 41-197 (chi2 = 59,32), 198+ (56,98) e 4-40 (5,76) e dai linfonodi 10+ (13,56) e 4-9 (5,73). Per trattamenti, dimensione, grado, menopausa ed età il test non è significativo.

I grafici log-log esportati da Stata (`stphplot`) mostrano lo stesso: con hazard proporzionali le curve di −ln(−ln S(t)) contro ln(t) sarebbero parallele. Per i linfonodi le curve restano ordinate ma la distanza fra le classi si riduce con il tempo. Per il progesterone le classi alte partono più in alto, cioè con una sopravvivenza migliore, poi si avvicinano alle altre fino a sovrapporsi alla fine del follow-up.

![Grafici log-log prodotti da Stata: `stphplot, by(nodescat)` in alto e `stphplot, by(prcat)` in basso. Le curve più in alto indicano una sopravvivenza migliore; con hazard proporzionali sarebbero parallele.](figure/fig6_phplot.png){width=78%}

Per leggere il risultato il follow-up è stato diviso a 5 anni (`stsplit periodo, at(5)`) e il modello finale stimato nei due periodi: 753 decessi nei primi 5 anni, 519 dopo.

```stata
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
```

| Fattore | Classe | HR nei primi 5 anni (IC 95%) | HR dopo i 5 anni (IC 95%) |
|:--------------------|:------------|:-----------------|:-----------------|
| Linfonodi positivi | 1-3 | 2,59 (2,05-3,28) | 1,76 (1,37-2,26) |
| | 4-9 | 4,07 (3,25-5,09) | 2,69 (2,06-3,52) |
| | 10+ | 6,35 (4,97-8,13) | 2,84 (2,00-4,02) |
| Progesterone | 4-40 | 0,80 (0,67-0,96) | 1,09 (0,83-1,45) |
| | 41-197 | 0,44 (0,35-0,54) | 1,42 (1,10-1,84) |
| | 198+ | 0,42 (0,34-0,53) | 1,32 (1,00-1,73) |
| Dimensione | >20-50 mm | 1,44 (1,21-1,72) | 1,34 (1,11-1,62) |
| | >50 mm | 1,92 (1,53-2,42) | 1,73 (1,27-2,35) |
| Grado | 3 | 1,28 (1,06-1,55) | 1,47 (1,19-1,81) |
| Terapia ormonale | sì | 0,68 (0,54-0,84) | 0,74 (0,53-1,04) |
| Chemioterapia | sì | 0,64 (0,51-0,81) | 0,80 (0,59-1,07) |

L'eccesso di rischio legato ai linfonodi si riduce di metà o più dopo i 5 anni. Il progesterone alto protegge solo nei primi 5 anni (HR 0,42-0,44) e dopo l'associazione si inverte. Dimensione, grado e trattamenti hanno effetti stabili nei due periodi. Gli HR del modello finale vanno quindi letti come effetti medi sull'intero follow-up.

# Conclusioni {-}

- **Fattori prognostici.** Il numero di linfonodi positivi è il fattore più forte (HR aggiustato da 2,17 a 4,73). Seguono la dimensione del tumore (HR 1,85 oltre 50 mm), il grado 3 (HR 1,35) e i recettori del progesterone (HR 0,66 nel quartile più alto). Età e menopausa contano, ma i loro effetti non si separano bene.
- **Recettori degli estrogeni.** Associati alla mortalità nell'analisi univariata, non lo sono più a parità degli altri fattori.
- **Trattamenti.** L'apparente danno della terapia ormonale (HR grezzo 1,51) è confondimento per indicazione. A parità di linfonodi e degli altri fattori entrambi i trattamenti riducono la mortalità di circa il 30%. L'insieme di aggiustamento segue il criterio backdoor del DAG, e le stime cambiano di poco aggiungendo anno di diagnosi o estrogeni.
- **Modificazione d'effetto.** C'è un segnale che la terapia ormonale non dia beneficio con 10 o più linfonodi (p = 0,042), da confermare.

**Limiti**

- È uno studio osservazionale: i trattamenti non sono randomizzati e può restare confondimento da fattori non misurati.
- Nessuna donna senza linfonodi positivi è trattata, quindi l'effetto dei trattamenti è stimato solo sulle donne con linfonodi positivi.
- L'esito è la mortalità per tutte le cause: l'effetto dell'età include le morti non dovute al tumore.
- Gli hazard non sono proporzionali per linfonodi e progesterone, quindi i loro HR sono medie sul follow-up.
- Le classi di recettori ed età sono basate sui quartili del campione e non su soglie cliniche.
