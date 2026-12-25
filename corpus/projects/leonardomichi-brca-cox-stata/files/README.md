# Dataset brca: studio di coorte e modello di Cox

Prova parziale 2026 di epidemiologia: analisi di sopravvivenza in Stata su una coorte di 2.982 donne con tumore della mammella (dataset `brca`). Il progetto comprende il do-file, il log completo dei risultati, i grafici esportati da Stata e la relazione finale.

## Risultati principali

- 2.982 donne, 1.272 decessi in 21.271 anni-persona: tasso di mortalità 5,98 per 100 anni-persona, sopravvivenza mediana 11,0 anni.
- Il fattore prognostico più forte è il numero di linfonodi positivi: HR aggiustato 4,73 per 10 o più linfonodi rispetto a nessuno. Contano anche dimensione del tumore, grado, recettori del progesterone, età e menopausa; i recettori degli estrogeni non aggiungono informazione (LR p = 0,36).
- Terapia ormonale e chemioterapia sembrano dannose o inutili nell'analisi grezza (HR 1,51 e 1,05) e diventano protettive dopo l'aggiustamento (HR 0,71 e 0,70): è confondimento per indicazione.
- Gli hazard non sono proporzionali per linfonodi e progesterone: il loro effetto è concentrato nei primi 5 anni dalla diagnosi.

## Contenuto

| Percorso | Descrizione |
|:--|:--|
| `brca_Cox.do` | Do-file Stata: descrizione delle variabili, `stset`, Kaplan-Meier, log-rank, `stmh`, modelli di Cox, test LR, interazione, verifica degli hazard proporzionali |
| `brca_Cox.log` | Output completo dell'esecuzione del do-file (fonte di tutti i numeri della relazione) |
| `brca_km_*.png`, `brca_phplot_*.png` | Grafici esportati da Stata (curve di Kaplan-Meier e grafici log-log) |
| `Datasets 2026-2027/brca.dta` | Dataset della coorte (2.982 donne, 17 variabili) |
| `relazione/brca_Cox_relazione.pdf` | Relazione completa, con i pezzi di script Stata per ogni passaggio |
| `relazione/brca_Cox_relazione_senza_script.pdf` | Relazione senza lo script |
| `relazione/*.md` | Sorgenti Markdown (Pandoc) delle due relazioni |
| `relazione/figure/` | Figure usate nella relazione |
| `relazione/stata.xml` | Definizione della sintassi Stata per l'evidenziazione del codice nel PDF |

## Come eseguire l'analisi

1. Apri `brca_Cox.do` in Stata.
2. Modifica la riga `cd "..."` all'inizio del file in modo che punti alla cartella in cui hai clonato questo repository.
3. Esegui il do-file: rigenera `brca_Cox.log` e i grafici `.png`.

## Come rigenerare il PDF della relazione

Le relazioni sono scritte in Markdown per Pandoc e compilate con XeLaTeX, ad esempio:

```bash
cd relazione
pandoc brca_Cox_relazione.md -o brca_Cox_relazione.pdf --pdf-engine=xelatex --syntax-definition=stata.xml
```

## Licenza

Il do-file è rilasciato con licenza MIT (file `LICENSE`). Il dataset `brca.dta` è materiale del corso e non è coperto dalla licenza.
