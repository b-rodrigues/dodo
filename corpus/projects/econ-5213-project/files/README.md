# Entrepreneur Debt Aversion and Financing Decisions: A Replication of Paaso, Pursiainen and Torstila (2026)

Replication and extension project for ECON 5213 Econometric Analysis, Oklahoma State University (Fall 2026). Nowshed Hossain Imran.

Paaso, Pursiainen and Torstila (2026) survey 917 Finnish owner-managers in 2020 and find that owners who dislike debt use less of it, and were less likely to apply for a government-guaranteed bank loan during COVID-19. This project replicates their main regressions with the authors' survey data and my own Stata code, then extends the analysis of the bank loan result. The paper is in `report/ECON5213_Replication_Paper_Nowshed.pdf`.

Paaso, Mikael, Vesa Pursiainen, and Sami Torstila. 2026. "Entrepreneur Debt Aversion and Financing Decisions: Evidence from COVID-19 Support Programs." *Management Science* 72 (5): 4474-4498. https://doi.org/10.1287/mnsc.2022.03007

## Main results

- Replication: all 18 benchmark coefficients from Tables 3A, 4 and 10A are within 0.001 of the published values. High debt aversion lowers the probability of having debt by 0.093 (clustered standard error 0.027), against 0.094 (0.030) in the paper. The small differences in sample size and standard errors come from singleton firms and, most likely, from one firm that differs in the posted data.
- E1, estimator (2020 and 2023 samples): the debt use result holds under probit and logit (average partial effect of 0.094 in 2020). The bank loan result is 0.046 in the linear model but not significant in the logit, and the linear model predicts negative probabilities for 142 firms.
- E2, a new question: does debt aversion still lower bank loan applications when the owner is not sure the firm will survive the crisis? It does not become weaker. In the interaction model the effect is 0.060 (p = 0.13) for owners who are not sure and 0.036 for those who are, and the difference is not significant (p = 0.61). With 44 clusters the test can only detect an interaction of about 0.13, so it has low power.

## Hypotheses

Replication (from the paper):

- H1. Owners with high debt aversion are less likely to have debt (Table 3A).
- H2. Owners with high debt aversion were less likely to apply for a new bank loan during COVID-19 (Table 4).
- H3. The debt result also holds in the 2023 survey (Table 10A).

Extensions:

- E1. Do the results hold when probit and logit replace the linear probability model (2020 and 2023 samples)?
- E2. Does high debt aversion still lower bank loan applications when the owner is not sure the firm will survive?

## How to run

1. Put the two data files in `data/raw/paaso/` (see `data/README.md`).
2. Start Stata and set the working directory to this folder (File > Change Working Directory, or `cd`).
3. Run `do code/00_master.do`. It runs `01_clean.do` and `02_analysis.do` in order and writes every table, figure and the log to `output/`. A full run takes about one minute.

Stata 15.1 or later. The user-written package `estout` is installed by the code if it is missing, so the first run needs internet access. All paths are relative to this folder. No table or figure is edited by hand.

## Repository

| Path | Content |
| :--- | :--- |
| `code/00_master.do` | Sets the working folder, the seed and the log, and runs the two do-files below |
| `code/01_clean.do` | Raw data to analysis data, with `assert` checks; saves `data/clean/` |
| `code/02_analysis.do` | Summary statistics, replication, discrepancy checks, extensions, figures |
| `output/` | Tables (.csv), figures (.png) and the log of the full run |
| `report/` | The paper: PDF, LaTeX source, `elsarticle.cls`, `elsarticle-harv.bst` and the two figures |
| `data/README.md` | Where the data come from |
| `papers/README.md` | The replicated paper |

## Output

| File | Exhibit in the paper |
| :--- | :--- |
| `output/table1_summary_stats.csv` | Table 1 |
| `output/table3a_debt_use.csv` | Table 3 Panel A (benchmark) |
| `output/table4_new_bank_loan.csv` | Table 4 |
| `output/table10a_2023_sample.csv` | Table 10 Panel A |
| `output/discrepancy_table3a.csv`, `discrepancy_table4.csv`, `discrepancy_table10a.csv` | Sample size and standard errors with and without singleton firms |
| `output/ext1_probit_logit.csv` | E1: LPM, probit and logit, 2020 |
| `output/ext1_2023_probit_logit.csv` | E1: LPM, probit and logit, 2023 |
| `output/ext2_survival.csv` | E2: interaction and split samples |
| `output/ext2_survival_tests.csv` | E2: lincom, interaction F-test, group differences, minimum detectable interaction |
| `output/ext2_survival_probit.csv` | E2: probit average partial effects by survival outlook |
| `output/fig1_debt_by_score.png` | Figure 1 |
| `output/fig2_estimators.png` | Figure 2 |
| `output/replication_log.log` | Full log of the run |

## Data

The data are the authors' survey files from the Management Science replication package (DOI 10.1287/mnsc.2022.03007): `cleaned_survey.dta` (2020, 917 owner-managers) and `2023_cleaned_survey.dta` (2023 follow-up, 1,041 firms). They are not in this repository and must not be shared; `data/README.md` explains how to get them. All results come from my own code. The authors' code in the package was not run, copied or adapted. I read it only to check how the 2023 high debt aversion dummy treats missing scores. The paper's Table 3 Panel B uses Orbis financial ratios that are not in the posted data, so it is not replicated.

## Report format

The paper is written in LaTeX with Elsevier's elsarticle template. `elsarticle.cls` and `elsarticle-harv.bst` are copyright Elsevier Ltd and are included unmodified under the LaTeX Project Public License; the MIT license of this repository does not cover them, the data or the journal article.

## AI assistance

The study design, hypotheses, model choices and interpretation are my own. The code was written with the help of Claude (Anthropic), which I used to build this do-file from the course do-files, find and fix errors, and implement the extension tests. I have reviewed the code extensively and would appreciate any suggestions for improvement.
