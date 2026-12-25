# Structural gravity in Stata and R: a side-by-side replication

This repository replicates the two core estimation exercises in Chapter 1 of
Yotov, Piermartini, Monteiro and Larch (2016), *An Advanced Guide to Trade Policy
Analysis: The Structural Gravity Model* (WTO and UNCTAD), in **both Stata and R**,
on the same data file.

**Both languages reproduce every published coefficient and standard error to three
decimal places.** The Stata log and the R console output are included as proof of the runs.

![RTA effect by specification](docs/rta_effect_by_specification.png)

A step-by-step walkthrough with the code in both languages, the reason for each step,
how to read the results and the errors met along the way:
[`docs/Structural_Gravity_Stata_R_Walkthrough.pdf`](docs/Structural_Gravity_Stata_R_Walkthrough.pdf).

## The two exercises

**1. Traditional gravity, from OLS to PPML.** Four models: naive OLS; OLS with remoteness
indexes; OLS with exporter-year and importer-year fixed effects; PPML with the same fixed effects.

**2. The effect of regional trade agreements (RTAs).** Seven models that build up to the modern
specification:

```
X_ij,t = exp( π_i,t + χ_j,t + μ_ij + β·RTA_ij,t ) × ε_ij,t
```

estimated by Poisson pseudo-maximum likelihood (PPML) on international **and** domestic flows,
with exporter-year (π), importer-year (χ) and pair (μ) fixed effects, then tested with a lead,
phasing-in lags and border-by-year controls for globalisation.

## Results

### Exercise 1: traditional gravity

| | (1) OLS | (2) OLS + remoteness | (3) OLS + FE | (4) PPML + FE |
|---|---|---|---|---|
| ln(Distance) | −1.002 (0.027) | −1.185 (0.031) | −1.216 (0.038) | −0.841 (0.032) |
| Contiguity | 0.574 (0.185) | 0.247 (0.177) | 0.223 (0.203) | 0.437 (0.083) |
| Common language | 0.802 (0.082) | 0.739 (0.078) | 0.661 (0.082) | 0.247 (0.077) |
| Colonial tie | 0.735 (0.144) | 0.842 (0.150) | 0.670 (0.149) | −0.222 (0.116) |
| Observations | 25,689 | 25,689 | 25,689 | 28,152 |

Pair-clustered standard errors in brackets. Moving to PPML keeps the 2,463 zero flows and
changes the substance: distance falls from about −1.2 to −0.84, and the colonial tie turns
from strongly positive to insignificant.

### Exercise 2: regional trade agreements

| Specification | RTA coefficient (s.e.) |
|---|---|
| (1) OLS, international trade only | −0.004 (0.054) |
| (2) PPML, international trade only | 0.191 (0.066) |
| (3) + domestic trade flows | 0.409 (0.069) |
| (4) + pair fixed effects | 0.557 (0.102) |
| (5) + 4-year lead of RTA | 0.520 (0.086); lead 0.077 (0.092) |
| (6) + 4-, 8- and 12-year lags | 0.291 (0.089) |
| (7) + international-border-by-year dummies | 0.116 (0.087) |

| Total RTA effect | Estimate (s.e.) | Change in trade |
|---|---|---|
| (4) contemporaneous | 0.557 (0.102) | +75% |
| (6) with phasing-in lags | 0.993 (0.094) | +170% |
| (7) with globalisation controls | 0.475 (0.109) | +61% |

Change in trade = 100 × (exp(β) − 1).

**What the results say.** Naive OLS finds no effect of RTAs. Each correction (PPML, domestic
flows, pair fixed effects) raises the estimate, to about +75% between members. The lead is
insignificant, so there is no sign of reverse causality. Effects phase in over about twelve
years. About half of the phased-in effect is general globalisation: once the international
border effect is allowed to shrink over time (from −0.706 in 1986 to −0.141 in 2002, relative
to 2006), the total RTA effect is +61%.

## Matching Stata and R exactly

Coefficients agree without any adjustment. Standard errors need one setting. Stata's
`ppmlhdfe` applies only the cluster correction G/(G − 1). R's `fixest` also applies
(N − 1)/(N − K) by default. Because all domestic pairs share one pair category, fixest
does not treat the pair effect as nested in the pair clusters and counts about 3,170
absorbed parameters in K, so its default PPML standard errors are about 6% larger
(0.108 against 0.102 in model 4). Adding

```r
ssc = ssc(K.adj = FALSE)
```

to `fepois()` reproduces Stata and the published tables exactly. The OLS models need no
change: `reghdfe` and `feols` already agree.

## How to run

**Stata** (tested with Stata 16.1). Install once:

```stata
ssc install ftools
ssc install reghdfe
ssc install ppmlhdfe
ssc install estout
ssc install require
```

Then, from the repository folder: `do gravity_replication.do`.
It writes `output/gravity_replication_stata.log` and two CSV tables.

**R** (tested with R 4.5 and fixest 0.14.2). Install once:

```r
install.packages(c("data.table", "fixest", "haven"))
```

Then, from the repository folder: `source("gravity_replication.R")`.
It writes the tables and total effects to `output/`.

Both scripts end with the expected results, so each run checks itself.

| File | Contents |
|---|---|
| `gravity_replication.do` | Both exercises in Stata (`reghdfe`, `ppmlhdfe`, `esttab`) |
| `gravity_replication.R` | Both exercises in R (`fixest`, `data.table`) |
| `data/gravity_ch1_yotov2016.dta` | The panel, read by both scripts |
| `data/gravity_ch1_yotov2016.xlsx` | The same data, with a sheet of variable definitions |
| `output/gravity_replication_stata.log` | Log of a full Stata run |
| `output/gravity_replication_R_console.txt` | Console output of a full R run |
| `docs/Structural_Gravity_Stata_R_Walkthrough.pdf` | Step-by-step guide |

## Data

69 countries and an aggregate rest of the world, 1986–2006 in 4-year intervals, manufacturing
trade including domestic (intra-national) sales. It is the dataset distributed with the guide,
taken from the [`tradepolicy`](https://github.com/pachadotdev/tradepolicy) project by
Mauricio Vargas Sepúlveda (CC BY 4.0).

## Extending it: agricultural production shocks

The same framework can measure how shocks to agricultural production pass through to food
trade. A production shock varies by country and year, so the exporter-year fixed effects absorb
it. The standard solutions are to include domestic flows and interact the shock with an
international-border dummy (Heid, Larch and Yotov, 2021), or to model the shock explicitly as
Ferguson and Gars (2020) do. The USITC's [ITPD-E](https://www.usitc.gov/data/gravity/itpde.htm)
provides consistent international and domestic flows by industry, including agriculture.

## References

* Anderson, J.E. and van Wincoop, E. (2003). Gravity with gravitas: a solution to the border puzzle. *American Economic Review*, 93(1), 170–192.
* Baier, S.L. and Bergstrand, J.H. (2007). Do free trade agreements actually increase members' international trade? *Journal of International Economics*, 71(1), 72–95.
* Cheng, I.-H. and Wall, H.J. (2005). Controlling for heterogeneity in gravity models of trade and integration. *Federal Reserve Bank of St. Louis Review*, 87(1), 49–63.
* Correia, S., Guimarães, P. and Zylkin, T. (2020). Fast Poisson estimation with high-dimensional fixed effects. *Stata Journal*, 20(1), 95–115.
* Ferguson, S. and Gars, J. (2020). Measuring the impact of agricultural production shocks on international trade flows. *European Review of Agricultural Economics*, 47(3), 1094–1132.
* Heid, B., Larch, M. and Yotov, Y.V. (2021). Estimating the effects of non-discriminatory trade policies within structural gravity models. *Canadian Journal of Economics*, 54(1), 376–409.
* Santos Silva, J.M.C. and Tenreyro, S. (2006). The log of gravity. *Review of Economics and Statistics*, 88(4), 641–658.
* Yotov, Y.V., Piermartini, R., Monteiro, J.-A. and Larch, M. (2016). *An Advanced Guide to Trade Policy Analysis: The Structural Gravity Model*. Geneva: WTO and UNCTAD.

## Author

Edmore (Eddie) Mahembe, development economist and applied econometrician.
[ORCID 0000-0002-3108-699X](https://orcid.org/0000-0002-3108-699X)

Code: MIT licence. Data: as distributed with the guide and the `tradepolicy` project (CC BY 4.0).
