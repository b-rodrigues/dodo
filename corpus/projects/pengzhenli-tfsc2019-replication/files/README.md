# Replication package — Du, Li & Yan (2019), *Technological Forecasting and Social Change* 146: 297–303

**"Do green technology innovations contribute to carbon dioxide emission reduction? Empirical evidence from patent data."**
Kerui Du, Pengzhen Li, Zheming Yan. DOI: [10.1016/j.techfore.2019.06.010](https://doi.org/10.1016/j.techfore.2019.06.010)

Maintained by Pengzhen Li (pli26@vols.utk.edu · [pengzhenli.github.io](https://pengzhenli.github.io)). Stata 16+ (`xtreg`; `xthreg` optional). Every table of the paper is reproduced below, with the replication value printed next to the published one.

## Layout
```
replicate.do   Table 1, Table 2 (+ Hausman), Table 4, data for Figs 1-3   -> output/results.log, output/table2.txt
table3.do      Hansen (1999) panel threshold model, hand-written bootstrap  -> output/table3_results.log
run3.do        driver for table3.do
data/          rawdata1.dta (PWT 9.0 + WDI + OECD patent counts, raw merge), panel71.dta (analysis panel), WDI csv vintages
output/        logs and tables from the last run
```

## Data sources and licenses
- Real GDP and population: Penn World Table 9.0 (Feenstra, Inklaar and Timmer 2015), CC BY 4.0.
- CO2, trade, urbanization, renewable share, industry / manufacturing value added: World Bank World Development Indicators (archive vintages 2014-04, 2015-12, 2017-12, 2018-04 as noted below), CC BY 4.0.
- Environment-related technology patent counts: OECD.Stat, patents by technology (as stated in the paper).

The derived panel `data/panel71.dta` is redistributed with attribution to these sources. Code is released under the MIT License.

## How to run
From the repository root:
```
stata -e do replicate.do
stata -e do run3.do
```
(On Windows use PowerShell or the Stata GUI; Git Bash mangles `/e`.)


## Files
| File | Purpose |
|---|---|
| `replicate.do` | Builds the 71-economy × 1996–2012 balanced panel (`data/panel71.dta`) from `data/rawdata1.dta`; produces Table 1, Table 2 (with Hausman tests), Table 4 and the data behind Figs 1–3. Output: `output/results.log`, `output/table2.txt` |
| `table3.do` / `run3.do` | Hansen (1999) panel threshold model (Table 3), 500 bootstrap replications. Output: `output/table3_results.log` |
| `data/wb_manuf_share.csv` | World Bank NV.IND.MANF.ZS (manufacturing value added, % of GDP), **WDI archive vintage 2018-04**, gaps back-filled from the 2014-04 vintage (`src` column gives the source). This is the paper's Ratio_ind |
| `data/wb_manuf_share_2025vintage.csv` | Same indicator, current (2025) vintage — the earlier proxy, kept for comparison only |
| `data/panel71.dta` | Final analysis dataset |


## Variable definitions (verified item by item against the paper's Table 1)
| Paper variable | Local construction | Match with Table 1 |
|---|---|---|
| Per_CO2 | `CO2/pop/1000` (CO2 in kt, pop in millions) | exact |
| Patent | `patentcounts`; Ln(Patent) = ln(1+Patent) | exact |
| Per_GDP | **`rgdpo/pop`** (PWT 9.0; note: rgdpo, not rgdpe) | exact (H-group max 84,270.29) |
| Ratio_trade / urban / renew | `trade`, `urban`, `renewable` | exact |
| Ratio_gap | Per_GDP / max(Per_GDP) | 0.4117 × max = 34,694.078 US$, as in the paper |
| D | The 39 high-income economies of Table A1 | — |
| **Ratio_ind** | The paper says "share of the industrial sector, from CSMAR", but its Table 1 statistics match World Bank **NV.IND.MANF.ZS (manufacturing value added, % of GDP), WDI archive vintage 2017-12 / 2018-04** exactly (CSMAR's international macro database simply repackages WDI). Pulled from the WB API archive (source 57), vintage 2018-04, with gaps back-filled from vintage 2014-04. The remaining 20 cells (HKG 1996–99, ISL 1996, RUS 1996–2001, TKM 2005–12, USA 1996) are linearly interpolated/extrapolated within country in the do-file | H group identical (16.78/5.68/1.52/16.90/31.37 vs 16.73/5.69/1.52/16.91/31.37); M group min and median identical (0.65, 17.82 vs 0.65, 17.80), mean 18.5 vs 19.2, max 46.6 vs 58.98 — all residual differences come from the 20 imputed cells (the paper's 58.98 does not exist in any WDI vintage; presumably CSMAR's own imputation) |

Ratio_ind is the only variable that cannot be reproduced digit for digit (20 of 1,207 cells imputed) and is the source of the remaining small differences below. The local variable `indshare` was checked and is NV.IND.TOTL.ZS (total industry share, WDI vintage 2015-12) — it is **not** the paper's variable.

## Table 2 (fixed effects, robust SE; paper / replication)
| | Model I | Model II | Model III | Model IV |
|---|---|---|---|---|
| Ln(Patent) | −0.0134 / −0.0090 | 0.0127 / 0.0172 | | |
| Ln(Patent)×D | | −0.0660** / −0.0659** | | |
| Ln(Patent)₋₁ | | | −0.0129 / −0.0110 | 0.0156 / 0.0174 |
| Ln(Patent)₋₁×D | | | | −0.0710*** / −0.0697*** |
| Ln(Per_GDP) | 1.6228 / 1.6295 | 1.1502 / 1.1539 | 1.5959 / 1.6021 | 1.1261 / 1.1373 |
| [Ln(Per_GDP)]² | −0.0807 / −0.0812 | −0.0549 / −0.0550 | −0.0791 / −0.0795 | −0.0536 / −0.0541 |
| Ratio_trade | −0.0006 / −0.0006 | −0.0005 / −0.0005 | −0.0007 / −0.0006 | −0.0005 / −0.0004 |
| Ratio_urban | 0.0251 / 0.0250 | 0.0235 / 0.0235 | 0.0249 / 0.0250 | 0.0233 / 0.0235 |
| Ratio_ind | 0.0065 / 0.0089 | 0.0049 / 0.0081 | 0.0064 / 0.0081 | 0.0046 / 0.0070 |
| Ratio_renew | −0.0114 / −0.0114 | −0.0112 / −0.0111 | −0.0112 / −0.0112 | −0.0109 / −0.0108 |
| Constant | −8.019 / −8.096 | −5.695 / −5.792 | −7.902 / −7.974 | −5.575 / −5.700 |
| Hausman χ² | 54.47 / 53.49 | 71.84 / 70.60 | 55.32 / 55.14 | 74.92 / 74.02 |
| N | 1207 / 1207 | 1207 / 1207 | 1136 / 1136 | 1136 / 1136 |

The paper's conclusions (patents reduce emissions only in the high-income group; inverted-U EKC) are fully reproduced.

## Table 3 (Hansen 1999 panel threshold model, 500 bootstrap replications; paper / replication)
Threshold variable Ratio_gap; regime-dependent regressor Ln(Patent) (Model V) or Ln(Patent)₋₁ (Model VI).

| | Model V | Model VI |
|---|---|---|
| Threshold c | 0.4117 / **0.4104** | 0.4117 / **0.4104** |
| 95% CI | [0.4049, 0.4139] / [0.4059, 0.4120] | [0.4045, 0.4122] / [0.4051, 0.4120] |
| Ln(Patent)×I(gap≤c) | −0.0098 (0.0071) / −0.0057 (0.0071) | −0.0099 (0.0072) / −0.0080 (0.0071) |
| Ln(Patent)×I(gap>c) | −0.0283*** (0.0074) / −0.0235*** (0.0075) | −0.0277*** (0.0076) / −0.0252*** (0.0075) |
| Ln(Per_GDP) | 1.2629 / 1.2871 | 1.2800 / 1.2946 |
| [Ln(Per_GDP)]² | −0.0610 / −0.0623 | −0.0618 / −0.0625 |
| Ratio_trade | −0.0005** / −0.0005** | −0.0005** / −0.0005** |
| Ratio_urban | 0.0267*** / 0.0266*** | 0.0270*** / 0.0267*** |
| Ratio_ind | 0.0048*** / 0.0078*** | 0.0048*** / 0.0069*** |
| Ratio_renew | −0.0119*** / −0.0119*** | −0.0118*** / −0.0117*** |
| Constant | −6.477 / −6.649 | −6.559 / −6.685 |
| H0 linearity: F1 (p) | 47.75 (0.076) / 43.04 (0.119) | 43.87 (0.068) / 39.23 (0.126) |
| H0 single threshold: F2 (p) | 22.55 (0.432) / 22.01 (0.413) | 25.61 (0.268) / 24.60 (0.311) |
| N | 1207 / 1207 | 1136 / 1136 |

- Threshold estimate 0.4104 ≈ 0.4117 in the paper (34,586 vs 34,694 US$); both models give the same threshold and the double-threshold test does not reject a single threshold — consistent with the paper.
- Upper-regime coefficient significantly negative, lower regime insignificant: the conclusion is fully reproduced; control variables other than Ratio_ind match almost digit for digit.
- The linearity test F1 is slightly lower than in the paper (p ≈ 0.12 vs 0.07). Reasons: (i) the 20 imputed Ratio_ind cells; (ii) `xthreg`'s built-in bootstrap crashes randomly on these data (`bgrid()` conformability error), so `table3.do` implements the Hansen (1999) bootstrap by hand (block resampling of residuals by individual), with the F-statistic denominator S/(n(T−1)); this differs slightly from xthreg's convention (xthreg gives F1 = 45.6, p ≈ 0.07 on the same data).
- Robustness: using the local `indshare` (total industry share; 64 countries / 1,088 obs after dropping countries with missing data) gives threshold 0.4088, upper regime −0.0117 with weaker significance (p = 0.14), lower regime insignificant. The sensitivity to the definition of Ratio_ind further supports that the paper used the manufacturing share.

## Table 4 / Fig 1
Regime classification at c = 0.4117 matches the paper **exactly**: 4 economies in the upper regime (Luxembourg, Norway, Switzerland, USA), 18 in transition, 49 in the lower regime; 4 upper-regime economies before 1999, increasing year by year afterwards. Annual means (data for Figs 2 and 3) are at the end of `output/results.log`.

## Remaining differences from the paper
1. **Ratio_ind**: 20 imputed cells (HKG 1996–99, ISL 1996, RUS 1996–2001, TKM 2005–12, USA 1996) are missing in every WDI archive vintage; the values the paper used (via CSMAR) are unknown. The other 1,187 cells now match the paper's data source (WDI vintage 2018-04, NV.IND.MANF.ZS). CSMAR is subscription-only with no public API and UTK most likely does not subscribe; even with access, it would only add CSMAR's imputed values on top of the same WDI data.
   - Note: `indshare` in rawdata.dta is **not** Ratio_ind. It is NV.IND.TOTL.ZS, total industry value added (% of GDP), WDI vintage 2015-12 (China 2010 ≈ 46, Norway ≈ 39; M/H group means 33.7/29.0 vs 19.2/16.7 in the paper), with CAN, USA, ISR, ISL, HKG, IRQ, TKM missing (1,154 obs). It is the variable used in the old draft `paper.do`.
2. xthreg's built-in bootstrap crashes; the Table 3 p-values come from the hand-written bootstrap (`hthresh` program in `table3.do`).

## Note
An earlier working draft used a different specification (51 countries, logged controls, ln GDP as the threshold variable); it is not part of this package.
