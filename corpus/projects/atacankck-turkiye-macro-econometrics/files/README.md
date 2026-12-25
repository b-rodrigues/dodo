# Türkiye Macro-Econometrics: Phillips Curve & Aggregate Production

Two reproducible empirical macroeconometric studies on the Turkish economy implemented in **Stata 17+**, bundled with their exact input datasets (`.dta`, `.xlsx`, and exported `.csv`), regression scripts, and diagnostic charts.

---

## Study 1: Short-Run Phillips Curve, Serial Correlation & the 2018 Regime Break (`phillips-curve/`)

**Sample:** Monthly Jan 2015 – Dec 2019 ($N = 60$; Dec 2014 retained for first-differencing).  
**Question:** Why does a naive level regression of Turkish CPI inflation on unemployment produce a counter-theoretical *positive* slope (`+1.8868`), and what changes when accounting for AR(1) persistence, outcome specification, and the 2018 FX/inflation shock?

### Key Findings (Distinguishing Outcome, Estimator & Inference)

| Specification | Dependent Variable | Unemployment Coef. | Std. Error | p-value | Serial Correlation / Note |
|---|---|---:|---:|---:|---|
| Level OLS | Annual CPI (`inflation`) | `+1.8868` | `0.3949` | `0.00001` | Extreme AR(1) persistence (`DW = 0.159`, `ρ̂ ≈ 0.921`, `BG(1) = 50.45`) |
| Newey–West HAC (lag 1) | Annual CPI (`inflation`) | `+1.8868` | `0.4821` | `0.00024` | Point estimate unchanged; SE widens +22% |
| Newey–West HAC (lag 3) | Annual CPI (`inflation`) | `+1.8868` | `0.6195` | `0.00349` | SE widens +57% |
| Newey–West HAC (lag 6) | Annual CPI (`inflation`) | `+1.8868` | `0.6820` | `0.00759` | SE widens +73% (bandwidth sensitivity in small $N$) |
| Two-Step Prais–Winsten FGLS | Quasi-differenced CPI | `+0.8166` | `0.7116` | `0.2558` | Verified manually to `< 1e-10` against built-in `prais`; slope loses significance |
| Differenced Outcome OLS | Monthly change `Δ(inflation)` | `-0.2364` | `0.1520` | `0.1253` | Slope flips negative (`DW = 1.407`); changes economic meaning to *acceleration* |

**2018 Inflation Shock Structural Stability (Newey–West HAC, lag 3):**
- **August 2018 split:** `F(2, 56) = 21.81` (`p = 9.88e-08`) — Reject stability
- **September 2018 split (main residual jump):** `F(2, 56) = 62.16` (`p = 6.03e-15`) — Reject stability (classical Chow `F = 24.01`; pre-split slope `+0.403` vs. post-split `-3.697`)
- **December 2018 split:** `F(2, 56) = 0.38` (`p = 0.6882`) — Fail to reject *(illustrating sensitivity to visually selected break dates)*

![Phillips Curve Residuals](phillips-curve/outputs/phillips_residuals.png)
![Phillips Curve 2018 Regime Shift](phillips-curve/outputs/phillips_stability_2018.png)

---

## Study 2: Aggregate Cobb–Douglas Production Function (`cobb-douglas/`)

**Sample:** Annual **1985–2019 ($N = 35$ complete cases)**. Although the raw IMF/FRED workbooks cover 1960–2019, IMF capital components (`kgov_rppp`, `kpriv_rppp`, `kppp_rppp`) for Türkiye begin in 1985, pinning complete-case estimation in both labor models to 1985–2019.  
**Data Sources:** IMF Investment and Capital Stock Dataset (2021) + FRED / Penn World Table series `EMPENGTRA148NRUG` (employment headcount, `L1`) and `AVHWPETRA065NRUG` (average annual hours, yielding total hours `L2 = L1 × hours`).

### Key Findings (Levels vs. Structural Dummies vs. Trend & Growth-Rate Robustness)

| Model | Labor Input | `β_L` (SE) | `β_K` (SE) | Key Controls / Notes | $N$ | $R^2$ |
|---|---|---:|---:|---|---:|---:|
| **M1 Baseline** | Headcount `ln(L1)` | `0.4952` (`0.2142`) | `0.8590` (`0.1036`) | Rejects CRS (`F(1,32) = 9.69, p = 0.0039`; sum `1.354`) | 35 | `0.9908` |
| **M1 + Dummies** | Headcount `ln(L1)` | `0.6534` (`0.2500`) | `0.7279` (`0.1449`) | `post2001 = +5.32%` (`p=0.130`), `crisis = -5.80%` (`p=0.025`) | 35 | `0.9934` |
| **M1 + Time Trend** | Headcount `ln(L1)` | `0.5450` (`0.2072`) | `0.4652` (`0.1581`) | **`β_L + β_K = 1.010`** — adding `year` (`+1.48%/yr, p=0.020`) restores CRS! | 35 | `0.9915` |
| **M2 Baseline** | Total Hours `ln(L2)` | `0.4472` (`0.2437`) | `0.8988` (`0.1085`) | Rejects CRS (`F(1,32) = 6.26, p = 0.0177`; sum `1.346`) | 35 | `0.9903` |
| **M2 + Dummies** | Total Hours `ln(L2)` | `0.4658` (`0.2331`) | `0.8718` (`0.1176`) | `post2001 = +1.64%` (`p=0.571`), `crisis = -7.33%` (`p=0.005`) | 35 | `0.9928` |
| **M1 First-Diff (Growth)** | `Δln(L1)` | `0.1213` (`0.2024`) | `-0.5106` (`0.3979`) | Short-run annual growth is dominated by macro crises (`-11.2%`, `p < 1e-13`) | 34 | `0.5316` |

**Econometric Takeaway:**
1. Without a secular time trend, shared TFP/capital trends inflate `ln(K)` (`0.859`) and produce apparent increasing returns (`β_L + β_K = 1.35`). Controlling for a linear trend immediately brings elasticities (`0.545 + 0.465 = 1.010`) back in line with textbook Constant Returns to Scale.
2. Unconstrained full slope interactions (`post × inputs`, `crisis × inputs` on only 3 crisis years: 1994, 2001, 2009) produce extreme, economically implausible crisis elasticities due to small-sample multicollinearity/overfitting—demonstrated explicitly in the script.

![Turkiye Output Capital Labor Time Series](cobb-douglas/outputs/time_series_turkiye.png)
![Turkiye Inputs vs Output Scatter](cobb-douglas/outputs/scatter_inputs_output.png)

---

## Repository Layout & Reproduction

```text
turkiye-macro-econometrics/
├── phillips-curve/
│   ├── data/        # turkiye_phillips.dta + clean CSV export
│   ├── scripts/     # turkiye_phillips_analysis.do
│   └── outputs/     # phillips_residuals.png, phillips_stability_2018.png
└── cobb-douglas/
    ├── data/        # IMF ICSD 2021 + FRED/PWT labor workbooks + merged 1985-2019 CSV
    ├── scripts/     # turkiye_cobb_douglas_analysis.do
    └── outputs/     # time_series_turkiye.png, scatter_inputs_output.png
```

Run from each study directory in Stata 17+ (tested on StataMP 19):
```bash
cd phillips-curve && stata-mp -b do scripts/turkiye_phillips_analysis.do
cd ../cobb-douglas && stata-mp -b do scripts/turkiye_cobb_douglas_analysis.do
```

---

## Origin & Contribution Note
Originally developed as empirical coursework studies for **ECON 301 (Econometrics)** at Bilkent University, then refactored into standalone, reproducible scripts with additional robustness extensions (time-trend and first-difference growth regressions, nearby-date HAC break sensitivity, and clean CSV exports). AI coding assistants were used for code refactoring and documentation polish; all econometric specifications, tests, and reported numbers were executed and independently verified in StataMP.
