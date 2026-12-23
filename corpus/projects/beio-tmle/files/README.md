# BEIO-TMLE

Replication code for the article

> **The mathematics behind targeted maximum likelihood estimation for
> epidemiological research: double robustness, Super Learner and relative
> effect measures with R and Stata**

by Miguel Ángel Luque-Fernández (Universidad de Granada).

This repository has the code and data to reproduce every result in the article.

## Contents

| File | Description |
| --- | --- |
| `tmle_analysis.R` | R analysis with the `tmle` package and Super Learner: ATE, positivity, [0,1] rescaling, risk ratio and odds ratio for a weight gain of 10 kg or more (influence functions by hand), and E-values |
| `eltmle_analysis.do` | Stata counterpart of `tmle_analysis.R` with the `eltmle` module, two Super Learner libraries and their cross-validated versions (`cvtmle`, `cvtmleglsrf`): ATE, covariate balance, positivity plot, risk ratio and odds ratio |
| `tmle_simulation.R` | Monte Carlo simulation of TMLE double robustness |
| `simulation_double_robustness.pdf` | Figure from the simulation (bias by scenario) |
| `simulation_summary.csv` | Simulation results (bias, Monte Carlo SE, coverage) |
| `tmle_simulation_binary.R` | Monte Carlo simulation of the log-scale RR and OR intervals (binary outcome) |
| `simulation_binary_summary.csv` | Results of the binary-outcome simulation |
| `nhefs.dta` | NHEFS data, complete cases (n = 1,566) |

## Data

The data are the NHEFS (NHANES I Epidemiologic Follow-up Study) cohort, public
and distributed with the `causaldata` package:

- **R:** `causaldata::nhefs_complete`, loaded from the package.
- **Stata:** `nhefs.dta`, included here with the same data (`sex`, `race`, `exercise` and
  `active` are coded from 1 instead of 0). If the file is not in the working directory,
  the script downloads the data with `causaldata`.

## Software requirements

- **R:** `tmle`, `SuperLearner`, `glmnet`, `ranger` and `causaldata` for the analysis;
  `ggplot2` and `dplyr` for the simulation (all on CRAN).
- **Stata:** `eltmle` (4.0.4 of 22 December 2026 or later, `github install migariane/eltmle`; update earlier copies), which calls R, and
  `causaldata` (`ssc install causaldata`) only if `nhefs.dta` is not available.

## Reproduce

R:

```r
source("tmle_analysis.R")   # ATE, RR, OR and E-values
```

Stata:

```stata
do eltmle_analysis.do
```

It gives the ATE, RR and OR. The `cvtmleglsrf` fits take several minutes each.

Simulation:

```r
source("tmle_simulation.R")          # ATE, double robustness
source("tmle_simulation_binary.R")   # RR and OR intervals
```

All scripts print their results and save them in `_outputs/`.

## Main result

The average treatment effect (ATE) of quitting smoking on weight change is
**3.37 kg** in R (95% CI 2.50 to 4.24). In Stata it is **3.34 kg** with the default
library (95% CI 2.38 to 4.30), **3.40 kg** with `tmleglsrf` (95% CI 2.49 to 4.30),
**3.36 kg** with the cross-validated `cvtmle` (95% CI 2.33 to 4.39) and **3.40 kg** with
`cvtmleglsrf` (95% CI 2.40 to 4.40), as in the article.
The cross-validated options split the sample at random, so the script sets `seed(1)`.

## Relative measures (RR and OR)

`tmle_analysis.R` (section 7) and `eltmle_analysis.do` (section 4) estimate the risk ratio
and the odds ratio for a binary outcome: a weight gain of 10 kg or more. The R script
also computes the influence functions of log RR and log OR by hand and builds the
95% CI on the log scale.

| Implementation | Risk if all quit | Risk if none quit | RR (95% CI) | OR (95% CI) |
| --- | --- | --- | --- | --- |
| R (`tmle`, and by hand) | 0.268 | 0.092 | 2.91 (2.31, 3.67) | 3.61 (2.72, 4.79) |
| Stata (`eltmle`, default) | 0.269 | 0.093 | 2.90 (2.27, 3.72) | 3.60 (2.65, 4.90) |
| Stata (`eltmle`, `tmleglsrf`) | 0.267 | 0.094 | 2.85 (2.29, 3.54) | 3.52 (2.70, 4.59) |
| Stata (`eltmle`, `cvtmle`) | 0.273 | 0.092 | 2.96 (2.28, 3.83) | 3.69 (2.67, 5.11) |
| Stata (`eltmle`, `cvtmleglsrf`) | 0.270 | 0.092 | 2.94 (2.27, 3.79) | 3.65 (2.65, 5.03) |

## Simulation

`tmle_simulation.R` is a Monte Carlo study (n = 1000, B = 1000)
with a true ATE of 2, computed by g-computation on 10⁶ observations. TMLE is run
under four settings: Q and g each correct, or wrong because one confounder is
dropped.

| Scenario | Bias, plug-in | Bias, IPW | Bias, TMLE | TMLE 95% coverage |
| --- | --- | --- | --- | --- |
| Q correct, g correct | 0.00 | 0.01 | 0.00 | 0.96 |
| Q correct, g misspecified | 0.00 | 0.71 | 0.00 | 0.93 |
| Q misspecified, g correct | 0.70 | 0.00 | 0.00 | 0.98 |
| Q misspecified, g misspecified | 0.70 | 0.71 | 0.71 | 0.00 |

The bias of TMLE is zero when at least one model is correct. It appears only when both
are wrong.

![Double robustness of TMLE](simulation_double_robustness.pdf)

`tmle_simulation_binary.R` (n = 1000, B = 5000) uses a binary outcome with a true RR of 2.72
and a true OR of 3.28, and checks the 95% intervals built on the log scale.

| Scenario | Bias, log RR | Coverage, RR | Bias, log OR | Coverage, OR |
| --- | --- | --- | --- | --- |
| Q correct, g correct | 0.01 | 0.94 | 0.01 | 0.95 |
| Q correct, g misspecified | 0.01 | 0.91 | 0.00 | 0.92 |
| Q misspecified, g correct | 0.01 | 0.95 | 0.01 | 0.95 |
| Q misspecified, g misspecified | 0.35 | 0.52 | 0.42 | 0.48 |

With g misspecified the estimates are nearly unbiased, but the intervals are too narrow.

## License

[MIT](LICENSE).

## Author

Miguel Ángel Luque-Fernández, [@migariane](https://github.com/migariane)
