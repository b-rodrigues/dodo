# svytmle in R and in Stata: what is the same and what differs

This document compares the R package [`svytmle`](https://github.com/ehsanx/svytmle) (v0.1.2,
branch `nuisance-weights`, commit `5534234`) with this Stata command (v0.2.1). It is based on a
line-by-line audit of both code bases, with every non-obvious behaviour run in both languages
(2026-10-12).

Classes used below:

* **intentional:** a design choice;
* **necessary:** forced by the language or its random-number generator;
* **gap:** a feature present on one side only;
* **divergence:** an unintended or undocumented difference.

## 1. What is identical

With the same folds and `learners = "SL.glm"`, the two produce the same numbers, in both nuisance
modes (`nuisance_weights = "unweighted"/"survey"` vs `nuisance(unweighted|survey)`):

| R | Stata | Identical quantities |
|---|---|---|
| `svytmle(arms = "cf")` | `svytmle` (default `estimator(tmle)`) | ATE, SE, design df, CI, PO means, RR/OR, max \|ε\| (R stores only the maximum), per-row g and influence functions |
| `svyaipw(arms = "cf")` | `svytmle, estimator(aipw)` | ATE, SE (`se_lin`), df, CI. `svyaipw` reports no PO means or RR/OR; Stata's agree with a reference built from the R package's internals |

The certification suite (`cert/`: 19 cases including the four NHANES analyses, 909 checks) gives
the following agreement:

| Cases | Agreement |
|---|---|
| Most cases | ≈ 1e-12 |
| Complete separation, where R's own `glm.fit` does not converge | ≈ 1e-10 |
| A covariate whose mean is about 10⁶ times its SD | ≈ 2.5e-9 (R's unscaled QR is the less accurate side) |

The algorithms that make this possible are replicated exactly:

* **Nuisance fits.** The Stata IRLS copies R's `glm.fit`: the same starting values, QR
  least-squares steps, convergence rule `|Δdev|/(|dev|+0.1) < 1e-8`, 25-iteration limit and
  ±30 link clamps.
* **Targeting.** The `tmle` 2.1.1 path R uses is reproduced: weights rescaled to `w/Σw·n`, a
  lower-only bound `5/(√n·log n)` on g and 1−g, Q bounded to [5e-4, 0.9995], a two-parameter
  fluctuation, and a missing ε set to 0.
* **Variance.** The design-based variance equals `survey::svymean` on a `subset()`-ed nested
  design. In Stata it also equals `svy, subpop(): mean` of the saved influence function.
* **Design df.** R's `survey::degf` rule, which is Stata 19's `dofsubpop`.

## 2. Reproducing an R analysis in Stata

Stata's and R's random-number generators differ, so **no seed gives the same folds in both
languages**. To reproduce an R fit exactly, pass R's folds to Stata with `foldvar()`. Neither R
function returns its folds:

* **`svytmle(arms = "cf")`** draws its folds first. Recreate them with
  `set.seed(s); svytmle:::make_cf_folds(strata, psu, V)` on the domain rows, in data order.
* **`svyaipw()`** draws its folds only after its single-fit SuperLearner calls, which it runs even
  for `arms = "cf"`. At one seed its folds therefore differ from `svytmle()`'s. Capture them by
  tracing `svytmle:::make_cf_folds`, as `cert/make_fixtures.R` does (`capture_folds()`).

In Stata, by contrast, `estimator(tmle)` and `estimator(aipw)` use **identical folds** under the
same `seed()`. A TMLE-AIPW difference in Stata therefore isolates the method, whereas the same
difference in R also contains fold-draw noise.

## 3. Summary of differences

| # | Area | R | Stata | Class |
|---|---|---|---|---|
| D1 | Learners | Any SuperLearner library; default `SL.glm + SL.earth + SL.glmnet` | Main-terms logit only; flexibility through factor-variable notation | gap |
| D2 | Arms | `cf` plus comparison arms `fa`, `pa`, `na`, `cv` | `cf` only | gap |
| D3 | AIPW | `svyaipw`: SF and CF arms, JKn replicate SE, ATE only | `estimator(aipw)`: CF only, plus PO means, `e(V)`, RR/OR and the saved IF | gap / Stata extension |
| D4 | AIPW folds | Differ from `svytmle`'s at the same seed | Same folds as TMLE | intentional |
| D5 | Outcome | `family = "gaussian"` available | Binary only | gap |
| D6 | Variance | Linearization or replicate weights | Linearization only (replicate `svyset` → note, or r(459) without PSU/strata) | gap |
| D7 | Multiple imputation | `svytmle_mi()`; seed `s + 1000k` per imputation, so folds differ across imputations | `mi estimate:`; `seed()` gives identical folds in every imputation (see §4.3) | intentional / reporting divergence |
| D8 | Relative effects | `riskratio()`/`oddsratio()` on demand; `delta_rr_or()` | Always stored in `e(rr)`, `e(or)`; `rr`/`or` options display them | intentional |
| D9 | PO means | Point values only | `e(b)` = (ATE, POmean1, POmean0) with full `e(V)` | intentional |
| D10 | Extra tools | `deff()`, `overlap()`, benchmarks, simulation DGP | None | gap |
| D11 | Methods | print/summary/confint/tidy/glance | Replay, `lincom`, `nlcom` (use `df(e(df_r))`), `test` (unadjusted F), `mi estimate`; `predict`/`margins` refused | necessary |
| D12 | RNG | `sample()` | Mata `jumble()` (mt64 by default) | necessary |
| D13 | Fold order | Depends on data row order (first appearance) | Invariant to row order, except `svyset _n` designs | divergence (R; fixable) / intentional (Stata) |
| D14–16 | Reproducibility | User calls `set.seed()`; folds and RNG state not stored | `seed()`, `e(rngstate)`/`e(rng)`, `generate()` saves folds, `foldvar()` injects them | gap in R |
| D20 | Nested PSU ids | Needs `svydesign(..., nest = TRUE)` | Always nested by (stratum, PSU) | intentional |
| D21–22 | FPC, stages, PPS, calibration | Warn and ignore FPC/later stages; stop for PPS and calibrated designs | Notes for FPC/later stages/`dof()`; stop for `poststrata()`/`postweight()`; cannot declare PPS | intentional |
| D23 | Subsetting | Rejects a `subset()`-ed design | Rejects `if`/`in` (r(101)); domains via `subpop()` | intentional |
| D24 | Missing design variables | `svydesign` stops | r(416), unless `subpop()` excludes those rows; excluded rows are dropped from the design with a note | intentional |
| D25 | Weights | Unweighted designs run with a warning; negative weights fail late, inside `tmle()` | pweight required (r(101)); negative weights r(402) | intentional |
| D26 | Zero weights | Fails inside `tmle()`'s optional WeightedROC call (zero-weight arm or domain) | Clear errors (r(459)/r(2000)); zero-weight rows otherwise handled as in R | intentional |
| D28 | Single-PSU domain strata | Warns only in survey mode | Warns in both modes, by cause | intentional |
| D29 | Lonely-PSU options | SE follows survey's global `options()` | Fixed; equals R's default-option SE | divergence (R global state) |
| D30 | df floor | `results$df` raw; CIs use `max(1, df)` | `e(df_r)` = max(1, df); `e(df_design)` raw; header shows the raw df | intentional |
| D31 | Domain spec | `subset` formula/logical; NA → error; numeric 0/1 → error | `subpop([var] [if])`; var 0 = out, non-0 = in, missing → error; **`if` follows Stata's missing-value rules** (as `svy, subpop()`) | divergence for `if` |
| D32 | Y/A coding | Numeric 0/1, logical, or two-level factor | Numeric 0/1 only | necessary |
| D33 | Constant A or Y | Constant A: **returns an estimate with a CI** (only generic glm warnings); constant Y: late error | r(459) for both | intentional |
| D34 | Covariates | `model.matrix`: ordered factors get polynomial contrasts; formula reduced to variable names; ≥ 2 columns; duplicates error; single-level factor errors; reserved names | Factor-variable notation honoured (interactions, polynomials); ≥ 1 column; duplicates dropped; single-level factors kept as constants | divergence / intentional |
| D35 | All-zero training outcome/treatment | SuperLearner predicts exactly 0 | Predicts a tiny positive value; identical after clipping | necessary |
| D37 | Near-collinearity | Keeps a column down to a residual-variance share of about 1e-22 (`glm.fit` QR norm tolerance 1e-11) | Drops near-collinear columns at a residual-variance share of about 1e-9 | divergence |
| D38 | Non-convergence | Raw `glm.fit` warnings | Counted in `e(n_nonconv)`, one warning | intentional |
| D41 | RR/OR clamp | Clamps a PO mean outside (1e-6, 1−1e-6) to that range silently | RR/OR stored as missing, `e(rr_clamped)` = 1, note | intentional |
| D44–45 | Diagnostics | ε (max), g range, V_eff | ε0, ε1, g range, V_eff, tmle bound and how often it binds, non-convergence, dropped-column notes, fold balance (`e(fold_exact)`, `e(n_uneven)`, `e(fold_psu)`), `strictfolds` | Stata extension |
| D46 | Errors | Several degenerate inputs fail deep inside `tmle`/SuperLearner, or run silently | Validated up front with specific messages | intentional |

D-numbers are stable identifiers (`dev/SPEC.md` cites D37). The missing numbers (D17–19, D27,
D36, D39–40, D42–43, D47–49) were also checked and found identical in substance or cosmetic, so
they are not listed.

## 4. Notes on the differences that matter in practice

### 4.1 Learners and arms (D1, D2, D5, D6)

The R package's published NHANES results use a SuperLearner library, so they cannot be reproduced
in Stata. Only `learners = "SL.glm"` is reproducible. R's comparison arms (single-fit FA/PA, NA,
internal-CV), Gaussian outcomes and replicate-weight variance are not ported. A learner hook
(e.g. `lassologit`, `rforest` on Stata 15; `pystacked` on 16+), a no-cross-fit option and a
continuous outcome are the natural next ports.

### 4.2 Domains (D23, D24, D31)

Both subset the design, not the data, and both refuse to drop observations silently inside a
domain. Two edge cases differ:

* **A missing value in the domain definition.** R errors on NA in `subset`; Stata errors on a
  missing value of the `subpop()` variable. But a `subpop(if exp)` expression follows Stata's own
  rules, so `subpop(if bmi >= 25)` includes rows with missing `bmi`, because missing is +∞. This
  is exactly what `svy, subpop()` does. Write `subpop(if bmi >= 25 & !missing(bmi))`.
* **Missing design variables.** Rows with a missing weight, PSU or stratum make R's
  `svydesign()` stop. Stata stops too (r(416)) unless `subpop()` excludes those rows; excluded
  rows are dropped from the design with a note. Without `subpop()` the domain is every row, so
  any missing design value is an error.

### 4.3 Multiple imputation (D7)

`mi estimate: svytmle ..., seed(s)` resets the same seed in each imputation, so all imputations
use the same folds (when the design and domain do not change). R's `svytmle_mi(seed = s)` uses a
different seed per imputation, so its between-imputation variance also contains fold-split
variability.

Both are defensible: Stata's conditions on one split, R's averages over splits. Pooled SEs and df
therefore differ. Omit `seed()` under `mi estimate` to get different folds per imputation, as in R.

The reported fraction of missing information also differs:

* R uses mice's formula `(r + 2/(ν+3))/(r+1)`;
* Stata uses its own small-sample formula.

The pooled estimates, SEs and df agree when the folds are the same.

### 4.4 Numerical edges (D35, D37, D38)

* **Near-collinear covariates.** Stata drops a covariate column whose residual variance, after
  the other columns, is below about 1e-9 of its own. R keeps it down to about 1e-22 and fits a
  numerically unstable direction. Exactly collinear columns are dropped the same way in both (the
  later column).
* **Separation.** Both return the 25th-iteration fit. Stata reports the count in `e(n_nonconv)`.

### 4.5 Relative effects (D8, D9, D41)

The risk and odds ratios use the same delta method on the 2×2 design covariance of (ψ1, ψ0). When
a potential-outcome mean lies outside (1e-6, 1−1e-6), R clamps it and reports a ratio, which can
be enormous (e.g. RR 561,433). Stata reports missing and sets `e(rr_clamped)`. This can happen
with AIPW, whose means are not bounded, or with a degenerate fit.

### 4.6 Errors versus silent results (D25, D26, D33, D46)

| Situation | R | Stata |
|---|---|---|
| One domain PSU in every stratum | "group length is 0 but data length > 0" | r(459), clear message |
| Zero-weight treatment arm | "only one label value" (inside tmle/WeightedROC) | r(459) |
| All-zero domain weights | "label %in% c(-1, 1) are not all TRUE" | r(2000) |
| Constant Y in the domain | "Argument mu must be a nonempty numeric vector" | r(459) |
| Constant A in the domain | **returns an estimate with a CI** (only generic glm warnings) | r(459) |
| `cf_folds = 1` | silently uses 2 | r(198) |
| Negative weight | late glm error | r(402) |

## 5. Stata-only features

* `estimator(aipw)` on shared folds, with PO means, `e(V)` and RR/OR.
* Fold-balance diagnostics and the opt-in `strictfolds` (V must divide every stratum's domain PSU
  count, never reduced). These follow the theory's balance condition, under which the total
  imbalance must be small relative to √m. R's documentation states that condition as guaranteed,
  which it is not.
* `foldvar()`, `e(rngstate)`, `generate()` (folds, nuisances, targeted values, influence
  function).
* Up-front validation and diagnostics (see §4.6).

## 6. R-only features

* SuperLearner libraries, including `SL.earth.w` for survey mode.
* Comparison arms `fa`, `pa`, `na` and `cv`; AIPW-SF; and the JKn replicate SE.
* `family = "gaussian"`.
* Replicate-weight variance.
* `svytmle_mi()`.
* `deff()` and `overlap()`.
* Variance-method and compute benchmarks, and the simulation DGP.
