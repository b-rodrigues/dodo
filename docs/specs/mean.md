# Command spec: `mean`

- **Manual reference:** <https://www.stata.com/manuals/rmean.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `mean varlist [if] [in] [weight] [, options]` |
| Abbreviations | `mean` (no shorter abbreviation) |
| Prefixes | `by`, `bysort`, `quietly`, `noisily`, `capture`, `svy` |
| Inputs | Active dataset, one or more numeric variables in `varlist`, optional `if`/`in` qualifiers, optional `fweight`, `aweight`, `pweight`, or `iweight` |
| Options | `over(varlist)`, `vce(analytic\|cluster clustvar)`, `cluster(clustvar)`, `level(#)`, `noheader` |
| Data effects | None (read-only; preserves dataset and sort order) |
| Printed output | Estimation header (number of obs, optional cluster count) and coefficient table showing estimated means, standard errors, and confidence intervals |
| Returned results | `e(N)`, `e(df_r)`, `e(rank)`, `e(k_eq)`, `e(N_over)`, `e(N_clust)`, `e(cmd)`, `e(cmdline)`, `e(varlist)`, `e(over)`, `e(vce)`, `e(vcetype)`, `e(clustvar)`, `e(title)`, `e(properties)`, `e(wtype)`, `e(wexp)`, `e(b)`, `e(V)`, `e(sd)`, `e(_N)`, `e(sample)` |
| Errors | No dataset (`r(2000)`), unknown variable (`r(111)`), string variable in `varlist` (`r(109)`), no valid observations (`r(2000)`), invalid weight (`r(101)`/`r(401)`/`r(402)`), invalid option (`r(198)`) |
| Edge cases | Listwise deletion across all variables in `varlist` (and `over()` / weight / cluster variables); extended missings `.a`–`.z` excluded; single-observation subpopulation yields `0` variance with finite mean |

## Detailed semantics

- **Sample selection (listwise deletion):** By default, `mean` evaluates all variables in `varlist` on the common non-missing estimation sample (`if`/`in` satisfied, every variable in `varlist`, `over()`, weight expression, and cluster variable non-missing, and positive weight). The selected indicator is saved as `e(sample)`.
- **Point estimates and `over()` ordering:**
  - Without `over()`: estimates the (weighted) sample mean $\hat{\mu}_j = \sum_i w_i x_{ij} / \sum_i w_i$ for each variable $j = 1, \dots, k$.
  - With `over(over_vars)`: partitions the estimation sample into sorted distinct combinations of `over_vars` ($g = 1, \dots, G$). Parameters in `e(b)` and `e(V)` follow Stata's variable-major, group-minor ordering: equations are named `c.<var>` (or `<var>`) and column names are the `over()` factor levels (`<level>.<overvar>` or combined levels).
- **Variance estimation (`e(V)`):**
  - **Analytic (`vce(analytic)`, default):** Computes the full joint $p \times p$ sample covariance matrix of the mean estimators (including cross-variable covariances within each `over()` group, zero across distinct groups). For unweighted or `fweight` data with effective count $N_g$, $\widehat{\mathrm{Cov}}(\hat{\mu}_{g,a}, \hat{\mu}_{g,b}) = \frac{1}{N_g (N_g - 1)} \sum_{i \in g} w_i (x_{ia} - \hat{\mu}_{g,a})(x_{ib} - \hat{\mu}_{g,b})$. For `pweight` (or `vce(cluster)`), uses the Taylor-linearized sandwich variance over observations or clusters with finite-sample adjustment $M / (M - 1)$ and `e(df_r) = M - 1` (or $N_{\text{obs}} - 1$ for analytic).
  - **Clustered (`vce(cluster clustvar)` / `cluster(clustvar)`):** Aggregates per-observation influence scores within each cluster before forming the sandwich covariance; sets `e(N_clust)`, `e(clustvar)`, `e(vce) = "cluster"`, `e(vcetype) = "Robust"`, and `e(df_r) = N_clust - 1`.
- **Currently unsupported options in Dodo:** `subpop()`, `stdize()`, `stdweight()`, `nostdrescale`, `nolabel`, `noemptycells`, `vce(bootstrap|jackknife)` (note: `bootstrap:` prefix works externally), and `cformat`/`pformat`/`sformat`. Unknown options fail with `r(198)`.

## Returned results contract

- **Scalars:** `e(N)` (effective estimation sample size), `e(df_r)` (residual degrees of freedom), `e(rank)` (parameter count), `e(k_eq)` (equation count), `e(N_over)` (number of `over()` groups, when `over()` is specified), `e(N_clust)` (cluster count, when clustered).
- **Macros:** `e(cmd)` (`"mean"`), `e(cmdline)`, `e(varlist)`, `e(over)` (when `over()` is specified), `e(vce)`, `e(vcetype)` (`"Robust"` when clustered), `e(clustvar)` (when clustered), `e(title)` (`"Mean estimation"`), `e(properties)` (`"b V"`), `e(wtype)` and `e(wexp)` (when weighted).
- **Matrices:** `e(b)` ($1 \times p$ row vector of estimated means), `e(V)` ($p \times p$ joint variance-covariance matrix), `e(sd)` ($1 \times p$ standard deviations), `e(_N)` ($1 \times p$ per-cell counts).
- **Functions:** `e(sample)` marks observations included in the estimation sample.

## Verification test cases

1. `basic` — multi-variable `mean`, verifying `e(b)`, full covariance `e(V)`, `e(sd)`, `e(_N)`, `e(N)`, `e(df_r)`, and `e(sample)`.
2. `over-and-weights` — `mean x1 x2 [fw=w], over(grp)` and `vce(cluster id)`, checking variable-major/group-minor `e(b)`/`e(V)` stripes and exact agreement with R analytical covariances.
3. `oaxaca-integration` — end-to-end execution of unmodified Ben Jann `oaxaca.ado` (which calls `mean ..., over()` to form regressor-mean covariance matrices for Blinder–Oaxaca Delta-method standard errors), verified to 10 decimal digits against R.
