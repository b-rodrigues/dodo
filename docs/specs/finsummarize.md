# Command spec: `finsummarize`

- **Manual reference:** <https://www.stata.com/manuals/finfinsummarize.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class` (also posts to `e()` when `detail post` is specified)

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `finsummarize varlist [if] [in] [weight] [, options]` |
| Abbreviations | `finsummarize` |
| Prefixes | `collect`, `quietly`, `noisily`, `capture` |
| Inputs | Active `tsset` dataset; numeric `varlist` (time-series ops allowed); optional `if`/`in`; `aweights`/`fweights` |
| Options | `rfrate(varname)`, `benchmark(varname[, adjust])`, `statistics(stats)`, `detail`, `nodfk`, `post`, `vce(robust \| cluster clustvar \| hac kernel [# \| opt [#]])`, `novarlabel`, `coeflegend` |
| Data effects | None |
| Printed output | Header (`Number of obs`, `Sample`), summary table of `Mean`, `Std. dev.`, and requested stats (`sharpe`, `treynor`, `jensen`, `beta`); under `detail`, coefficient-style table with SE, `z`, `P>|z|`, and CI per asset; adjustment notes |
| Returned results | Basic: `r(N)`, `r(adjust)`, `r(stats)`, `r(rfrate)`, `r(benchmark)`, `r(wtype)`, `r(wexp)`, `r(table)`. Detail: `r(adjust)`, `r(N_clust)`, `r(hac_lag)`, `r(rfrate)`, `r(benchmark)`, `r(wtype)`, `r(wexp)`, `r(vce)`, `r(vcetype)`, `r(clustvar)`, `r(hac_kernel)`, `r(nodfk)`, `r(b)`, `r(V)`. Post: `e(b)`, `e(V)`, `e(properties) = "b V"` |
| Errors | Missing `tsset` (`r(459)`), unknown statistic (`r(198)`), invalid `vce()` (`r(198)`), `post`/`nodfk`/`vce()`/`coeflegend` without `detail` (`r(198)`), insufficient observations (`r(2000)`/`r(2001)`) |
| Edge cases | Missing benchmark restricts default statistics to `mean`, `sd`, `sharpe`; constant risk-free rate vs time-varying risk-free rate; zero beta yields missing Treynor index; `nodfk` switches variance scaling from $N/(N-1)$ to $1$ |

## Detailed semantics

- Sample is complete-case across `varlist`, `rfrate()`, `benchmark()`, and optional cluster/weight variables.
- Let $r_{it}$ be asset return, $r_{ft}$ the risk-free rate (0 if omitted), $e_{it} = r_{it} - r_{ft}$, and $x_t$ the benchmark return ($b_t - r_{ft}$ if `adjust`, else $b_t$):
  - Mean $\mu_i$ and standard deviation $\sigma_i$ (using divisor $N-1$ by default, or $N$ under `nodfk` in `detail` mode).
  - Sharpe ratio: $\mu_{e,i} / \sigma_{e,i}$.
  - Jensen's alpha $\alpha_i$ and market beta $\beta_i$: OLS intercept and slope of $e_{it}$ on $1, x_t$.
  - Treynor index: $\mu_{e,i} / \beta_i$.
- `statistics()` filters among `sharpe`, `treynor`, `jensen`, `beta`; `mean` and `sd` are always included.
- `detail` stacks all assets' parameters and computes joint covariance via GMM influence functions:
  - $\psi_{\mu,t} = y_t - \mu$, $\psi_{\sigma,t} = (c_{\text{df}}(y_t-\mu)^2 - \sigma^2)/(2\sigma)$ where $c_{\text{df}} = N/(N-1)$ (or $1$ with `nodfk`).
  - $\psi_{S,t} = (\psi_{\mu_e,t} - S \psi_{\sigma_e,t})/\sigma_e$.
  - $(\psi_{\alpha,t}, \psi_{\beta,t})' = (X'X/N)^{-1} [1, x_t]' (e_{it} - \alpha - \beta x_t)$.
  - $\psi_{T,t} = (\psi_{\mu_e,t} - T \psi_{\beta,t})/\beta$.
  - Default/`vce(robust)` uses HC0 GMM $V = N^{-2}\Psi'\Psi$ (no small-sample multiplier).
  - `vce(cluster c)` sums $\psi_t$ within each cluster before forming the outer product.
  - `vce(hac kernel [# | opt [#]])` supports `bartlett`/`nwest`, `parzen`/`gallant`, and `quadraticspectral`/`andrews`, defaulting to lag $N-2$ or Newey–West (1994) optimal lag selection with `opt`.
- `post` exposes `e(b)` and `e(V)` with equation names `<asset>:<stat>` so `test`, `testnl`, `lincom`, and `nlcom` operate directly on the summary statistics.

## Returned results contract

See Summary table above for all `r()` and `e()` scalars, macros, and matrices.

## Verification test cases

Maintained in `tests/r/manual-fin/test-008-finsummarize.R`:
1. Examples 1–4 on `finex.dta` (basic, with `rfrate()` and `benchmark(..., adjust)`, `statistics()`, and `detail`).
2. `detail post` with `test`/`lincom`/`nlcom`, `nodfk`, `novarlabel`, `vce(cluster)`, `vce(hac nwest 4)`, `coeflegend`, weights, and independent R GMM oracle verification.
