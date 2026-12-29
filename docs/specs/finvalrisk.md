# Command spec: `finvalrisk`

- **Manual reference:** <https://www.stata.com/manuals/finfinvalrisk.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `finvalrisk varlist [if] [in] [, options]` |
| Prefixes | `collect`, `quietly`, `noisily`, `capture` |
| Inputs | Active `tsset` dataset; numeric `varlist` of return series; optional `if`/`in` |
| Options | `percentiles(numlist)`, `levels(numlist)`, `altdef`, `model(arima[, opts] \| ewma [#][, noconstant] \| arch[, opts])`, `novarlabel` |
| Data effects | None |
| Printed output | Optional progress message (`Fitting <MODEL> models ...`), header (`Value-at-risk percentiles`, `Model`, `Error family`, optional `Shape parameter`, `Number of obs`, `Sample`), table grouped by percentile with `Empirical`, `Normal`, and optional `<MODEL> historical` / `<MODEL> one step` columns, and one-step-ahead period note |
| Returned results | `r(N)`, `r(tmin)`, `r(tmax)`, `r(shape)` (for `ewma` and `arch` with `t`/`ged`), `r(altdef)`, `r(model)`, `r(modelopts)`, `r(tmins)`, `r(tmaxs)`, `r(percentiles)`, `r(levels)`, `r(table)` |
| Errors | Missing `tsset` (`r(459)`), combining `percentiles()` and `levels()` (`r(198)`), percentile/level outside $(0, 100)$ (`r(198)`), unknown model (`r(198)`), insufficient observations (`r(2000)`/`r(2001)`) |
| Edge cases | `levels(L)` maps to percentile $100 - L$; default is `percentiles(5)`; `altdef` matches `pctile, altdef`; fixed vs estimated shape parameter averaged across assets for display |

## Detailed semantics

- Historical quantiles:
  - Default: let $P = Tp/100$, $i = \lfloor P \rfloor$. If $i = P$ (and $1 \le i < T$), return $(x_{(i)} + x_{(i+1)})/2$; else return $x_{(i+1)}$.
  - `altdef`: let $u = (T+1)p/100$, $i = \lfloor u \rfloor$, $h = u - i$; return $(1-h)x_{(i)} + h x_{(i+1)}$ clamped to $[x_{(1)}, x_{(T)}]$.
- Normal quantiles: $\hat\mu + \hat\sigma \Phi^{-1}(p/100)$ with sample SD divisor $N-1$.
- Model-based quantiles produce two columns per asset: the mean of the in-sample period-by-period VaR series and the one-step-ahead forecast VaR at $t_{\max} + \Delta$.
  - `model(arima[, arima_options])`: fits Gaussian ML ARIMA per series, uses conditional mean $\hat\mu_t$, innovation SD $\hat\sigma$, and normal quantile $\Phi^{-1}(p/100)$.
  - `model(ewma [#][, noconstant])`: variance recursion $\sigma_t^2 = \omega + \lambda\sigma_{t-1}^2 + (1-\lambda)e_{t-1}^2$ with $e_t = y_t - \mu$, $s_0 = \overline{e^2}$, $\sigma_1^2 = \omega + s_0$; $\lambda$ fixed if `#` given, else estimated in $(0,1)$; $\omega = 0$ under `noconstant`. Uses normal quantile.
  - `model(arch[, arch_options])`: fits conditional ML ARCH/GARCH per series with `normal`, `t [df]`, or `ged [nu]` errors, using standardized quantiles of the corresponding distribution.

## Returned results contract

- Scalars: `r(N)`, `r(tmin)`, `r(tmax)`, `r(altdef)`, and `r(shape)` (when `ewma`, `arch` with `t`, or `arch` with `ged`).
- Macros: `r(model)`, `r(modelopts)`, `r(tmins)`, `r(tmaxs)`, `r(percentiles)`, `r(levels)`.
- Matrices: `r(table)` containing empirical, normal, and (when model given) model historical & one-step VaR values.

## Verification test cases

Maintained in `tests/r/manual-fin/test-009-finvalrisk.R`:
1. Examples 1–8 on `finex.dta` (historical histogram, normal histogram, default VaR, multiple assets & percentiles, `arima`, `ewma 0.95`, `arch`, `arch` GED estimated, `arch` GED fixed 1.2).
2. `levels()`, `altdef`, `novarlabel`, `ewma` estimated/`noconstant`, `arch` Student-$t$, error checks, and independent R oracles (`stats::arima`, EWMA, ARCH Normal/GED/t).
