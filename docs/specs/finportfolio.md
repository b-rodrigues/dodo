# Command spec: `finportfolio`

- **Manual reference:** <https://www.stata.com/manuals/finfinportfolio.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `finportfolio method varlist [if] [in] [, options]` |
| Abbreviations | `finportfolio` |
| Prefixes | `collect`, `quietly`, `noisily`, `capture` |
| Inputs | Active `tsset` dataset; `method` in `{minvariance, maxsharpe, equal, fixed}`; numeric `varlist` of returns; optional `if`/`in` |
| Options | `rfrate(varname)`, `generate(varname[, label("text") replace])`, `novarlabel`, `sort(ascending \| descending \| alphabetical)`, `target(#)`, `noshort`, `gamma(#)`, `at(wspec)`, maximize options (`nolog`, `iterate(#)`, `tolerance(#)`, etc.) |
| Data effects | None unless `generate()` creates/replaces a `double` portfolio return series |
| Printed output | Optional barrier-optimization iteration log (`noshort`), portfolio title, short-selling status, observation count, formatted sample span, weight table, and portfolio return / std. dev. / risk-free rate / Sharpe ratio summary |
| Returned results | `r(N)`, `r(rfrate)`, `r(target)`, `r(short)`, `r(tmin)`, `r(tmax)`, `r(return)`, `r(var)`, `r(sharpe)`, `r(gamma)`, `r(converged)`, `r(newvar)`, `r(method)`, `r(b)` |
| Errors | Missing `tsset` (`r(459)`), unknown method (`r(198)`), missing `at()` for `fixed` (`r(198)`), fixed weights not summing to 1 (`r(198)`), infeasible `target()` with `noshort` (`r(498)`), insufficient observations (`r(2000)`/`r(2001)`), target var exists without `replace` (`r(110)`) |
| Edge cases | Complete-case listwise deletion across `varlist` and `rfrate()`; sorting by weight or label; `at(matname, copy)` positional copy vs column-name matching; `at(var=# ...)` setting omitted assets to 0 |

## Detailed semantics

- Sample mean $\mu$ and sample covariance $\Sigma$ use divisor $N-1$ over complete-case observations in `if`/`in`.
- When `rfrate(varname)` is given, excess returns $R_e = R - r_f \mathbf{1}'$ give $\mu_e, \Sigma_e$, and $\bar r_f = \text{mean}(r_f)$. Summary output reports raw portfolio return $w'\mu$, raw portfolio standard deviation $\sqrt{w'\Sigma w}$, risk-free rate $\bar r_f$, and excess Sharpe ratio $(w'\mu_e)/\sqrt{w'\Sigma_e w}$.
- Methods:
  - `equal`: $w_i = 1/K$.
  - `fixed`: accepts `at(matname[, copy])`, `at(# # ...)`, or `at(var=# ...)`; weights must sum to 1 within tolerance.
  - `minvariance` (unconstrained): solves the KKT linear system minimizing $w'\Sigma w$ subject to $\mathbf{1}'w = 1$ and optional $\mu'w = r^*$.
  - `minvariance, noshort`: minimizes $w'\Sigma w - \gamma \sum_i \ln(w_i)$ (no $1/2$ factor) subject to $\mathbf{1}'w = 1$, optional $\mu'w = r^*$, and $w_i > 0$. Default $\gamma = 0.0001 r^*$ when `target()` is given, else $0.0001 (\min\mu + \max\mu)/2$. Target return must lie strictly inside $(\min\mu, \max\mu)$ for feasibility.
  - `maxsharpe` (unconstrained): $z = \Sigma_e^{-1}\mu_e$, $w = z / (\mathbf{1}'z)$.
  - `maxsharpe, noshort`: maximizes $(w'\mu_e)/\sqrt{w'\Sigma_e w} + \gamma \sum_i \ln(w_i)$ subject to $\mathbf{1}'w = 1$ and $w_i > 0$, with default $\gamma = 0.0001 (\min\mu_e + \max\mu_e)/2$.
- Variable labels are displayed by default; `novarlabel` switches to variable names. `sort()` reorders the printed weight table (and keeps `r(b)` aligned with displayed or input names consistently).

## Returned results contract

- Scalars: `r(N)`, `r(rfrate)`, `r(target)` (when `target()` given), `r(short)` (1 allowed, 0 disallowed), `r(tmin)`, `r(tmax)`, `r(return)`, `r(var)`, `r(sharpe)`, `r(gamma)` (when `noshort`), `r(converged)` (1 converged, 0 otherwise).
- Macros: `r(method)`, `r(newvar)` (when `generate()` given).
- Matrices: `r(b)` ($1 \times K$ weight row vector).

## Verification test cases

Maintained in `tests/r/manual-fin/test-002-finportfolio.R`:
1. Examples 1–8 on `finex.dta` covering unconstrained/no-short `minvariance` with and without `target()`, `maxsharpe` with and without `noshort` and `rfrate()`, `equal`, `fixed` (`at()` forms), and `generate()`.
2. Error checks (infeasible `target()` with `noshort`, weights not summing to 1), sorting options, `novarlabel`, and independent R oracle checks for weights, stats, and generated `.dta` columns.
