# Command spec: `mixed` (`xtmixed`)

- **Manual reference:** <https://www.stata.com/manuals/memixed.pdf>
- **Postestimation reference:** <https://www.stata.com/manuals/memixedpostestimation.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class`

## Summary

`mixed` (alias `xtmixed`) fits linear multilevel mixed-effects models with fixed effects and arbitrary nested or crossed random effects using maximum likelihood (`mle`, default) or restricted maximum likelihood (`reml`).

## Syntax

```stata
mixed depvar [fe_equation] [|| re_equation [|| re_equation ...]] [, options]
```

Where `fe_equation` supports continuous covariates, factor variables (`i.`, `ib.`, `c.`, `#`, `##`), `noconstant`, and `if`/`in` qualifiers, and each `re_equation` has the form `levelvar: [varlist] [, covariance(type) noconstant fweight(...) pweight(...)]` or `_all: R.varname`.

## Key Options

- **Estimation:** `mle` (default), `reml`, `iterate(#)`, `tolerance(#)`
- **Random-effects covariance (`covariance()`):** `independent` (default), `exchangeable`, `identity`, `unstructured`, `fixed(matrix)`, `pattern(matrix)`
- **Residual covariance (`residuals()`):** `independent` (default), `exchangeable`, `ar #`, `ma #`, `unstructured`, `banded #`, `toeplitz #`, `exponential`, plus StataNow spatial structures (`sp_exponential`, `sp_power`, `sp_gaussian`, `sp_spherical`) with `t(var)`, `by(var)`, `coordinates(vars)`, `nugget`
- **Small-sample inference:** `dfmethod(residual | repeated | anova | satterthwaite | kroger)` and `dftable(default | pvalue | ci)` (with `small` supported on postestimation commands such as `test`, `lincom`, `contrast`, `pwcompare`, and `margins`)
- **Reporting & VCE:** `variance` / `stddeviations`, `vce(oim | robust | cluster var)`, `level(#)`, `nofvlabel`, `nogroup`, `noheader`, `notable`, `dftable(default | ci | pvalue)`
- **Postestimation (`predict`):** `xb`, `stdp`, `fitted`, `residuals`, `rstandard`, `reffects` (with `relevel()` and `reses()`), supporting `if`/`in` and wildcard stub naming (`u*`).

## Returned Results & Output

- **Printed output:** ML/REML header with group count table, log (restricted) likelihood, Wald chi2 (or small-sample F), fixed-effects table (with `t` or `z`), random-effects variance/SD/covariance table, residual structure parameters, and conservative LR test versus OLS when unweighted and using `oim`.
- **Stored results:** `e(cmd)` = `"mixed"`, `e(depvar)`, `e(ivars)`, `e(method)` (`"ML"`/`"REML"`), `e(N)`, `e(ll)`, `e(ll_c)`, `e(chi2)`, `e(chi2_c)`, `e(df_m)`, `e(df_c)`, `e(b)`, `e(V)`, `e(V_modelbased)`, `e(N_g)`, `e(g_min)`, `e(g_avg)`, `e(g_max)`, `e(df)` (when `dfmethod()` is set), and `r(table)`.

## Edge Cases

- Missing values (`.` and `.a`–`.z`) in response, covariates, grouping keys, or weights are listwise excluded from the estimation sample.
- Collinear or empty factor columns are omitted and reported cleanly in the coefficient table without shifting subsequent parameter indices.
- Repeated `|| _all: R.var` equations fit crossed random effects in joint Woodbury form.
- In-memory `estimates store`/`restore` preserves the full BLUP/model cache; disk `.ster` persistence saves `e(b)`, `e(V)`, and scalar/macro `e()` results (re-estimation is required for BLUP prediction after `estimates use`).
- Empty estimation samples return `r(2000)`.
