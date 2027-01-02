# Command spec: `menl`

- **Manual reference:** <https://www.stata.com/manuals/memenl.pdf>
- **Postestimation reference:** <https://www.stata.com/manuals/memenlpostestimation.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class`

## Summary

`menl` fits multilevel nonlinear mixed-effects models via the Lindstrom–Bates (1990) alternating penalized nonlinear least squares (PNLS) and linearized linear mixed-effects (LME) algorithm, supporting ML (default) and REML estimation.

## Syntax

```stata
menl depvar = <substitutable_expr> [if] [in] [, options]
menl [, replay_options]
```

## Substitutable Expressions

- Free scalar parameters `{b1}` (stored as `/b1`), free equation parameters `{eq:name}`, named sub-expressions `{phi1:}`, and random effects `{U0[id]}` or `{UU1[subject>guar]}`.
- `define(name: expr)` (repeatable): either nonlinear expressions or linear combinations of covariates, factor variables (`i.`, `ib#.`, `#.`, `##`, `c.x#c.x`), and random effects (`U1[id]`, `c.x#U1[id]`, `c.x#(W1[wafer] S1[wafer>site])`). Linear-combination definitions include `_cons` by default unless `noconstant` is specified.
- Inline linear combinations `{name: terms, xb}` and built-in functions/constants (`_pi`, `exp`, `ln`/`log`, `log10`, `sqrt`, `sin`, `cos`, `abs`, `cond(c, a, b)`, comparisons, `^`).
- Recursive/pharmacokinetic time-series support via `L.{name:}`, `D.var`, `tsinit({name:} = expr)`, `tsorder(var)`, and `tsmissing`.

## Covariance & Residual Options

- `covariance(relist, independent | exchangeable | identity | unstructured)` (repeatable; supports `*` wildcards such as `W*`).
- `resvariance(identity | power _yhat [, noconstant])`
- `rescorrelation(ar 1, t(var))` and `rescorrelation(ctar1, t(var) [group(var)])`
- `rescovariance(exchangeable, group(var))` (marginal nonlinear regression without random effects)
- `initial(...)` / `init(...)`, `reml` / `mle`, `variance` / `stddeviations`, `iterate(#)`, `level(#)`, `nolog`.

## Estimation & VCE

- Each Lindstrom–Bates iteration runs a Schur-complement damped Gauss–Newton/Levenberg–Marquardt PNLS step per top-level cluster followed by a profiled GLS/BFGS LME step (updating variance components and damped GLS fixed effects).
- Standard errors use the block-diagonal linearized LME covariance: `(sum_i X_i^T V_i^{-1} X_i)^{-1}` (with Pinheiro–Bates `N/(N-p)` scaling for ML fixed effects) and expected Fisher information `0.5 * sum_i tr(V_i^{-1} dV_a V_i^{-1} dV_b)` for ML variance/residual parameters (profiled REML Hessian for REML).

## Postestimation

- `predict newvar [, yhat | residuals | rstandard] [relevel(level)]`
- `predict newvars, reffects [relevel(level)]` (supports `stub*` wildcard expansion and `"BLUP r.e. for name[path]"` variable labels)
- `predict [double] (newvar = {phi1:})`
- Compatible with `estat group`, `estat sd [, post variance coeflegend]`, `estat recovariance`, `test`, `nlcom`, `lrtest`, and `estimates stats`.

## Returned Results

- `e(cmd)` = `"menl"`, `e(method)` (`"ML"`/`"REML"`), `e(depvar)`, `e(ivars)`, `e(N)`, `e(ll)`, `e(chi2)`, `e(df_m)`, `e(b)`, `e(V)` (exposing `/b0`, `eq:term`, `/level:lnsd(U)`, `/Residual:delta`, etc.), and `r(table)`.
