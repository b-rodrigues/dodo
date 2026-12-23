# Command spec: `regress` and `predict`

- **Manual references:**
  - <https://www.stata.com/manuals/rregress.pdf>
  - <https://www.stata.com/manuals/rregresspostestimation.pdf>
- **Status in Dodo:** `partial` (unweighted OLS via QR decomposition, factor/interaction terms `i.var`, `c.a#c.b`, `c.a#i.b`, `c.a##i.b`, `if`/`in`, `noconstant`, core `e()` scalars/macros, `e(sample)`, and `predict` `xb` / `residuals`)
- **Class:** `e-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `regress depvar [indepvars] [if] [in] [, noconstant]` |
| Abbreviations | `reg`, `regr`, `regre`, `regres`, `regress` |
| Postestimation | `predict [type] newvar [if] [in] [, xb residuals]` (`resid`, `r` aliases) |
| Data effects | `regress` does not modify data; `predict` adds `newvar` |
| Returned results | `e(N)`, `e(mss)`, `e(df_m)`, `e(rss)`, `e(df_r)`, `e(r2)`, `e(r2_a)`, `e(F)`, `e(rmse)`, `e(rank)`, `e(cmd)`, `e(depvar)`, `e(model)`, `e(sample)` |
| Edge cases | Listwise deletion in `regress`; `predict` `xb` computes predictions for all rows with non-missing RHS (even if `depvar` is missing) unless restricted by `if e(sample)`; `predict, residuals` is missing whenever `depvar` or any RHS variable is missing |
