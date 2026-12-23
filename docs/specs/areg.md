# Command Specification: `areg`

- **Official manual:** `[R] areg` — <https://www.stata.com/manuals/rareg.pdf>
- **Target Stata version:** Stata 19

## Syntax

```stata
areg depvar [indepvars] [if] [in] [weight], absorb(varname) [vce(ols | robust | cluster clustvar)]
```

## Semantics & Stored Results

- Fits linear regression absorbing indicator variables for the levels of `absorb(varname)` via within-group demeaning (Frisch-Waugh-Lovell).
- `e(df_a) = G - 1` where `G` is the number of distinct levels of the absorbed variable in the estimation sample.
- Residual degrees of freedom: `e(df_r) = N - k - df_a - 1` where `k` is the number of non-absorbed regressors.
- Recovers `_cons` as the grand mean of `y` minus the inner product of estimated slopes and grand means of regressors.
- Supports `vce(ols)`, `vce(robust)`/`robust` (HC1 scaled by `N / df_r`), and `vce(cluster var)`/`cluster(var)` (CR1 scaled by `(G_c/(G_c-1)) * ((N-1)/df_r)`).
- Stored results: `e(N)`, `e(df_a)`, `e(df_m)`, `e(df_r)`, `e(mss)`, `e(rss)`, `e(r2)`, `e(r2_a)`, `e(rmse)`, `e(F)`, `e(rank)`, `e(absvar)`, `e(cmd)` (`"areg"`), `e(depvar)`, `e(sample)`, `_b[term]`, `_se[term]`.
