# Command Specification: `ivregress 2sls`

- **Official manual:** `[R] ivregress` — <https://www.stata.com/manuals/rivregress.pdf>
- **Target Stata version:** Stata 19

## Syntax

```stata
ivregress 2sls depvar [varlist1] (varlist2 = varlist_iv) [if] [in] [, noconstant vce(unadjusted | robust | cluster clustvar) small]
```

## Semantics & Stored Results

- Fits two-stage least squares: projects `varlist2` onto `[varlist1, varlist_iv, 1]` via QR, then regresses `depvar` on `[varlist1, varlist2_hat, 1]`.
- Residuals for variance estimation use the **original** `varlist2` values (`e = y - X b`), not `X_hat`.
- Default (large-sample) inference: unadjusted cluster/robust covariance without finite-sample multiplier; `e(df_r)` is omitted (missing) so inference uses normal (`z`).
- With `, small`: applies finite-sample multiplier `(G/(G-1)) * ((N-1)/(N-K))` for cluster VCE (and `N/(N-K)` for robust/OLS) and sets `e(df_r) = G - 1` (for cluster) or `N - K` (otherwise).
- Stores `e(N)`, `e(N_clust)`, `e(df_m)`, `e(df_r)` (when `small`), `e(rss)`, `e(r2)`, `e(rmse)`, `e(rank)`, `e(cmd) = "ivregress"`, `e(depvar)`, `e(vce)`, `e(sample)`, `_b[]`, `_se[]`.
