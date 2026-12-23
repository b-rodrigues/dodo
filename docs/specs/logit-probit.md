# Command Specification: `logit` and `probit`

- **Official manuals:** `[R] logit` (<https://www.stata.com/manuals/rlogit.pdf>), `[R] probit` (<https://www.stata.com/manuals/rprobit.pdf>)
- **Target Stata version:** Stata 19

## Syntax

```stata
logit  depvar [indepvars] [if] [in] [, noconstant vce(oim | robust | cluster clustvar) or]
probit depvar [indepvars] [if] [in] [, noconstant vce(oim | robust | cluster clustvar)]
```

## Semantics & Stored Results

- Binary response: `depvar == 0` is negative outcome (`0`), any nonmissing `depvar != 0` is positive outcome (`1`).
- Fits maximum likelihood via Newton-Raphson / IRLS with step-halving line search.
- Supports factor/interaction terms (`i.`, `c.#c.`, `c.##i.`), `noconstant`, `vce(oim)` (default), `vce(robust)`/`robust`, and `vce(cluster var)`/`cluster(var)`.
- Stored results: `e(N)`, `e(ll)`, `e(ll_0)`, `e(chi2)`, `e(r2_p)`, `e(df_m)`, `e(rank)`, `e(converged)`, `e(cmd)` (`"logit"` or `"probit"`), `e(depvar)`, `e(vce)`, `e(vcetype)`, `e(clustvar)`, `e(N_clust)`, `e(sample)`, `_b[term]`, `_se[term]`.
- Postestimation `predict [type] newvar [if] [in] [, pr xb]`: default (`pr`/`p`) computes predicted probability; `xb` computes linear predictor.
