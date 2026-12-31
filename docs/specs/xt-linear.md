# Command spec: Linear panel estimators (`[XT]`)

- **Manual references:**
  - `xtreg`: <https://www.stata.com/manuals/xtxtreg.pdf>
  - `xtregar`: <https://www.stata.com/manuals/xtxtregar.pdf>
  - `xtgls`: <https://www.stata.com/manuals/xtxtgls.pdf>
  - `xtpcse`: <https://www.stata.com/manuals/xtxtpcse.pdf>
  - `xtrc`: <https://www.stata.com/manuals/xtxtrc.pdf>
  - `xtivreg`: <https://www.stata.com/manuals/xtxtivreg.pdf>
  - `xthtaylor`: <https://www.stata.com/manuals/xtxthtaylor.pdf>
  - `xtfrontier`: <https://www.stata.com/manuals/xtxtfrontier.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class`

## Summary

| Command | Estimators and key options | Postestimation |
| --- | --- | --- |
| `xtreg` | Fixed-effects (`fe`), between-effects (`be`), Swamy–Arora / `sa` / `theta` random-effects (`re`), population-averaged (`pa` via GEE), and Gaussian MLE (`mle`); `vce(conventional\|robust\|cluster var)`, `dfadj`, `i()`, `level()`. | `predict` (`xb`, `stdp`, `ue`, `xbu`, `u`, `e`), `estat` (`icc`, `summarize`, `vce`, `ic`), `xttest0` (Breusch–Pagan LM test), `margins`, `hausman`. |
| `xtregar` | Baltagi–Wu (1999) FE and RE linear regression with AR(1) disturbances (`fe`, `re`, `rhotype(dw\|freg\|tscorr\|theil\|nagar\|onestep\|regress)`, `twostep`, `lbi`, `rhof(#)`). | `predict` (`xb`, `stdp`, `ue`, `xbu`, `u`, `e`), `estat summarize`, `estat vce`. |
| `xtgls` | Panel FGLS / iterated GLS (`panels(iid\|het\|corr)`, `corr(independent\|ar1\|psar1)`, `rhotype()`, `igls`, `force`, `noconstant`, `nmk`). | `predict` (`xb`, `stdp`), `estat` (`summarize`, `vce`, `ic`). |
| `xtpcse` | Beck–Katz OLS/Prais–Winsten with panel-corrected standard errors (`correlation(independent\|ar1\|psar1)`, `hetonly`, `independent`, `pairwise`, `casewise`, `rhotype()`, `nmk`, `np1`). | `predict` (`xb`, `stdp`), `estat summarize`, `estat vce`. |
| `xtrc` | Swamy (1970) random-coefficients model (`betas`, `noconstant`, `offset()`, `level()`), returning `e(Sigma)` and optional panel-specific slope estimates. | `predict` (`xb`, `stdp`, `group()`), `estat summarize`, `estat vce`. |
| `xtivreg` | Panel instrumental variables (`fe`, `re`, `be`, `fd`, `ec2sls`, `small`, `first`, `nosa`, `theta`, `vce(robust\|cluster var)`); `(endog = inst)` syntax. | `predict` (`xb`, `stdp`, `ue`, `xbu`, `u`, `e`), `estat summarize`, `estat vce`, `hausman`. |
| `xthtaylor` | Hausman–Taylor (1981) and Amemiya–MaCurdy (`amacurdy`) IV estimators with `endog(varlist)` and optional `constant(varlist)`. | `predict` (`xb`, `stdp`, `ue`, `xbu`, `u`, `e`), `estat summarize`, `estat vce`. |
| `xtfrontier` | Panel stochastic frontier models: time-invariant (`ti`) and Battese–Coelli (1992) time-varying decay (`tvd`) normal–truncated-normal MLEs (`cost`, `constraints()`, `nolog`, `i()`, `level()`). | `predict` (`xb`, `stdp`, `u`, `m`, `te`), `estat` (`ic`, `summarize`, `vce`). |

## Detailed semantics and returned results

- All linear panel estimators require `xtset` (`r(459)` when absent) and publish `e(cmd)`, `e(model)`, `e(depvar)`, `e(ivar)`, `e(tvar)` (when time-indexed), `e(N)`, `e(N_g)`, `e(g_min)`, `e(g_avg)`, `e(g_max)`, `e(df_m)`, `e(b)`, `e(V)`, `e(sample)`, and `r(table)`.
- Component-variance estimators additionally populate `e(sigma_u)`, `e(sigma_e)`, `e(rho)`, `e(r2_w)`, `e(r2_b)`, `e(r2_o)`, and `e(chi2)` / `e(F)` matching conventional vs. cluster-robust VCE formulas.
- Under `xtreg, fe vce(robust)` and `xtreg, re vce(robust)`, standard errors automatically cluster on the panel identifier.
- `xtgls` and `xtpcse` reject unbalanced/gapped panels under AR(1)/correlated modes unless `force` is supplied (`r(451)` / `r(459)`).
