# Command spec: `sem`

- **Manual reference:** <https://www.stata.com/manuals/semsem.pdf>
- **Status in Dodo:** `in progress`
- **Class:** `e-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `sem paths [if] [in] [weight] [, options]` (or `sem [, reporting_options]` for replay) |
| Abbreviations | `sem` |
| Prefixes | `by`, `bootstrap`, `jackknife`, `permute`, `statsby`, `svy`, `collect`, `quietly`, `capture`, `noisily` |
| Inputs | Path-notation expressions (`(lhs <- rhs)`, `(rhs -> lhs)`, chained paths, multiple targets/predictors, group prefixes `(1: ...)`), raw data or SSD dataset, optional `if`/`in`, `fweight`/`iweight`/`pweight` |
| Options | Model: `cov()`, `var()`, `means()`, `covstructure()`, `reliability()`, `constraints()`, `from()`, `latent()`, `nocapslatent`, `nomeans`, `noanchor`, `noconstant`, `forcenoanchor`; Group: `group()`, `ginvariant()`; SSD: `select()`; Estimation: `method(ml\|mlmv\|adf)`, `vce(oim\|eim\|opg\|robust\|cluster var\|sbentler)`, `noxconditional`, `technique()`, `iterate()`, `tolerance()`, `nolog`; Reporting: `standardized`, `coeflegend`, `level(#)`, `noheader`, `notable`, `nofootnote`, `showginvariant`, `cformat()` |
| Data effects | None (sets `e(sample)` on raw data) |
| Printed output | Stata 19 header (method, log likelihood / discrepancy, sample size, group counts), coefficient table partitioned by `Structural`, `Measurement`, `mean(...)`, `var(...)`, `cov(...)`, LR test vs saturated model footnote |
| Returned results | `e(b)`, `e(V)`, `e(b_std)`, `e(V_std)`, `e(V_modelbased)`, `e(Cns)`, `e(gradient)`, `e(nobs)`, `e(groupvalue)`, `e(ll)`, `e(chi2_ms)`, `e(df_ms)`, `e(p_ms)`, `e(chi2sb_ms)`, `e(psb_ms)`, `e(sbc_ms)`, `e(chi2_bs)`, `e(df_bs)`, `e(p_bs)`, `e(critvalue)`, `e(critvalue_b)`, `e(critvalue_s)`, `e(N)`, `e(N_clust)`, `e(N_groups)`, `e(N_missing)`, `e(df_m)`, `e(df_b)`, `e(df_s)`, `e(rank)`, `e(ic)`, `e(rc)`, `e(converged)`, `e(modelmeans)`, `e(cmd)="sem"`, `e(estat_cmd)="sem_estat"`, `e(predict)="sem_p"`, `e(method)`, `e(vce)`, `e(vcetype)`, `e(data)`, `e(oyvars)`, `e(oxvars)`, `e(lyvars)`, `e(lxvars)`, `e(groupvar)`, `e(xconditional)`, `r(table)` |
| Errors | Syntax error (`r(198)`), unknown variable (`r(111)`), non-convergence/singular (`r(430)`/`r(498)`), `vce()`/`weight` with `svy:` (`r(198)`), SSD with `method(mlmv)`/`vce(robust)` (`r(198)`), no prior estimates on replay (`r(301)`) |
| Edge cases | Default normalization (latent exo mean 0 in group 1, latent endo intercept 0, first obs indicator loading `@1` or first latent indicator `@1`, or exo latent var `@1`), default covariances (all exo covary, errors diagonal), `noxconditional` vs `xconditional` log-likelihood and saturated df differences, `reliability(x r)` |

## Detailed semantics

- Parameterization follows the Stata RAM/framework matrices per group: $\eta = B\eta + \Gamma\xi + \alpha + \zeta$ with $\mathrm{Cov}(\xi)=\Phi$, $E(\xi)=\kappa$, and $\mathrm{Cov}(\zeta)=\Psi$, where observed+latent endogenous variables are stacked in $\eta$ and observed+latent exogenous variables in $\xi$.
- Model-implied observed mean and covariance: $\mu(\theta)$ and $\Sigma(\theta)$ are derived from $A = (I - B)^{-1}$ selecting observed rows/columns.
- Linear constraints (inline `@#`, symbolic `@name`, `ginvariant()`, and `constraint define`) reduce the parameter vector via $\theta = T\theta_{\text{free}} + c$.
- `method(ml)` maximizes the Gaussian log-likelihood using divisor $1/N$; `method(mlmv)` partitions rows by missing-data pattern and evaluates exact observed-submatrix Gaussian log-likelihoods; `method(adf)` minimizes Browne's (1984) 4th-moment WLS discrepancy.
- `standardized` computes `std.all` standardized estimates and exact delta-method standard errors in `e(b_std)` and `e(V_std)`.
