# Command spec: `gsem`

- **Manual reference:** <https://www.stata.com/manuals/semgsem.pdf>
- **Status in Dodo:** `in progress`
- **Class:** `e-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `gsem paths [if] [in] [weight] [, options]` (or `gsem [, reporting_options]` for replay) |
| Abbreviations | `gsem` |
| Prefixes | `by`, `bootstrap`, `jackknife`, `permute`, `statsby`, `svy`, `collect`, `quietly`, `capture`, `noisily` |
| Inputs | Path-notation expressions with factor variables (`i.`, `c.#c.`, `c.#L`, `L1#L2`), multilevel latent variables (`M1[id]`, `M2[id1>id2]`, `R1[a]`), latent classes (`1: ...`), per-path family/link options |
| Options | Families/links: `gaussian` (`identity`/`log`), `bernoulli`/`binomial` (`logit`/`probit`/`cloglog`), `ordinal` (`logit`/`probit`/`cloglog`), `multinomial` (`logit`), `poisson`/`nbinomial` (`log`), `gamma` (`log`), `beta` (`logit`/`probit`/`cloglog`), `pointmass`, survival (`exponential`/`weibull`/`gamma`/`loglogistic`/`lognormal` with `failure()`, `ltruncated()`, `aft`/`ph`), censoring (`lcensored()`, `rcensored()`), `exposure()`, `offset()`, `baseoutcome()`; Multilevel/latent: `intmethod(mvaghermite\|mcaghermite\|ghermite\|laplace)`, `intpoints(#)`; Group/class: `group()`, `ginvariant()`, `lclass(C k)`, `lcinvariant()`, `lcprob()`; Estimation: `vce(oim\|opg\|robust\|cluster var)`, `constraints()`, `from()`, `startvalues()`, `emopts()`, `cov()`, `var()`, `means()`, `covstructure()`, `reliability()`; Reporting: `eform`, `coeflegend`, `level(#)`, `noheader`, `notable`, `listwise` |
| Coexistence | Native `gsem` is distinguished from `fmm`, `irt`, `mestreg`, `xtmlogit`, and `xtheckman` by `e(cmd) == "gsem" && e(cmd2).is_none() && self.last_gsem.is_some()` |
| Returned results | `e(b)`, `e(V)`, `e(V_modelbased)`, `e(Cns)`, `e(gradient)`, `e(_N)`, `e(nobs)`, `e(groupvalue)`, `e(cat#)`, `e(out#)`, `e(lclass_k_levels)`, `e(lclass_bases)`, `e(N)`, `e(N_clust)`, `e(N_groups)`, `e(k)`, `e(k_dv)`, `e(k_eq)`, `e(k_rc)`, `e(k_rs)`, `e(ll)`, `e(n_quad)`, `e(rank)`, `e(ic)`, `e(rc)`, `e(converged)`, `e(cmd)="gsem"`, `e(estat_cmd)="gsem_estat"`, `e(predict)="gsem_p"`, `e(depvar)`, `e(eqnames)`, `e(family#)`, `e(link#)`, `e(offset#)`, `e(intmethod)`, `e(vce)`, `e(vcetype)`, `e(groupvar)`, `e(lclass)`, `r(table)` |
| Errors | Syntax error (`r(198)`), unknown variable (`r(111)`), non-convergence (`r(430)`), `vce()`/`weight` with `svy:` (`r(198)`), invalid family/link combination (`r(198)`) |

## Detailed semantics

- Generalized responses support equation-specific missingness (default) or `listwise` deletion.
- Continuous latent variables (single-level or nested multilevel) are integrated out via adaptive Gauss–Hermite quadrature (`mvaghermite`, default 7 points) or Laplace approximation (`laplace`). Crossed random effects use Laplace approximation.
- Categorical latent class / latent profile / finite mixture models (`lclass(C k)`) are initialized via `startvalues()` and fit by EM warm-start followed by Newton/BFGS maximization.
- Correlated Gaussian error structures (`cov(e.y1*e.y2)`) enable Heckman selection, endogenous treatment-effects, and generalized SUR models.
