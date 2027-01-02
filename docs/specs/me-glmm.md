# Command spec: Generalized Linear Mixed-Effects (`meglm` family)

- **Manual references:**
  - <https://www.stata.com/manuals/memeglm.pdf>
  - <https://www.stata.com/manuals/memelogit.pdf>
  - <https://www.stata.com/manuals/memeprobit.pdf>
  - <https://www.stata.com/manuals/memecloglog.pdf>
  - <https://www.stata.com/manuals/memeologit.pdf>
  - <https://www.stata.com/manuals/memeoprobit.pdf>
  - <https://www.stata.com/manuals/memepoisson.pdf>
  - <https://www.stata.com/manuals/memenbreg.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class`

## Summary

`meglm` and its dedicated wrappers (`melogit`, `meprobit`, `mecloglog`, `meologit`, `meoprobit`, `mepoisson`, `menbreg`) fit multilevel generalized linear mixed-effects models with Gaussian random effects at nested or crossed levels.

## Estimation & Integration

- **Nested models (2, 3, 4+ levels):** Recursive multivariate adaptive Gauss–Hermite quadrature (`mvaghermite`, default 7 points), plus `mcaghermite`, `pcaghermite`, `ghermite`, and `laplace`.
  - For 2-level `mvaghermite`, posterior node centers and Cholesky scales `(mu_j, C_j)` are converged and held fixed during final outer optimization and OIM Hessian evaluation, matching Stata's numerical score/Hessian behavior.
  - For 3+ level nested hierarchies, Pinheiro & Chao (2006) post-order tree-Cholesky scaling provides smooth conditional mode/curvature adaptation.
  - Multiple random-effects equations sharing the same grouping level (block-diagonal specification, e.g., `|| district: i.children, cov(exchangeable) || district:`) are merged into one combined level node, absorbing the implicit intercept from earlier non-empty equations while keeping factor base-level omission.
- **Crossed models (`|| _all: R.var`):** Joint Laplace approximation (`laplace`, default).
- **Persistence:** In-memory `estimates store`/`restore` preserves the full BLUP/quadrature cache; disk `.ster` persistence saves `e(b)`, `e(V)`, and scalar/macro `e()` results.
- **Fixed/constrained covariance:** `cov(fixed(matrix))` fixes random-effect covariance entries to a user matrix (0 free parameters), and `constraints(numlist)` supports fixing individual variance components (`_b[/var(term[level])] = value`).
- **Survey & weights:** Supports `fweight`, `pweight`, `pwscale(size | effective | gk)`, `vce(oim | robust | cluster var)`, and `svy:` prefix (preserving `||` equations without splitting on colons).

## Key Wrapper Defaults

- `melogit`: Bernoulli/Binomial (`binomial(var|#)`), logit link, `or` display option.
- `meprobit`: Bernoulli/Binomial, probit link.
- `mecloglog`: Bernoulli/Binomial, cloglog link.
- `meologit` / `meoprobit`: Ordinal response without intercept, estimating `/cut1`..`/cut(K-1)`.
- `mepoisson`: Poisson count, log link, `exposure(var)`/`offset(var)`, `irr` display option.
- `menbreg`: Negative binomial (`dispersion(mean)` default `/lnalpha`, or `dispersion(constant)` `/lndelta`), log link, `irr` display option.

## Postestimation (`predict` & `margins`)

- `predict`: `mu` (default; `pr`), `eta`, `xb`, `stdp`, `anscombe`, `pearson`, `deviance`, `reffects` (with `ebmeans`, `ebmodes`, `reses()`, `relevel()`), `marginal`, and `conditional(fixedonly | ebmeans | ebmodes)`.
- EB means for 3+ level models integrate child posterior expectations via the law of total expectation over outer quadrature nodes.
- Predictions after `sort` map current dataset rows via stored group keys rather than stale fit-time row indices.

## Returned Results

- `e(cmd)` = `"meglm"`, `e(cmd2)` = wrapper name (omitted for `meglm`), `e(family)`, `e(link)`, `e(intmethod)`, `e(n_quad)`, `e(N)`, `e(ll)`, `e(ll_c)`, `e(chi2)`, `e(chi2_c)`, `e(df_m)`, `e(df_c)`, `e(b)`, `e(V)`, `e(N_g)`, `e(g_min)`, `e(g_avg)`, `e(g_max)`, `e(vce)`, and `r(table)`.
