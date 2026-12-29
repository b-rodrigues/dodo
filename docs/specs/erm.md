# Command spec: Stata 19 Extended Regression Models (`[ERM]`)

- **Manual references:**
  - <https://www.stata.com/manuals/ermeregress.pdf> (`eregress`, `xteregress`)
  - <https://www.stata.com/manuals/ermeintreg.pdf> (`eintreg`, `xteintreg`)
  - <https://www.stata.com/manuals/ermeprobit.pdf> (`eprobit`, `xteprobit`)
  - <https://www.stata.com/manuals/ermeoprobit.pdf> (`eoprobit`, `xteoprobit`)
  - <https://www.stata.com/manuals/ermermoptions.pdf> (shared options)
  - <https://www.stata.com/manuals/ermestatteffects.pdf> (`estat teffects`)
  - <https://www.stata.com/manuals/ermpredicttreatment.pdf>, <https://www.stata.com/manuals/ermpredictadvanced.pdf>
  - <https://www.stata.com/manuals/ermtriangularize.pdf>
- **Status in Dodo:** `implemented` (tracked in `tests/r/manual-erm/`)
- **Class:** `e-class` (estimation commands), `r-class` (`estat teffects`), `n-class` (`predict`)

## Summary

| Dimension | Specification |
| --- | --- |
| Commands | `eregress`, `xteregress`, `eintreg`, `xteintreg`, `eprobit`, `xteprobit`, `eoprobit`, `xteoprobit` |
| Syntax | `eregress\|eprobit\|eoprobit depvar [indepvars] [if] [in] [weight] [, extensions options]`<br>`eintreg depvar_l depvar_u [indepvars] [if] [in] [weight] [, extensions options]`<br>`xt*` counterparts require prior `xtset panelvar [timevar]` and add panel random effects |
| Replay | Bare command name with optional reporting options (e.g., `eprobit, coeflegend`) replays active ERM results |
| Prefixes | `quietly`, `noisily`, `capture`, `collect` (for `estat teffects`) |
| Extensions | `endogenous(...)` (repeatable), `entreat(...)`, `extreat(...)`, `select(...)`, `tobitselect(...)` |
| Options | `noconstant`, `offset()`, `constraints()`, `vce(oim\|opg\|robust\|cluster var)`, `level(#)`, `coeflegend`, `nocnsreport`, `intpoints(#)`, `triintpoints(#)`, `reintpoints(#)`, `reintmethod(mvaghermite\|ghermite)`, display options |
| Data effects | Estimation commands do not modify data (only `e(sample)` marker); `predict` creates new variable(s) |
| Printed output | Iteration log, estimation header (obs counts, selected/nonselected, censoring counts for `eintreg`/`xteintreg`, group & integration info for `xt*`, Wald `chi2`, log [pseudo]likelihood), multi-equation coef table, `/depvar` cutpoints, `var(e.*)`, `corr(e.*, e.*)`, `var(*[ivar])`, `corr(*[ivar], *[ivar])` |
| Returned results | Full `e()` contract (see below), `r(table)` on estimation/replay, and `r(b)`, `r(V)`, `r(table)`, `r(vce)`, `r(vcetype)`, `r(clustvar)` on `estat teffects` |
| Errors | Non-triangular system `r(459)`; missing `xtset` `r(459)`; invalid syntax/mutually exclusive options `r(198)`; missing variable `r(111)`; no observations `r(2000)` |
| Edge cases | Missing outcome on unselected rows (`select()`/`tobitselect()`), extended missings `.a`..`.z`, interval censoring (`depvar_l == .` left-censored, `depvar_u == .` right-censored, both missing excluded unless unselected), `noesample` out-of-sample predictions |

## Detailed semantics

### Triangular system check
All equations (main outcome, each `endogenous()` dependent variable, `entreat()`, `select()`, `tobitselect()`) form a directed dependency graph. The graph must be acyclic (topologically sortable via Kahn's algorithm) with the main outcome placed last. Any cycle or reference to the main outcome inside an auxiliary equation fails with return code `r(459)` and message `"endogenous variables do not form a triangular system"`.

### Extensions and suboptions
- `endogenous(depvars_en = varlist_en [, probit oprobit povariance pocorrelation nomain nore noconstant offset()])`: may be repeated; each variable in `depvars_en` defines an auxiliary equation (linear Gaussian by default, binary probit with `probit`, ordered probit with `oprobit`). Unless `nomain` is given, each endogenous variable is added to the main equation (`c.var` if linear, `i.var` if probit/oprobit).
- `entreat(depvar_tr [= varlist_tr] [, povariance pocorrelation nomain nocutsinteract nointeract nore noconstant offset()])`: mutually exclusive with `extreat()`. Binary (2 levels -> probit) or ordinal (3+ levels -> oprobit) endogenous treatment.
- `extreat(tvar [, povariance pocorrelation nomain nocutsinteract nointeract])`: exogenous treatment (no auxiliary equation for `tvar`).
- Treatment interaction rules in main equation:
  - Default (`!nointeract` and `!nomain`): every main-equation covariate (including auto-added endogenous covariates) is interacted with all levels of treatment `t`. For `eregress`/`eintreg`/`eprobit`, the main constant is omitted and `ibn.t` indicators provide treatment-specific intercepts. For `eoprobit`/`xteoprobit`, unless `nocutsinteract` is set, cutpoints are interacted with treatment levels (`/depvar: t#c.cut#`) with no main constant or `ibn.t` intercepts.
  - With `nointeract` and `!nomain`: `i.t` (base omitted) is added alongside un-interacted covariates and a standard constant (or shared cutpoints).
  - With `nomain`: treatment intercept (or separate cutpoints) is omitted; with `nomain nointeract` together, treatment does not enter automatically.
- `select(depvar_s = varlist_s [, nore noconstant offset()])`: mutually exclusive with `tobitselect()`. Binary 0/1 indicator; rows with `depvar_s == 0` remain in `e(sample)` with main outcome unobserved.
- `tobitselect(depvar_s = varlist_s [, ll(arg) ul(arg) main nore noconstant offset()])`: censored continuous selection variable; at least one of `ll()` or `ul()` is required. Censored rows are nonselected; uncensored rows are selected and contribute continuously. `main` adds `depvar_s` to the main equation.

### Joint likelihood and random effects
Each observation's error vector follows a zero-mean multivariate normal distribution $\Sigma$ (variance fixed at 1 for probit/ordered probit equations; free $\sigma^2$ for linear/interval equations). When `povariance` or `pocorrelation` is active on a discrete endogenous covariate or treatment, $\Sigma$ varies by regime for the main outcome variance and/or main-to-auxiliary correlations while remaining strictly positive definite (parameterized via Cholesky factor with auxiliary equations ordered before the main outcome).

Joint probabilities over $d$ discrete/censored dimensions use:
- $d = 1$: exact standard normal CDF (`normal_cdf`).
- $d = 2$: high-precision bivariate normal rectangle probability (`binormal_cdf`).
- $d = 3$: Gauss–Legendre conditioning reducing to bivariate normal rectangles (`triintpoints()`, default 10).
- $d \ge 4$: quasi-Monte Carlo Genz separation-of-variables integration (`intpoints()`, default 128).

For `xt*` panel models, panel-level random effects $u_i \sim \mathcal{N}(0, \Sigma_u)$ (covering all equations without `nore`) are integrated out using `reintpoints()` (default 7) Gauss–Hermite quadrature with `mvaghermite` (default, mean–variance adaptive) or `ghermite` (nonadaptive). Purely linear Gaussian panel systems (`xteregress` with continuous endogenous equations only) admit exact closed-form Gaussian marginalization equivalent to `mvaghermite`.

### Variance–covariance estimation and model test
- `vce(oim)` (default for cross-sectional models without weights), `vce(opg)` (default under `technique(bhhh)`), `vce(robust)` (sandwich using observation-level scores; auto-clustered by `e(ivar)` for `xt*`), `vce(cluster clustvar)`.
- Variance parameters are estimated in log-variance space and displayed in variance space (delta-method SE, log-transformed CI). Correlations are estimated via unconstrained Cholesky entries and displayed in correlation space (delta-method SE, `atanh`-transformed CI).
- Model Wald test `e(chi2)` with `e(df_m)` tests all non-constant main-equation slope parameters (for treatment-interacted models, all treatment-by-covariate slope terms).

### Postestimation: `predict`, `estat teffects`, `margins`
- `predict [type] {newvar | stub* | newvars} [if] [in] [, options]`:
  - Statistics: `mean` (default for linear/interval; expected value for oprobit; Pr for probit), `pr` (default for probit/oprobit), `xb` (linear index excluding complications), `expmean`, `ystar(a,b)`, `e(a,b)`, `pr(a,b)`.
  - ASF methods: `asf` (default, conditions on observed auxiliary errors while holding unobserved heterogeneity fixed across counterfactuals), `fixedasf`, `noasf` (equivalent to `fixedasf`).
  - Counterfactuals: `target(valspecs)` where each valspec is `var = #`, `var = (exp)`, or `var = othervar`.
  - Treatment statistics: `pomean`, `te`, `tet`, with `tlevel(#|label|#k)` and `outlevel(#|label|#k)`. Multiple new variables expand across all levels (for `pomean`/`pr`) or all non-control levels (for `te`/`tet`).
  - Advanced: `equation(depvar)`, `fix(endogvars)`, `base(valspecs)`, `nooffset`, `scores`.
- `estat teffects [, ate atet pomean tlevel(numlist) outlevel(numlist) subpop(subspec) level(#) display_options]`:
  - Computes population/sample averages of potential-outcome means (`POmean`), average treatment effects (`ATE`), or average treatment effects on the treated (`ATET`, defaulting to first non-control level for multivalued treatments with explanatory note).
  - For ordinal outcomes (`eoprobit`/`xteoprobit`), emits labeled equations `ATE_Pr1`..`ATE_PrK`, `POmean_Pr1`..`POmean_PrK`, or `ATET_Pr1`..`ATET_PrK` unless restricted via `outlevel()`.
  - Uses unconditional influence-function SEs when the fitted model used `vce(robust)` or `vce(cluster ...)`, and delta-method SEs otherwise.
- `margins` and `marginsplot`:
  - Default expression evaluates the ASF prediction (including `at(var=generate(expr))`, `at(var=(...))`, `over(...)`, `subpop(var | if expr)`, `r.var`, `r(a b).var`, `i(a b).var`, multiple `predict(...)` with `contrast(predict(r))`, `contrast(at(r) nowald effects)`, `noatlegend`, `noesample`, and `vce(unconditional)`).
  - Panel `xt*` predictions collapse observation and panel errors ($\Sigma + \Sigma_u$) and set panel random effects to zero.

## Returned results contract

### Cross-sectional ERM commands (`eregress`, `eintreg`, `eprobit`, `eoprobit`)
- **Scalars:** `e(N)`, `e(N_selected)`, `e(N_nonselected)` (with `select()`/`tobitselect()`), `e(k)`, `e(k_eq)`, `e(k_eq_model)`, `e(k_dv)`, `e(k_aux)`, `e(k_cat#)`, `e(df_m)`, `e(ll)`, `e(N_clust)`, `e(chi2)`, `e(p)`, `e(n_quad)`, `e(n_quad3)`, `e(rank)`, `e(ic)`, `e(rc)`, `e(converged)`.
- **Macros:** `e(cmd)`, `e(cmdline)`, `e(depvar)`, `e(tsel_ll)`, `e(tsel_ul)`, `e(wtype)`, `e(wexp)`, `e(title)`, `e(clustvar)`, `e(offset#)`, `e(chi2type)`, `e(vce)`, `e(vcetype)`, `e(opt)`, `e(which)`, `e(ml_method)`, `e(technique)`, `e(properties)`, `e(estat_cmd)`, `e(predict)`, `e(marginsok)`, `e(marginsnotok)`.
- **Matrices:** `e(b)`, `e(V)`, `e(V_modelbased)`, `e(cat#)`, `e(Cns)`, `e(ilog)`, `e(gradient)`, plus `r(table)`.
- **Functions:** `e(sample)`.

### Panel ERM commands (`xteregress`, `xteintreg`, `xteprobit`, `xteoprobit`)
All of the above (minus `wtype`/`wexp`), plus:
- **Scalars:** `e(N_g)`, `e(g_min)`, `e(g_avg)`, `e(g_max)`, `e(n_requad)`.
- **Macros:** `e(ivar)`, `e(reintmethod)`.

### `estat teffects`
- **Macros:** `r(vce)`, `r(vcetype)`, `r(clustvar)`.
- **Matrices:** `r(b)`, `r(V)`, `r(table)`.

## Verification test cases

See `tests/r/manual-erm/README.md` for the full 22-file manual and regression suite covering:
1. `test-001-intro7.R` – `test-002-intro9.R` (worked conceptual introductions on `ermexample` and `wellness`)
2. `test-003-eintreg.R` – `test-014-eregresspredict.R` (all 8 commands, Examples 1a–9, postestimation, `margins`, `marginsplot`, `predict`)
3. `test-015-ermoptions.R` – `test-019-triangularize.R` (shared options, `estat teffects`, `predict advanced`, `predict treatment`, triangularization `r(459)`)
4. `test-020-r-oracles.R` (independent R oracle cross-checks against `lm`, `glm`, `sandwich`, `mvtnorm`, `sampleSelection`, and custom MLEs)
5. `test-021-audit-regressions.R` (targeted regressions for `fix()`/`base()`, `margins, dydx()`, strict option validation, deduplication, `nocutsinteract`, censored `tobitselect()` ASF, constraints/Wald/`e()` contract, stale state & `.ster` round-trip, `eintreg` checks, weights, `povariance` validation, RHS wildcards/ranges, and missing-value propagation)
6. `test-022-audit-round2.R` (round-2 regressions for `eprobit`/`eoprobit` `.ster` serialization, stale ERM snapshot non-leak, post-`estimates use` safety and column rebinding, `dydx(*)` incl. excluded instruments/factor/contrast combinations, `fweight` unconditional VCEs & headers, constraint parsing, `cut2+` direct-cutpoint constraints, `_rmcoll` collinearity omission, `noesample vce(unconditional)` `r(198)`, `predict ..., scores` qualifiers/arity, factor-prefixed RHS wildcards, and `nomain` without `nointeract`)
