# Command spec: `fmm`

- **Manual reference:** <https://www.stata.com/manuals/fmmfmm.pdf> (plus `[FMM] fmm intro`, `[FMM] fmm estimation`, `[FMM] fmm: <model>`, `[FMM] fmm postestimation`, `[FMM] estat eform`, `[FMM] estat lcmean`, `[FMM] estat lcprob`)
- **Status in Dodo:** `implemented`
- **Class:** `e-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | Standard: `fmm # [if] [in] [weight] [, fmmopts] : model depvar [indepvars] [, mopts]`<br>Hybrid: `fmm [if] [in] [weight] [, fmmopts] : (comp1) (comp2) ...` |
| Abbreviations | `fmm` (no shorter abbreviation) |
| Prefixes | `by`, `bysort`, `collect`, `statsby`, `svy`, `quietly`, `noisily`, `capture` |
| Inputs | Active dataset, component model(s) from the 18 supported estimators plus `pointmass`, optional `if`/`in` qualifiers, `fweights`/`iweights`/`pweights` (disallowed under `svy:`) |
| Options | `lcinvariant(pclassname)`, `lcprob(varlist)`, `lclabel(name)`, `lcbase(#)`, `constraints(constraints)`, `vce(oim\|opg\|robust\|cluster clustvar)`, `level(#)`, `nocnsreport`, `noheader`, `nodvheader`, `notable`, display options, maximization options (`iterate()`, `tolerance()`, `ltolerance()`, `nrtolerance()`, `nonrtolerance`, `from()`, `difficult`, `technique()`, `[no]log`, `trace`), `startvalues(svmethod)`, `emopts(maxopts)`, `noestimate`, `collinear`, `coeflegend` |
| Data effects | No modification to dataset values or sort order; sets `e(sample)` |
| Printed output | Iteration logs (class, outcome, EM, full model unless `nolog`), `Finite mixture model` header (`Number of obs`, `Log likelihood`), latent-class multinomial logit table, and one table per non-`pointmass` component (`Class:`, `Response:`, `Model:`) |
| Returned results | `e(cmd)="gsem"`, `e(cmd2)="fmm"`, `e(prefix)="fmm"`, `e(b)`, `e(V)`, `e(V_modelbased)`, `e(b_pclass)`, `e(_N)`, `e(Cns)`, `e(ilog)`, `e(gradient)`, `e(lclass)`, `e(lclass_k_levels)`, `e(lclass_bases)`, `e(model#)`, `e(N)`, `e(k)`, `e(k_eq)`, `e(k_dv)`, `e(ll)`, `e(rank)`, `e(ic)`, `e(rc)`, `e(converged)`, `e(N_clust)`, `e(k_cat#)`/`e(cat#)`, `e(k_out#)`/`e(out#)`, `e(sample)`, `r(table)` |
| Errors | Invalid syntax/options (`r(198)`), standalone `pointmass` (`r(198)`), `lcprob()` given in both `fmmopts` and a component (`r(198)`), `streg` without `stset` (`r(119)`), missing `distribution()` on `streg` (`r(198)`), non-integer `pointmass value()` (`r(198)`), `svy:` combined with `vce()` or weights (`r(198)`), no prior estimates on replay (`r(301)`), nonconvergence (`r(430)`) |
| Edge cases | Missing values excluded listwise across all component depvars, covariates, `lcprob` vars, offsets, exposures, and weights; variance floors scaled relative to outcome variance rather than a fixed constant; `pointmass` components omitted from parameter display tables and `estat lcmean` |

## Supported component models

All 18 Stata 19 component models plus `pointmass`:

1. `regress depvar [indepvars] [, noconstant]` — Gaussian density (variance posted as `var(e.<depvar>)` with log-transformed CI and no z/p).
2. `betareg depvar [indepvars] [, noconstant link(logit|probit|cloglog)]` — mean-scale beta density; log scale parameter posted as `logs`.
3. `cloglog depvar [indepvars] [, noconstant offset(var) asis]` — Bernoulli with complementary log–log link.
4. `glm depvar [indepvars] [, family(f) link(l) noconstant exposure(v) offset(v) asis]` — supports all 11 families (`gaussian`, `bernoulli`, `beta`, `binomial [#|var]`, `poisson`, `nbinomial [mean|constant]`, `exponential`, `gamma`, `lognormal`, `loglogistic`, `weibull`) and valid links (`identity`, `log`, `logit`, `probit`, `cloglog`).
5. `intreg depvar1 depvar2 [indepvars] [, noconstant offset(var)]` — point `[a,a]`, interval `[a,b]`, left-censored `[.,b]`, right-censored `[a,.]`, missing `[.,.]`.
6. `ivregress depvar [varlist1] (varlist2 = varlist_iv) [, noconstant]` — joint multivariate normal over outcome and endogenous variables with estimated variances and covariances.
7. `logit depvar [indepvars] [, noconstant offset(var) asis]` — Bernoulli with logit link.
8. `mlogit depvar [indepvars] [, noconstant baseoutcome(#)]` — multinomial logit; stores `e(k_out#)` and `e(out#)`.
9. `nbreg depvar [indepvars] [, noconstant dispersion(mean|constant) exposure(v) offset(v)]` — NB2 (`lnalpha`) or NB1 (`lndelta`).
10. `ologit depvar [indepvars] [, offset(var)]` — ordered logit with cutpoints; stores `e(k_cat#)` and `e(cat#)`.
11. `oprobit depvar [indepvars] [, offset(var)]` — ordered probit with cutpoints; stores `e(k_cat#)` and `e(cat#)`.
12. `pointmass depvar [, lcprob(varlist) value(#)]` — degenerate unit mass at integer `#` (default `0`); hybrid syntax only, requires at least one non-`pointmass` component.
13. `poisson depvar [indepvars] [, noconstant exposure(v) offset(v)]` — Poisson with log link.
14. `probit depvar [indepvars] [, noconstant offset(var) asis]` — Bernoulli with probit link.
15. `streg [indepvars] [, noconstant distribution(d) time offset(var)]` — requires `stset`; supports `exponential`, `weibull`, `gamma` (2-parameter gamma, not generalized gamma), `loglogistic`/`llogistic`, `lognormal`/`lnormal`; default PH for `exponential`/`weibull` unless `time` selects AFT.
16. `tobit depvar [indepvars] [, noconstant ll[(v|#)] ul[(v|#)] offset(var)]` — censored normal.
17. `tpoisson depvar [indepvars] [, noconstant ll(v|#) exposure(v) offset(var)]` — left-truncated Poisson (default `ll(0)`).
18. `truncreg depvar [indepvars] [, noconstant ll(v|#) ul(v|#) offset(var)]` — truncated normal.

## Likelihood, EM, and starting values

For observation `i` with `g` latent classes, the marginal log-likelihood is

`log L_i(theta) = log(sum_{c=1}^g pi_{ic}(gamma) * f_{ic}(y_i | x_i, beta_c, aux_c))`

where class probabilities follow multinomial logit with `gamma_{base} = 0`. Default `lcbase()` is `1` in standard syntax; in hybrid syntax it is the first component without `lcprob()`, or `1` if every component specifies `lcprob()` (ignoring the base component's `lcprob()`).

Parameter invariance `lcinvariant(...)` accepts `none` (default), `cons`, `coef`, `errvar`, `scale`, and `all`. Linear constraints from `constraints()` are applied via nullspace projection and recorded in `e(Cns)`. Supported constraints cover linear combinations of coefficients, intercepts, log-scale parameters, and the first cutpoint, plus positive constant or proportionality constraints on Gaussian error variances (`var(e.*)`); unsupported nonlinear auxiliary constraints fail with `r(198)`.

Starting values (`startvalues()`) support `factor` (default), `classid varname`, `classpr varlist`, `randomid [, draws(#) seed(#)]`, `randompr [, draws(#) seed(#)]`, `jitter [#c [#v], draws(#) seed(#)]`, and `zero`, followed by EM refinement (`emopts()`, default 20 iterations, `tolerance(1e-4)`, `ltolerance(1e-6)`) and full marginal likelihood maximization.

## Postestimation contract

- `fmm [, display_options]` replays stored `fmm` results and updates `r(table)`.
- `predict [type] {stub* | newvars} [if] [in] [, stat options]` supports `mu` (default), `eta`, `density`, `distribution` (disallowed for `mlogit`), `survival` (`streg` only), `classpr`, `classposteriorpr` (abbrev. `classposterior`), and `scores`, with options `marginal` (`mu`/`density`), `pmarginal` (`mu`), `nooffset`, `outcome(depvar [#])`, and `class(# | #.lclabel)`.
- `margins [marginlist] [if] [in] [, options]` supports `mu`, `eta`, and `classpr`, factor `marginlist` variables, `[if]`/`[in]` sample restrictions, multi-variable `dydx(varlist)`, repeatable multi-binding `at(...)`, `nooffset`, `nose`, `post`, and `level(#)`; rejects `density`, `distribution`, `survival`, `classposteriorpr`, `scores`, and unsupported terms/options with `r(198)`.
- `estat eform [eqnamelist] [, level(#) display_options]` reports exponentiated coefficients, delta-method SEs `exp(b)*se`, and `[exp(ll), exp(ul)]` with command-appropriate titles (`Odds ratio`, `RRR`, `IRR`, `Haz. ratio`, `Time ratio`, or `exp(b)`).
- `estat lcmean [, nose post display_options]` computes marginal expected values per non-`pointmass` class (per outcome level for `ologit`/`oprobit`/`mlogit`), stores `r(N)`, `r(title)`, `r(b)`, `r(V)`, `r(table)`, and optionally posts `e()`.
- `estat lcprob [, classpr|classposteriorpr nose post display_options]` computes marginal prior or posterior class probabilities with logit-transformed CIs, stores `r(N)`, `r(title)`, `r(b)`, `r(V)`, `r(table)`, and optionally posts `e()` with `e(classposteriorpr)`.
- `test`, `lincom`, `nlcom`, and `contrast` accept both coefficient legend ordering (`[eq]1.sex#1.Class`) and reversed interaction ordering (`[eq]1.Class#1.sex`) as well as `1.Class`/`1bn.Class` equivalence.
- `svy: fmm` computes Taylor-linearized stratified/PSU variance using score contributions and the inverse observed information matrix.

## Verification test cases

Covered by `tests/r/manual-fmm/test-001-fmmintro.R` through `test-032-example4.R` (excluding `test-025-lcstats.R`, which covers `lcstats`).
