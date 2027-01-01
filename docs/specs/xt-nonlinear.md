# Command spec: Nonlinear, count, censored, survival, and selection panel models (`[XT]`)

- **Manual references:**
  - `xtgee`: <https://www.stata.com/manuals/xtxtgee.pdf>
  - `xtlogit` / `xtprobit` / `xtcloglog`: <https://www.stata.com/manuals/xtxtlogit.pdf>, <https://www.stata.com/manuals/xtxtprobit.pdf>, <https://www.stata.com/manuals/xtxtcloglog.pdf>
  - `xtologit` / `xtoprobit`: <https://www.stata.com/manuals/xtxtologit.pdf>, <https://www.stata.com/manuals/xtxtoprobit.pdf>
  - `xtmlogit`: <https://www.stata.com/manuals/xtxtmlogit.pdf>
  - `xtnbreg` / `xtpoisson`: <https://www.stata.com/manuals/xtxtnbreg.pdf>, <https://www.stata.com/manuals/xtxtpoisson.pdf>
  - `xttobit` / `xtintreg`: <https://www.stata.com/manuals/xtxttobit.pdf>, <https://www.stata.com/manuals/xtxtintreg.pdf>
  - `xtstreg`: <https://www.stata.com/manuals/xtxtstreg.pdf>
  - `xtheckman`: <https://www.stata.com/manuals/xtxtheckman.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class` (estimators), `n-class` (`stcurve`)

## Summary

| Command | Supported models and numerical engine | Key postestimation |
| --- | --- | --- |
| `xtgee` | Generalized estimating equations with `family(gaussian\|binomial\|poisson\|gamma\|igaussian\|nbinomial[#])`, `link(identity\|logit\|probit\|cloglog\|log\|reciprocal\|power[#])`, `corr(independent\|exchangeable\|ar[#]\|stationary[#]\|nonstationary[#]\|unstructured)`, `scale(x2\|dev\|phi\|#)`, `nmp`, `exposure()`/`offset()`, `eform`, `vce(conventional\|robust)`. | `predict` (`mu`, `rate`, `xb`, `stdp`, `score`), `estat wcorrelation`, `margins` (incl. `at()` and `dydx()`). |
| `xtlogit` / `xtprobit` / `xtcloglog` | Binary panel models: Gaussian RE (`intmethod(mvaghermite\|aghermite\|ghermite)`, `intpoints(#)`, default 12), exact conditional FE logit (`xtlogit, fe`), and PA (`xtgee` delegation); `or`, `exposure()`/`offset()`, `vce(oim\|robust)`. | `predict` (`pr`, `pu0`, `pc1`, `xb`, `stdp`, `score`), `margins`, `quadchk`, `hausman`. |
| `xtologit` / `xtoprobit` | Ordered logit and ordered probit with Gaussian random intercepts (`mvaghermite`/`aghermite`/`ghermite`), cutpoints `/cut1`..`/cutK`, `or` (`xtologit`), `e(cmd)="meglm"`, `e(cmd2)="xtologit"|"xtoprobit"`. | `predict` (`pr`, `xb`, `stdp`, `pu0`, `outcome()`), `margins`, `estat sd`, `quadchk`. |
| `xtmlogit` | Random-effects multinomial logit (multi-D Naylor–Smith `mvaghermite`/`ghermite` supporting all 5 `covariance()` structures) and exact Chamberlain (1980) conditional FE multinomial logit (`rsample(pct[, rseed(#)])`), `rrr`, `baseoutcome()`. | `predict` (`pr`, `xb`, `stdp`, `outcome()`), `margins` (incl. `r.var` contrasts and joint `chi2`), `estat sd`, `estat summarize`, `estat vce`. |
| `xtnbreg` | Negative binomial panel models: Beta RE (`r`, `s`, `/ln_r`, `/ln_s`, analytical digamma gradient + `hess_from_grad` OIM Hessian), conditional HHG FE, and PA (`xtgee` `nbinomial(1)` log link); `irr`, `exposure()`/`offset()`, `vce(oim\|robust)`. | `predict` (`xb`, `stdp`, `nu0`, `iru0`, `pr0(n)`/`pr0(a,b)`, `mu`, `rate`, `score`), `margins`, `estat` (`ic`, `summarize`, `vce`), `hausman`. |
| `xtpoisson` | Poisson panel models: Gamma RE (`/lnalpha`), Gaussian RE (`normal`, 1D adaptive GHQ), exact conditional FE, and PA (`xtgee`); `irr`, `exposure()`/`offset()`, `vce(oim\|robust)`. | `predict` (`xb`, `stdp`, `nu0`, `iru0`, `mu`, `rate`, `score`), `margins`, `quadchk`, `estat` (`ic`, `summarize`, `vce`). |
| `xttobit` / `xtintreg` | Unified 1D Gaussian RE censored/interval normal MLE with posterior-weighted analytical gradients and re-adapted `hess_from_grad` OIM Hessian (`ll()`, `ul()`, `intreg`, `intmethod()`, `intpoints()`). | `predict` (`xb`, `stdp`, `pr(a,b)`, `e(a,b)`, `ystar(a,b)`), `margins` (incl. `dydx()` and `at()`), `quadchk`, `estat ic`. |
| `xtstreg` | Random-effects parametric survival (`exponential`, `weibull`, `lognormal`, `loglogistic`, PH or AFT `time`, `nohr`, `intmethod()`, `intpoints()`); stores `e(cmd)="gsem"`, `e(cmd2)="xtstreg"`. | `predict` (`mean`, `mean0`, `median`, `median0`, `surv`, `surv0`, `hazard`, `hazard0`, `xb`, `stdp`), `stcurve` (SVG survival/failure/hazard/cumhaz curves). |
| `xtheckman` | 2D Gaussian RE linear regression with endogenous sample selection (`select(dep_s = rhs_s)`, `norecorrelation`, `intmethod()`, `intpoints()` default 7) via 2D Naylor–Smith `mvaghermite` with analytical gradients and re-adapted `hess_from_grad` OIM Hessian. | `predict` (`xb`, `xbsel`, `psel`, `ycond`, `pr(a,b)`, `e(a,b)`, `ystar(a,b)`, `scores`), `margins` (incl. `at(var=(a(step)b))` and `dydx()`), `lrtest`, `estat ic`. |

## Numerical and validation notes

- Quadrature-based RE estimators implement Golub–Welsch Gauss–Hermite rules with log-scaled orthonormal Hermite polynomials (`src/xt/mod.rs`), supporting arbitrary point counts without underflow.
- Analytical gradients paired with central-difference-of-gradient Hessians (`2p` evaluations) eliminate second-order finite-difference cancellation on large log-likelihoods (`xtnbreg`, `xttobit`, `xtintreg`, `xtheckman`).
- Cross-checks against independent R implementations (`lme4`, `survival`, `ordinal`, `nlme`, `stats`) are maintained in `tests/r/manual-xt/test-062-r-oracles.R`.
