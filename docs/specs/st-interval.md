# Command spec: Interval-censored and marginal multi-event survival models (`[ST]` Tier D)

- **Manual references:**
  - `stintreg`: <https://www.stata.com/manuals/ststintreg.pdf>
  - `stintreg postestimation`: <https://www.stata.com/manuals/ststintregpostestimation.pdf>
  - `stintcox`: <https://www.stata.com/manuals/ststintcox.pdf>
  - `stintcox postestimation`: <https://www.stata.com/manuals/ststintcoxpostestimation.pdf>
  - `stintcox PH-assumption tests` (`stintphplot`, `stintcoxnp`): <https://www.stata.com/manuals/ststintcoxph-assumptiontests.pdf>
  - `stmgintcox`: <https://www.stata.com/manuals/ststmgintcox.pdf>
  - `stmgintcox postestimation`: <https://www.stata.com/manuals/ststmgintcoxpostestimation.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class` (`stintreg`, `stintcox`, `stmgintcox`), `r-class` (`estat common`), graphics (`stintphplot`, `stintcoxnp`, `stcurve`, `estat gofplot`)

## Summary

- **`stintreg`** fits parametric survival models for left-, right-, interval-censored, and uncensored data specified via `interval(t_l t_u)` across all 6 `StDist` distributions (`exponential`, `weibull`, `gompertz`, `lognormal`, `loglogistic`, `ggamma`) with PH/AFT options, `ancillary()`, `nohr`, and BFGS MLE.
  - Postestimation supports `predict` (`median`/`mean` `time`/`lntime`, `surv`, `mgale`, `xb`), `margins <factorvar>, predict(...)` via delta method, `stcurve`, and `estat gofplot`.
- **`stintcox`** fits Zeng–Mao–Lin (2016) semiparametric EM Cox PH models for case I, case II, and multiple-record interval-censored data (`interval(l r)` or `id() time() status()`).
  - Reduced Turnbull maximal-intersection intervals use 3-code half-open ordering (`0` closed left, `1` closed right, `2` open left); `full` uses all distinct positive finite endpoints `(t, t)`.
  - `favoraccuracy` (default) and `favorspeed` configure EM/VCE tolerances and derivative step sizes (`adaptive` vs `fixed [#]`). Stopping uses relative log-likelihood change (`reldif(ll, prev_ll) <= em_ltol`).
  - Profile-likelihood covariance supports `vce(opg)` (forward first difference), `vce(oim)` (forward second difference), and `vce(robust)`, both on initial fit and on replay (`stintcox, vce(..., post)`), plus `saving(file, replace)` to export baseline jump times/hazards/survival.
  - Supports `tvc()`/`texp()` with Wald or `lrphtest` tests of `[tvc] = 0`, and multiple-record time-varying covariate imputation (`nearleft` default, `nearright`, `nearest`, `first`).
  - Postestimation supports `predict basesurv|basechazard|mgale|xb`, `predict xb*, xb` with `tvc()`, `stcurve` (including `attmeans` and `atframe()`), and `estat gofplot`.
- **`stmgintcox`** fits marginal multi-event interval-censored Cox PH models (common or event-specific covariate lists) with cluster-robust sandwich covariance over `id()` combining per-event OIM bread matrices and subject scores.
  - Supports `detail` (`Subjects per event` table), `tvc()`/`texp()` with overall and per-event Wald tests of `[tvc] = 0`, multiple-record `id() event() time() status()` with `nearleft` imputation, and `vcedots()`.
  - Postestimation supports `test` (including numeric cross-equation specs like `test [1=2]: var`), `estat common [, chi2]` (inverse-variance weighted average effects), `predict basesurv|basechazard`, `stcurve`, and `estat gofplot`.
- **`stintphplot` / `stintcoxnp`** compute Turnbull NPMLE survival/log-log curves by group/stratum with `adjustfor()`, `separate`, `atbase`, and `byopts()`.

## Returned results contract

- `stintreg` stores `e(cmd)` (`"stintreg"`), `e(N)`, `e(N_unc)`, `e(N_lc)`, `e(N_rc)`, `e(N_int)`, `e(ll)`, `e(ll_0)`, `e(chi2)`, `e(p)`, `e(b)`, `e(V)`, `e(sample)`.
- `stintcox` stores `e(cmd)` (`"stintcox"`), `e(N)`, `e(ll)`, `e(chi2)`, `e(p)`, `e(b)`, `e(V)`, `e(sample)`.
- `stmgintcox` stores `e(cmd)` (`"stmgintcox"`), `e(N)`, `e(ll)`, `e(chi2)`, `e(p)`, `e(b)`, `e(V)`, `e(sample)`.

## Verification

- Oracle manual suites: [test-007-phplots-ic.R](../../tests/r/manual-st/test-007-phplots-ic.R), [test-021-stintcox.R](../../tests/r/manual-st/test-021-stintcox.R), [test-022-stintcoxpostestimation.R](../../tests/r/manual-st/test-022-stintcoxpostestimation.R), [test-023-stintreg.R](../../tests/r/manual-st/test-023-stintreg.R), [test-024-stintregpostestimation.R](../../tests/r/manual-st/test-024-stintregpostestimation.R), [test-027-stmgintcox.R](../../tests/r/manual-st/test-027-stmgintcox.R), [test-028-stmgintcoxpostestimation.R](../../tests/r/manual-st/test-028-stmgintcoxpostestimation.R), [test-005-estatgofplot.R](../../tests/r/manual-st/test-005-estatgofplot.R), [test-017-stcurve.R](../../tests/r/manual-st/test-017-stcurve.R).
- Independent R oracles: [test-045-r-oracles.R](../../tests/r/manual-st/test-045-r-oracles.R) (`survival::survreg(Surv(l, r, type="interval2"))`).
