# Command spec: Parametric survival regression (`[ST]` Tier C)

- **Manual references:**
  - `streg`: <https://www.stata.com/manuals/ststreg.pdf>
  - `streg postestimation`: <https://www.stata.com/manuals/ststregpostestimation.pdf>
  - `stcurve`: <https://www.stata.com/manuals/ststcurve.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class` (`streg`), graphics (`stcurve`, `estat gofplot`)

## Summary

- **`streg`** fits parametric survival regression models on `stset` data across all 6 Stata survival distributions:
  - PH and AFT: `exponential`, `weibull`
  - PH only: `gompertz`
  - AFT only: `lognormal`, `loglogistic`, `ggamma` (generalized gamma)
- Supports `ancillary()` / `anc2()` parameter modeling, `strata()`, `offset()`, `noconstant`, `time` (AFT metric), `nohr` (automatically defaulted when `ancillary()` or `strata()` is present), unshared and `shared()` frailty (`gamma`, `invgaussian`) with boundary `theta -> 0` handling (inverting only the non-frailty Hessian block and computing `chibar2(01)` LR test), `vce(oim|robust|cluster)` with `G/(G-1)` finite-sample cluster scaling, weights, and replay.
- Optimization uses fresh constant-only null-model initialization (with two `lntheta` starts under frailty), BFGS followed by damped Newton–Raphson polish, exact analytical negative Hessian for non-frailty Weibull/Exponential models, and Richardson-extrapolated `O(h^4)` central finite-difference negative Hessian for all other distributions and frailty models.
- **`streg` postestimation**:
  - `predict` generates `time`/`lntime` (`median` or `mean`), `xb`, `stdp`, `hazard`, `surv`, `csnell`, `mgale`, `deviance`, and `scores`.
  - `stcurve` plots `survival`, `hazard`, and `cumhaz` with `at()`, `range()`, `alpha1`, and `unconditional` frailty curves.
  - `estat gofplot` plots Nelson–Aalen cumulative hazard of Cox–Snell residuals vs the 45-degree reference line.
  - `estat ic` reports log-likelihood, AIC, and BIC using `.` as the unnamed active model row label (Stata 19 convention).

## Returned results contract

Stores `e(cmd)` (`"streg"`), `e(N)`, `e(N_sub)`, `e(N_fail)`, `e(risk)`, `e(ll)`, `e(ll_0)`, `e(chi2)`, `e(p)`, `e(df_m)`, `e(dist)`, `e(frm2)` (`"hazard"` or `"time"`), `e(b)`, `e(V)`, `e(sample)`, and under frailty `e(theta)`, `e(se_theta)`, `e(ll_c)`, `e(chi2_c)`, `e(p_c)`.

## Verification

- Oracle manual suites: [test-032-streg.R](../../tests/r/manual-st/test-032-streg.R), [test-033-stregpostestimation.R](../../tests/r/manual-st/test-033-stregpostestimation.R), [test-017-stcurve.R](../../tests/r/manual-st/test-017-stcurve.R).
- Independent R oracles: [test-045-r-oracles.R](../../tests/r/manual-st/test-045-r-oracles.R) (`survival::survreg`, `flexsurv::flexsurvreg`).
