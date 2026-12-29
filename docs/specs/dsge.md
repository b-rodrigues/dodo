# Command spec: `dsge`, `dsgenl`, DSGE postestimation, `irf`, `forecast`, and Bayesian DSGE

- **Manual references:**
  - <https://www.stata.com/manuals/dsgedsge.pdf>
  - <https://www.stata.com/manuals/dsgedsgepostestimation.pdf>
  - <https://www.stata.com/manuals/dsgedsgenl.pdf>
  - <https://www.stata.com/manuals/dsgedsgenlpostestimation.pdf>
  - <https://www.stata.com/manuals/dsgeestatcovariance.pdf>
  - <https://www.stata.com/manuals/dsgeestatpolicy.pdf>
  - <https://www.stata.com/manuals/dsgeestatstable.pdf>
  - <https://www.stata.com/manuals/dsgeestatsteady.pdf>
  - <https://www.stata.com/manuals/dsgeestattransition.pdf>
- **Status in Dodo:** `implemented` (`src/dsge.rs`, `src/interpreter/dsge_cmds.rs`, `src/interpreter/irf_cmds.rs`, `src/interpreter/forecast.rs`, `src/interpreter/bayes_ts_select.rs`, `src/interpreter/bayes_cmds.rs`, `src/interpreter/graphics_cmd.rs`)
- **Class:** `e-class` (`dsge`, `dsgenl`, `bayes: dsge`, `bayes: dsgenl`, and `estat` with `post`); `r-class` (`estat policy|transition|stable|steady|covariance`)

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax (`dsge`) | `dsge eqlist [if] [in] [, options]` where each equation is `(lhs = rhs [, unobserved \| state [noshock]])` |
| Syntax (`dsgenl`) | `dsgenl (lexp1 = rexp1) [(lexp2 = rexp2) ...] [if] [in], observed(varlist) exostate(namelist) [options]` |
| Prefixes | `quietly`, `noisily`, `capture`, `bayes`, `collect` |
| Requirements | Dataset must be `tsset`; number of shocks must equal number of observed control variables; each variable appears on one LHS equation (`dsge`) or in exactly one role option (`dsgenl`) |
| Key options | `constraints(numlist)`, `from(init_spec [, copy])`, `solve`, `noidencheck`, `linearapprox` (`dsgenl`), `unobserved()`/`endostate()` (`dsgenl`), `vce(oim\|robust)`, `nodemean`, `post`, `level(#)`, `nolog`, `iterate(#)`, `technique(...)`, `tolerance(#)`, `ltolerance(#)`, `nrtolerance(#)`, `difficult`, `idtolerance(#)`, `lintolerance(#)`, `steadytolerance(#)`, `steadyinit(matrix)`, `coeflegend`, display options |
| Data effects | None during estimation; `predict` adds new variables; `forecast solve` adds `<prefix><var>` variables; `irf create` / `bayesirf create` write IRF state |
| Printed output | Estimation header (`DSGE model` or `First-order DSGE model`, sample range, `Number of obs`, `Log likelihood`, constraints), coefficient table with `/structural` section and `sd(e.<state>)` rows (no `z`/`P>|z|` for shock SDs), and `solve`/`noidencheck`/stability notes |
| Errors | Missing `tsset` (`r(111)`/`r(459)`), missing required `observed()`/`exostate()` (`r(198)`), unsupported TS operator (`r(198)`), shock/observed count mismatch (`r(498)`), nonlinearity beyond `lintolerance` (`r(498)`), saddle-path stability failure (`r(498)`), Iskrev local identification failure (`r(498)`), steady-state failure (`r(498)`), missing estimates (`r(301)`) |
| Edge cases | Empty RHS on state equations `(F.z = , state)`; case-insensitive `F.`/`f.`/`F1.` lead operator; static equations producing infinite generalized eigenvalues; complex conjugate eigenvalues in AR(2)/higher-order models; constrained-only steady-state/policy/transition entries reported with missing delta-method SEs; `solve` skips optimization and reports missing SEs (and `ll = .` if unstable); missing observations in sample |

## Detailed semantics

### Structural form and linearization

- **`dsge`:** Equations are linear in control variables `y_t`, state variables `x_t`, and one-period-ahead expectations `E_t(y_{t+1})`, while allowing nonlinear scalar expressions over `{param}` and `{param=init}`. Forward-mode automatic differentiation extracts `F1, F2, F3, F4` such that `E_t(F1 x_{t+1} + F2 y_{t+1} + F3 x_t + F4 y_t) = 0`, checks linearity against `lintolerance` (default `1e-12`), and extracts the diagonal LHS scale matrix `B0` of state equations so `M = B0^{-1} C diag(sigma)`.
- **`dsgenl`:** Equations are general nonlinear expressions `E_t{f(x_{t+1}, y_{t+1}, x_t, y_t; theta)} = 0`. For each parameter vector `theta`, a deterministic steady state `(x*, y*)` solving `f(x*, y*, x*, y*; theta) = 0` is obtained via damped Newton–Raphson with backtracking (default tolerance `steadytolerance(1e-17)`). First-order perturbation differentiates `f` around `(x*, y*)`: log-linear mode (default) scales each derivative by `v*_j` (percentage deviations), whereas `linearapprox` uses unscaled derivatives (unit deviations).

### Variable and parameter ordering

- `dsge`: controls in equation order, states in equation order, shocks as non-`noshock` states in order, structural parameters in first-appearance order.
- `dsgenl`: states as `[endostate..., exostate...]`, controls as `[unobserved..., observed...]`, shocks as `[exostate...]`, structural parameters in first-appearance order.
- Parameter stripes use `/structural:<param>` and `/:sd(e.<state>)`.
- Default initial values: structural parameter `j` starts at `0.21 + 0.01 * j`, overridden by inline `{param=val}`, constraints, and `from(...)`. Shock SDs default to `1.0`.

### Rational expectations solver, Kalman filter, and identification

- Uses Klein (2000) real generalized Schur (QZ) decomposition of `(A, B) = ([F1, F2], [-F3, -F4])`, reordering generalized eigenvalues so all strictly stable eigenvalues (`|lambda| < 1`) appear in the top-left block.
- Saddle-path stability requires `k_stable == n_x`. When violated, estimation aborts with `r(498)` unless `solve` is specified (in which case eigenvalues are retained so `estat stable` can diagnose them and `ll = .`).
- Solution yields `y_t = G x_t` (policy matrix) and `x_{t+1} = H x_t + M e_{t+1}` (transition matrix and shock impact matrix).
- Stationary state covariance `Sigma_x` solves `Sigma_x = H Sigma_x H' + M M'`. The Kalman filter computes the Gaussian log-likelihood over the sample (demeaned unless `nodemean`), one-step and filtered states, MSEs, and dynamic forecasts.
- Local identification follows Iskrev (2010): central-difference Jacobian of stacked theoretical autocovariances `[vech(Gamma_0); vec(Gamma_1); ...; vec(Gamma_20)]` with respect to free parameters, inspected via SVD against `idtolerance` (default `1e-6`).

### Estimation and inference

- Linear constraints `constraints(numlist)` project onto the null space `theta = theta_0 + T psi`.
- Default optimization strategy is `technique(bfgs 5 nr)` with Armijo backtracking keeping iterates in the stable/feasible domain, switching to modified Newton–Raphson with damping when non-concave.
- `vce(oim)` computes the inverse negative Hessian projected through constraints; `vce(robust)` computes the sandwich covariance using per-observation central-difference log-likelihood scores with the `N / (N - 1)` finite-sample multiplier (matching `[P] _robust` and Stata 19 Kalman-filter QML).
- Delta method supplies SEs, z-stats, p-values, and CIs for `estat policy`, `estat transition`, `estat steady`, `estat covariance`, and `irf create`.

## Returned results contract

### `dsge` and `dsgenl` (`e()`)

- **Scalars:** `e(N)`, `e(k)`, `e(k_eq)`, `e(k_dv)`, `e(k_state)`, `e(k_control)`, `e(k_shock)`, `e(k_observed)`, `e(k_stable)`, `e(ll)`, `e(tmin)`, `e(tmax)`, `e(rank)`, `e(ic)`, `e(rc)`, `e(converged)`.
- **Macros:** `e(cmd)` (`dsge` or `dsgenl`), `e(cmdline)`, `e(depvar)`, `e(state)`, `e(control)`, `e(observed)`, `e(shock)` (`dsgenl`), `e(title)`, `e(tvar)`, `e(tmins)`, `e(tmaxs)`, `e(tsfmt)`, `e(vce)`, `e(vcetype)`, `e(opt)`, `e(method)`, `e(idencheck)` (`passed`/`failed`/`skipped`), `e(technique)`, `e(properties)` (`b V`), `e(estat_cmd)`, `e(predict)`, `e(marginsnotok)`.
- **Matrices:** `e(b)`, `e(V)`, `e(V_modelbased)`, `e(Cns)`, `e(ilog)`, `e(eigenvalues)`, `e(gradient)`, `e(shock_coeff)`, `e(transition)`, `e(policy)`, `e(steady)` (`dsgenl`).
- **Functions:** `e(sample)`.
- **`r()`:** `r(table)` (updated on replay).

### Postestimation commands

- `estat policy [, compact post level(#) display_options]`: stores `r(policy)`, `r(b)`, `r(V)` (and `e(policy)`, `e(b)`, `e(V)`, `e(properties)` when `post` is specified).
- `estat transition [, compact post level(#) display_options]`: stores `r(transition)`, `r(b)`, `r(V)` (and `e()` counterparts with `post`).
- `estat stable`: stores `r(stable)` (`1`/`0`) and `r(eigenvalues)`.
- `estat steady [, compact post level(#) display_options]`: `dsgenl` only; stores `r(steady)`, `r(b)`, `r(V)` (and `e()` counterparts with `post`).
- `estat covariance [varlist] [, addcovariance(clistc) nocovariance post level(#) display_options]`: stores `r(b)`, `r(V)` (and `e()` counterparts with `post`). Note: for lagged cross-covariances `cov(y, L.c)` vs `cov(c, L.y)` in `dsgeestatcovariance.pdf` Example 4, Stata 19's published output prints the symmetrized average `1.000102` for both with transposed SEs (`0.2569841` and `0.1561667`). Dodo computes the exact analytic formulas `g_y' H Sigma_x g_c = 0.5454670 (SE 0.1561661)` and `g_c' H Sigma_x g_y = 1.4547329 (SE 0.2569833)`, independently confirmed by R (`geigen`/`KFAS`/`numDeriv` and 500k-draw Monte Carlo).
- `predict [type] {stub* | newvars} [if] [in] [, xb | states rmse(...) dynamic(time) smethod(onestep|filter)]`: one-step, filtered, and dynamic state-space predictions plus RMSEs.
- `irf set|create|graph|ograph|table|cgraph|ctable|dir|describe|drop`: impulse responses for `dsge` and `dsgenl` with delta-method SEs/CIs.
- `forecast estimates` / `forecast solve`: dynamic DSGE forecasts seeded by Kalman-filtered states through `begin - 1`.
- `bayes: dsge` / `bayes: dsgenl` + `bayesirf set|create|graph`: AMH MCMC using the exact Klein + Kalman log-likelihood with required explicit priors on structural parameters and default `igamma(0.01, 0.01)` on shock SDs.

## Verification test cases

Maintained under `tests/r/manual-dsge/` covering all command entries (`test-001`–`test-009`), worked Intro entries (`test-010`–`test-030`), independent R oracle cross-checks (`test-031-r-oracle.R` using `stats::arima`, `geigen`, `KFAS`, and `numDeriv`), and deep-audit regression tests (`test-032-audit-regressions.R`) from the Stata 19 DSGE Reference Manual, using `rates2.dta` and `usmacro2.dta` fetched on demand.
