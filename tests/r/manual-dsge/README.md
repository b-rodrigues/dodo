# Stata DSGE Reference Manual example tests

These tests walk the table of contents of the
[Stata 19 Dynamic Stochastic General Equilibrium Models Reference Manual](https://www.stata.com/bookstore/dynamic-stochastic-general-equilibrium-reference-manual/)
command by command and worked-example entry by entry. Each entry maps to a
dedicated test file reproducing the manual's Stata commands faithfully and
checking printed output, stored results (`e()`/`r()`), error return codes, and
exported SVG graphs.

Datasets (`rates2.dta`, `usmacro2.dta`) are downloaded on demand into the
gitignored `tests/r/manual-dsge/data/` cache from
<https://www.stata-press.com/data/r19/dsge.html>.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-dsge/runner.R'
```

## Index

| # | TOC entry | Manual PDF | Test file | Notes |
| --- | --- | --- | --- | --- |
| 1 | `dsge` | <https://www.stata.com/manuals/dsgedsge.pdf> | `test-001-dsgedsge.R` | Syntax, options, `e()`/`r()` contract, replay |
| 2 | `dsge postestimation` | <https://www.stata.com/manuals/dsgedsgepostestimation.pdf> | `test-002-dsgedsgepostestimation.R` | `predict`, `estat`, `irf`, `forecast`, `nlcom`, `test`, `testnl`, `lrtest` |
| 3 | `dsgenl` | <https://www.stata.com/manuals/dsgedsgenl.pdf> | `test-003-dsgedsgenl.R` | Nonlinear syntax, required options, `linearapprox`, `e()` contract |
| 4 | `dsgenl postestimation` | <https://www.stata.com/manuals/dsgedsgenlpostestimation.pdf> | `test-004-dsgedsgenlpostestimation.R` | `predict`, `estat`, `irf`, `forecast`, `estimates` |
| 5 | `estat covariance` | <https://www.stata.com/manuals/dsgeestatcovariance.pdf> | `test-005-dsgeestatcovariance.R` | All 4 manual examples + `nocovariance`, `post`, `level(90)` (Example 4 `cov(y,L.c)`/`cov(c,L.y)` assert exact R-verified analytic values rather than Stata 19's symmetrized `1.000102`) |
| 6 | `estat policy` | <https://www.stata.com/manuals/dsgeestatpolicy.pdf> | `test-006-dsgeestatpolicy.R` | Default, `compact`, `post`, `level(90)` |
| 7 | `estat stable` | <https://www.stata.com/manuals/dsgeestatstable.pdf> | `test-007-dsgeestatstable.R` | Stable & unstable eigenvalues, `r(stable)`, `r(eigenvalues)` |
| 8 | `estat steady` | <https://www.stata.com/manuals/dsgeestatsteady.pdf> | `test-008-dsgeestatsteady.R` | Default, `compact`, `post`, `level(90)`, `r(steady)`, `r(b)`, `r(V)` |
| 9 | `estat transition` | <https://www.stata.com/manuals/dsgeestattransition.pdf> | `test-009-dsgeestattransition.R` | Default, `compact`, `post`, `level(90)` |
| 10 | Intro 1 | <https://www.stata.com/manuals/dsgeintro1.pdf> | `test-010-dsgeintro1.R` | `rates2.dta`, nonlinear & linear NK, `nlcom`, `estat`, `irf`, `forecast`, `tsline` |
| 11 | Intro 2 | <https://www.stata.com/manuals/dsgeintro2.pdf> | — | Syntax guide (covered by command & intro tests) |
| 12 | Intro 3a | <https://www.stata.com/manuals/dsgeintro3a.pdf> | `test-011-dsgeintro3a.R` | Linear New Keynesian model + `predict` + `tsline` |
| 13 | Intro 3b | <https://www.stata.com/manuals/dsgeintro3b.pdf> | `test-012-dsgeintro3b.R` | 9-eq New Classical RBC `solve`, `irf ograph` |
| 14 | Intro 3c | <https://www.stata.com/manuals/dsgeintro3c.pdf> | `test-013-dsgeintro3c.R` | Financial frictions model, `estat policy`, `irf` |
| 15 | Intro 3d | <https://www.stata.com/manuals/dsgeintro3d.pdf> | `test-014-dsgeintro3d.R` | Nonlinear NK model, `estimates table`, constraint invariance |
| 16 | Intro 3e | <https://www.stata.com/manuals/dsgeintro3e.pdf> | `test-015-dsgeintro3e.R` | Nonlinear RBC, `estat steady`/`covariance`, `nlcom`, `graph combine` |
| 17 | Intro 3f | <https://www.stata.com/manuals/dsgeintro3f.pdf> | `test-016-dsgeintro3f.R` | Stochastic growth model, log-linear vs `linearapprox` |
| 18 | Intro 4a | <https://www.stata.com/manuals/dsgeintro4a.pdf> | `test-017-dsgeintro4a.R` | Shock on control variable `(F.z = , state)` |
| 19 | Intro 4b | <https://www.stata.com/manuals/dsgeintro4b.pdf> | `test-018-dsgeintro4b.R` | Lag of control variable (with `f.p` and `noshock`) |
| 20 | Intro 4c | <https://www.stata.com/manuals/dsgeintro4c.pdf> | `test-019-dsgeintro4c.R` | Lag of state variable (AR(2)) |
| 21 | Intro 4d | <https://www.stata.com/manuals/dsgeintro4d.pdf> | `test-020-dsgeintro4d.R` | Two-period-ahead expectation |
| 22 | Intro 4e | <https://www.stata.com/manuals/dsgeintro4e.pdf> | `test-021-dsgeintro4e.R` | Second-order lag of control variable |
| 23 | Intro 4f | <https://www.stata.com/manuals/dsgeintro4f.pdf> | `test-022-dsgeintro4f.R` | Observed exogenous variable (`1973q2 thru 2015q4`, `N=171`) |
| 24 | Intro 4g | <https://www.stata.com/manuals/dsgeintro4g.pdf> | `test-023-dsgeintro4g.R` | Correlated state variables |
| 25 | Intro 5 | <https://www.stata.com/manuals/dsgeintro5.pdf> | `test-024-dsgeintro5.R` | Stability error `r(498)`, `estat stable`, `from(gamma=1.2)` |
| 26 | Intro 6 | <https://www.stata.com/manuals/dsgeintro6.pdf> | `test-025-dsgeintro6.R` | Iskrev identification failure `r(498)`, constraint fix |
| 27 | Intro 7 | <https://www.stata.com/manuals/dsgeintro7.pdf> | `test-026-dsgeintro7.R` | Inline initials, `from(ivalues, copy)`, constrained warm-start |
| 28 | Intro 8 | <https://www.stata.com/manuals/dsgeintro8.pdf> | `test-027-dsgeintro8.R` | Wald tests vs LR invariance under nonlinear transforms |
| 29 | Intro 9 | <https://www.stata.com/manuals/dsgeintro9.pdf> | `test-028-dsgeintro9.R` | Bayesian AR(1), `twoway function betaden`, `bayesgraph diagnostics` |
| 30 | Intro 9a | <https://www.stata.com/manuals/dsgeintro9a.pdf> | `test-029-dsgeintro9a.R` | Bayesian NK, `bayesstats`, `bayesgraph`, `block()`, `bayesirf` |
| 31 | Intro 9b | <https://www.stata.com/manuals/dsgeintro9b.pdf> | `test-030-dsgeintro9b.R` | Bayesian stochastic growth `dsgenl`, `bayesstats`, `bayesgraph`, `bayesirf` |
| — | R oracle cross-checks | — | `test-031-r-oracle.R` | 12 independent R oracles (`stats::arima`, `geigen`, `KFAS`, `numDeriv`, 2D quadrature) verifying R == Stata 19 == Dodo: AR(1) MLE, linear NK MLE/QZ/`nlcom`/`KFS`, 9-eq RBC & stochastic growth, nonlinear RBC covariances, Wald/LR tests, linear & nonlinear IRFs + 95% CIs, full-sample Kalman trajectories/RMSE/`dynamic()`, exact Bayesian AR(1) quadrature, `vce(robust)` sandwich VCE & `nodemean`, nonlinear NK & `estat steady` SEs, `estat stable` eigenvalues & Iskrev SVD rank, and multi-state/non-diagonal models (Intro 3c, 4c, 4f, 4g) |
| — | Deep-audit regression tests | — | `test-032-audit-regressions.R` | Multi-parameter constraints & stale `_b[]` isolation, decimal-scaled AR(1) SEs, zero steady state `dsgenl` + `estat steady, post`, mixed `forecast solve`, `predict double`/partial/`r(103)`, interior time-gap padding, `e(technique)`/`e(rc)=430`/`irf drop`/linearity errors/`clear all`, `bayes: dsge` qualifiers & constraints, default `bayesirf` impulse |
