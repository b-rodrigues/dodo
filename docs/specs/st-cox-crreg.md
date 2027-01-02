# Command spec: Cox proportional hazards, competing risks, and diagnostics (`[ST]` Tier B/C)

- **Manual references:**
  - `stcox`: <https://www.stata.com/manuals/ststcox.pdf>
  - `stcox postestimation`: <https://www.stata.com/manuals/ststcoxpostestimation.pdf>
  - `stcox PH-assumption tests` (`estat phtest`, `stphplot`, `stcoxkm`): <https://www.stata.com/manuals/ststcoxph-assumptiontests.pdf>
  - `stcrreg`: <https://www.stata.com/manuals/ststcrreg.pdf>
  - `stcrreg postestimation`: <https://www.stata.com/manuals/ststcrregpostestimation.pdf>
  - `stcurve`: <https://www.stata.com/manuals/ststcurve.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class` (`stcox`, `stcrreg`), `r-class` (`estat phtest`, `estat concordance`), graphics (`stphplot`, `stcoxkm`, `stcurve`, `estat gofplot`)

## Summary

- **`stcox`** fits continuous-time Cox proportional hazards models on `stset` data using Breslow, Efron, exact marginal (`exactm`), or exact partial (`exactp`) tie handling. Supports `strata()`, `shared()` gamma frailty (profiled marginal likelihood with `chibar2(01)` LR test), `offset()`, `tvc()`/`texp()`, `estimate`, `nohr`, `vce(oim|robust|cluster)`, `fweight`/`iweight`/`pweight`, and replay.
- **`stcox` postestimation**:
  - `predict` generates `xb`, `stdp`, `hr`, `basesurv`, `basechazard`, `basehc`, `mgale`, `csnell`, `deviance`, `ldisplace`, `lmax`, `effscore`, `scores`, `schoenfeld`, and `scaledsch`. For multiple-record `id()` data without `partial`, subject-level `ldisplace`, `lmax`, and `deviance` are stored on each subject's final record (computed from exact Cholesky + cyclic Jacobi eigen-decomposition of the score matrix).
  - `estat phtest [, detail rank log km tvc]` performs Grambsch–Therneau scaled Schoenfeld residual tests globally and per covariate.
  - `estat concordance [, harrell gonen]` computes Harrell's C (including tie pairs where `d[i] != d[j]`) and Gönen–Heller's K (over unordered pairs).
  - `estat gofplot [, stratify]` plots the Nelson–Aalen cumulative hazard of Cox–Snell residuals against the 45-degree reference line.
  - `stphplot` and `stcoxkm` render log-log survival diagnostic plots and observed Kaplan–Meier vs Cox-predicted curves as SVG.
- **`stcrreg`** fits Fine–Gray subdistribution hazard competing-risks regression with `compete()`, `tvc()`/`texp()`, `strata()`, `offset()`, `noshr`, `vce(robust|cluster)`, and weights (`fweight`/`iweight`/`pweight`). Non-final non-event records with `id()` are treated as TVC transitions (`status = 3`) rather than censoring. Inverse-probability-of-censoring weights use strict boundaries (`< u - 1e-12`), `G/(G-1)` sandwich scaling, and `sqrt(w_i) * u_i` cluster score scaling for `iweight`/`fweight`.
- **`stcrreg` postestimation**: `predict` supports `shr`, `xb`, `stdp`, `basecif`, `basecsh`, `schoenfeld`, `scores`, and `stcurve, cif|cumhaz` supports `at()`/`at1()`/`at2()`.
- **`stcurve`** plots `survival`, `hazard`, `cumhaz`, or `cif` for active `[ST]` models with `at()`/`at1()`/`at2()`, `range()`, and covariate validation returning `r(322)` when an unknown variable is named.

## Returned results contract

- `stcox` stores `e(cmd)` (`"stcox"`), `e(N)`, `e(N_sub)`, `e(N_fail)`, `e(risk)`, `e(ll)`, `e(ll_0)`, `e(chi2)`, `e(p)`, `e(df_m)`, `e(ties)`, `e(b)`, `e(V)`, and `e(sample)` (plus `e(theta)`, `e(se_theta)`, `e(ll_c)`, `e(chi2_c)`, `e(p_c)` under `shared()`).
- `stcrreg` stores `e(cmd)` (`"stcrreg"`), `e(N)`, `e(N_sub)`, `e(N_fail)`, `e(N_compete)`, `e(N_cens)`, `e(ll)`, `e(chi2)`, `e(p)`, `e(b)`, `e(V)`, and `e(sample)`.
- `estat phtest` stores `r(chi2)`, `r(df)`, `r(p)`, and `r(phtest)` matrix.
- `estat concordance` stores `r(C)` / `r(K)`, `r(se)`, `r(n_pairs)`, `r(n_concord)`, `r(n_discord)`, `r(n_tied)`.

## Verification

- Oracle manual suites: [test-013-stcox.R](../../tests/r/manual-st/test-013-stcox.R), [test-014-stcoxpostestimation.R](../../tests/r/manual-st/test-014-stcoxpostestimation.R), [test-015-stcrreg.R](../../tests/r/manual-st/test-015-stcrreg.R), [test-016-stcrregpostestimation.R](../../tests/r/manual-st/test-016-stcrregpostestimation.R), [test-017-stcurve.R](../../tests/r/manual-st/test-017-stcurve.R), [test-005-estatgofplot.R](../../tests/r/manual-st/test-005-estatgofplot.R).
- Independent R oracles: [test-045-r-oracles.R](../../tests/r/manual-st/test-045-r-oracles.R) (`survival::coxph`, `cmprsk::crr`).
