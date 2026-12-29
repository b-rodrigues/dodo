# Command spec: `meta meregress`, `meta multilevel`, `meta mvregress`, and postestimation (`estat group`, `estat heterogeneity`, `estat recovariance`, `estat sd`, `predict`)

- **Manual references:**
  - <https://www.stata.com/manuals/metametameregress.pdf>
  - <https://www.stata.com/manuals/metametamultilevel.pdf>
  - <https://www.stata.com/manuals/metametamepostestimation.pdf>
  - <https://www.stata.com/manuals/metametamvregress.pdf>
  - <https://www.stata.com/manuals/metametamvregresspostestimation.pdf>
  - <https://www.stata.com/manuals/metaestatgroup.pdf>
  - <https://www.stata.com/manuals/metaestatheterogeneityme.pdf>
  - <https://www.stata.com/manuals/metaestatheterogeneitymv.pdf>
  - <https://www.stata.com/manuals/metaestatrecovariance.pdf>
  - <https://www.stata.com/manuals/metaestatsd.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class` estimation commands and `r-class` / dataset-writing postestimation commands

## Summary

| Command | Specification |
| --- | --- |
| `meta meregress` | Nested G-level linear mixed-effects meta-regression with `\|\| level: [varlist [, cov()]]`, known `essevariable()` / `esvarvariable()`, `reml` (default) or `mle`, `variance` / `stddeviations` |
| `meta multilevel` | Random-intercept shorthand with `relevels(varlist [, sd() \| variance()])` |
| `meta mvregress` | Multivariate meta-regression with arbitrary missing outcomes, `wcovvariables()` or `wsevariables()` + `wcorrelations()`, `fixed`, `random(reml\|mle\|jwriley [, covariance() se(jriley\|truncjriley)])` |
| `estat group` | Nesting summary table (groups, min/avg/max observations per group) |
| `estat heterogeneity` | ME: Cochran `Q_M` + multilevel Higgins–Thompson `I2_HT` (`H2_HT`; random-intercepts models only). MV: Cochran (`I2_Q`, `H2_Q`, `H2`), Jackson–White–Riley (`I2_JWR`, `R_JWR`, `H2_JWR = R_JWR^2`, unscaled by `q_JR`; `jwriley(subvars)` updates `r()` to the subset values and returns `r(111)` for unknown outcomes), and White (`I2_W`, `H2_W`) |
| `estat recovariance` | Displays estimated random-effects covariance/correlation matrices (`correlation`, `relevel()`/`rl()`; returns `r(198)` for unknown levels) |
| `estat sd` | Transforms random-effects parameters to SD/correlation or variance/covariance display (`variance`, `post` with matching delta-method `e(V)` and stripes) |
| `predict` | Supports `[if]`/`[in]` qualifiers, `xb`, `stdp`, `fitted`, `residuals`, `rstandard`, `reffects` (BLUPs), `reses(..., [comparative \| diagnostic])`, and multi-equation `stub*` expansion after `meta mvregress` |

## Detailed semantics

- **Likelihood conventions**:
  - `meta meregress` and `meta multilevel` maximize the Harville REML profile log-likelihood (including `+0.5 * log|X' X|`), matching both Stata 19 and `metafor::rma.mv`.
  - `meta mvregress` omits `+0.5 * log|X' X|` from the REML log-likelihood (matching Stata 19; `mixmeta::logLik()` includes it). Unstructured covariance requires at least 2 jointly observed studies per outcome pair (`r(459)`).
- **Random-effects covariance structures**:
  - `meta meregress` supports `independent`, `identity`, `exchangeable`, `unstructured`, and `custom matname` (SDs on diagonal, correlations off-diagonal; `.` denotes unique free parameters and `.a`–`.z` denote shared free parameters). Unstructured covariances with dimension ≥ 3 optimize over an unconstrained log-Cholesky parameterization `G = L L'` and transform estimates and OIM covariance back to Stata `(lns, atr)` stripes via the finite-difference Jacobian.
  - `meta mvregress` supports `unstructured`, `independent`, `exchangeable`, `identity`, and `fixed(matname)`, emitting Stata-standard `lns1_1_*` / `atr1_1_*_*` stripes. `wcorrelations()` validates scalar/numlist/`d×d` matrix/upper-triangular vector inputs for bounds, symmetry, unit diagonal, conformability (`r(503)`), and positive definiteness (`r(506)`).
  - `meta meregress`, `meta multilevel`, and `meta mvregress` perform listwise deletion on missing fixed-effects covariates, random-slope covariates, and missing group identifiers prior to constructing nested cluster IDs. `meta regress`, `meta meregress`, `meta multilevel`, and `meta mvregress` persist full state inside `.ster` files via `estimates save` / `estimates use`.
- **Jackson–White–Riley (2013) MM estimator (`random(jwriley)`)**:
  - Uses the exact matrix method-of-moments formulation (`W`, `H`, `M = I - H`, block-trace `Q` and `B`, linear system `tBA * vec(Psi) = vec(Q - btrB)`, symmetrization, and spectral PSD truncation), matching both Stata 19 and `mixmeta(..., method="mm")` identically across complete and incomplete outcomes.
- **Jackson–Riley (2014) SE adjustment (`se(jriley|truncjriley)`)**:
  - Scales coefficient covariance by `q_JR = r' V^{-1} r / (N - P_tot)` (or `max(1, q_JR)` for `truncjriley`) with Student-*t* / *F* inference. For the overall model *F* test under `se(jriley)`, Stata 19 floors the scaling factor at `max(1, q_JR)` while individual coefficient SEs use `q_JR` directly; Dodo matches this behavior.

## Documented verified discrepancies with Stata 19

1. **`meta me postestimation` diagnostic SE (`se_u3`) on `schoolcal.dta`**:
   - Stata 19's printed table reports `0.07071818, ...` for the district-level diagnostic SE, which contradicts both `metafor::ranef()` and Stata 19's own Methods & formulas identity `Var_diag(u_hat) = G Z' P Z G = G - Var_comp(u_hat)`. Across all 11 districts, `Var_diag - stata_se^2 == 0.032325427 == G_district - G_school` to 9 decimal places (indicating Stata 19 subtracted `G_school` instead of `G_district` when converting from comparative to diagnostic variance). Dodo implements the mathematically exact formula (`0.1932006, 0.2150046, 0.2256867, 0.2195831, 0.2059978`), verified against `metafor::rma.mv`.
2. **`meta meregress` Example 5 (`schoolcal.dta` random slopes, independent covariance)**:
   - Verified bimodal in R (`optim` + `numDeriv`): Stata 19's EM→NR trajectory stops at a local REML maximum (`ll = -7.209530`, `sd = (0.03353, 0.06437, 0.18081)`, `b = (0.00960, 0.16096)`), whereas Dodo's multi-start BFGS locates the strictly higher global REML maximum (`ll = -7.181389`, `sd = (0.01772, 0.21924, 0.18077)`, `b = (0.00596, 0.18058)`).

## Verification test cases

- [test-017-metameregress.R](../../tests/r/manual-meta/test-017-metameregress.R) through [test-026-estatsd.R](../../tests/r/manual-meta/test-026-estatsd.R)
- [test-027-r-oracles.R](../../tests/r/manual-meta/test-027-r-oracles.R) (`metafor::rma.mv` and `mixmeta`)
