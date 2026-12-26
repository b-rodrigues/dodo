# Reusing Rust Numerical Crates in Dodo

Status: **design note for future work** (no math/stats dependencies added yet).

Dodo currently keeps its dependency footprint in [Cargo.toml](../Cargo.toml)
minimal—I/O, CLI, regex, serialization, and `.dta` handling only—with all
linear algebra, special functions, probability distributions, and MLE
optimizers implemented directly in [`src/regression/`](../src/regression/).

This document outlines **which** parts are good candidates to delegate to
battle-tested Rust crates later, **which** parts should stay custom for Stata
compatibility, and **how** to migrate incrementally without breaking parity.

## Recommended Strategy: Hybrid

Do not try to replace whole Stata commands or estimators with generic crates.
Instead, keep a thin custom layer for Stata semantics and consider replacing
only the **low-level numerical kernels** underneath [`src/regression/math.rs`](../src/regression/math.rs)
and [`src/regression/linear.rs`](../src/regression/linear.rs).

### Keep custom (do not replace)
- **Estimator formulas & conventions:** degrees-of-freedom adjustments,
  small-sample corrections, tie handling, missing-value semantics (`.` and
  `.a`..`.z`), `aweight`/`fweight`/`pweight`/`iweight` rules, collinear-term
  omission order, and Stata-specific CIs/tests (e.g., Cornfield,
  Robins-Breslow-Greenland, Tarone, Breslow-Day, Fisher-Freeman-Halton,
  Beyer control-chart constants).
- **Stata-compatible PRNG:** Stata's exact generators (`kiss64`, `mt64`, etc.)
  if/when bit-for-bit reproducible seeds are required.
- **MLE outer loops where Stata quirks matter:** modified Newton-Raphson with
  `not concave` stepping, analytical gradients/Hessians, `OIM`/`OPG`/robust
  sandwich covariance (`e(V)`), and `e(sample)` handling.

### Good candidates to delegate later

| Area | Current home | Candidate crate | Why / notes |
|---|---|---|---|
| Dense linear algebra (QR, SVD, Cholesky, eigendecomposition, linear solves, inversion) | `jacobi_eigen_symmetric`, `solve_linear_system`, `invert_matrix` in `src/regression/math.rs`; QR in `src/regression/linear.rs` | **`faer`** (preferred) or `nalgebra` | Pure Rust (no C/LAPACK/OpenBLAS toolchain issues in Nix). Stronger conditioning and performance on large or nearly collinear design matrices, plus rank-revealing QR/SVD for collinearity dropping and `factormat`/PCA. |
| Special functions & distribution tails | `normal_cdf`, `normal_inv_cdf`, `t_two_sided_p`, `t_inv_two_sided`, `f_sf`, `f_inv`, `chi2_sf` in `src/regression/math.rs` (plus local `ln_gamma`, incomplete beta/gamma, bivariate normal CDF) | **`statrs`** and/or **`libm`** (or `cephes`-derived pure-Rust helpers) | Pure Rust. Reduces hand-rolled tail-precision risk in extreme probabilities, though **`statrs` must be verified against R's `libRmath`** before replacing any function—some crates differ in extreme tails or edge inputs (`df`, `x = 0`, `Inf`). |
| Unconstrained / box-constrained optimization (optional) | Per-estimator loops in `src/regression/*.rs` | **`argmin`** | Useful if adding complex new MLE/GMM/NLS estimators where writing line search + BFGS/L-BFGS/trust-region by hand becomes repetitive. Keep custom Newton-Raphson for models that rely on Stata's exact concavity/iteration rules. |

## Licensing and Nix Considerations

- Dodo is licensed **`EUPL-1.2`**. Verify that any added crate uses a compatible
  permissive license (typically `MIT` or `Apache-2.0`; `faer`, `nalgebra`,
  `statrs`, `libm`, and `argmin` are MIT/Apache-2.0—recheck exact versions when
  adding).
- Prefer **pure-Rust** crates with default features trimmed (`default-features = false`
  where appropriate) so `nix develop` and reproducible Nix builds do not need
  system LAPACK/BLAS/GSL/Fortran toolchains.
- Avoid pulling in heavy transitive dependency trees for a single function.

## Incremental Migration Playbook

1. **Wrap before replacing.** Keep Dodo's existing public kernel signatures
   (`solve_linear_system`, `invert_matrix`, `jacobi_eigen_symmetric`, `normal_cdf`,
   `normal_inv_cdf`, `t_two_sided_p`, `t_inv_two_sided`, `f_sf`, `f_inv`, `chi2_sf`)
   in `src/regression/math.rs` as the sole call boundary. Avoid leaking crate
   types (`faer::Mat`, `nalgebra::DMatrix`, etc.) into `src/interpreter/`.
2. **One subsystem per PR/commit.** Migrate a single kernel family at a time
   (for example: first `jacobi_eigen_symmetric` + `invert_matrix` -> `faer`, then
   distribution tails if warranted).
3. **Verify numerically before cutting over.**
   - Run `cargo test -p dodo`.
   - Cross-check extreme values (e.g., `p = 1e-12`, `1 - 1e-12`, `df = 1`,
     `df = 1e6`, singular/near-singular matrices, negative eigenvalues) against
     R's `libRmath` / `haven` oracle harness (`Rscript tests/r/testthat.R`).
   - Run the affected `tests/r/manual-base/` tests and
     `Rscript scripts/audit-manual-coverage.R` with no regression in pass counts
     or tolerances.
4. **Never loosen tolerances to pass a migration.** If a crate disagrees with
   Stata or R's `libRmath` beyond expected floating-point rounding, investigate
   the exact formula/tail branch instead of widening test assertions.
5. **Re-check compile time and binary size.** Keep feature flags minimal (e.g.,
   for `faer`, enable only the `linalg` modules actually needed).
6. **Keep `Cargo.lock` and Nix config in sync.** If `flake.nix` vendors or
   hashes Cargo dependencies via `Cargo.lock`, update it cleanly in the same
   change.

## When to Pull the Trigger

Leave the current zero-math-deps implementation alone until one of these concrete
triggers appears:
- A manual/oracle test fails due to numerical instability or precision loss in
  hand-rolled QR/SVD/inversion/eigendecomposition.
- Large datasets hit noticeable runtime bottlenecks in dense matrix ops.
- A new subsystem (e.g., `factormat`, `pca`, `sem`, large `gmm`, noncentral
  distributions) makes hand-rolling the underlying kernel clearly riskier than
  adopting `faer` or `statrs`.
