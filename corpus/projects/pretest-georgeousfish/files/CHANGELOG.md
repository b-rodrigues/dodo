# Changelog

All notable changes to `pretest` will be documented in this file.

Format: [Keep a Changelog](https://keepachangelog.com/en/1.0.0/)
Versioning: [Semantic Versioning](https://semver.org/spec/v2.0.0.html)

## [0.1.4] - 2026-07-06

### Changed

- **`ado/_pretest_graph.ado`**: the event-study diagnostic plot is now rendered in grayscale by default, so that graphs match the *Stata Journal* `sj`/`stsj` scheme and the journal's black-and-white figure requirement. Series are distinguished by gray shade, marker symbol, and line pattern rather than hue: pre-treatment violations (medium-gray circles), post-treatment DID estimates (dark-gray squares, hollow when the pretest fails), conventional CI (gray hollow circles), conditional CI (black diamonds), and threshold lines (light-gray short dashes). All colors remain user-overridable through the existing `CI_opt_*`, `MARKER_opt_*`, and `LINE_opt_m` options. No change to any estimate, stored result, or inference.

---

## [0.1.3] - 2026-04-18

### Fixed

- **`mata/_pretest_main.mata` (Step 12)**: `e(S_pre_se)` is now evaluated on the coordinate frame that matches the reported severity (BUG-025). In `overall` mode the Delta-method standard error is computed from the cumulative violation vector `nubar_vec` and the transformed covariance `Sigma_nubar = A * Sigma_nu * A'` (extracted as the upper-left block of the already-transformed `Sigma_hat_overall`). Prior to this fix the routine always passed iterative-frame `nu_vec` and `Sigma_nu`, so `e(S_pre_se)` was numerically identical across `iterative` and `overall` calls on the same sample. `iterative` mode is unchanged.

### Notes

- No other stored results are affected; only `e(S_pre_se)` in `overall` mode changes numerically. For the Proposition 99 panel (n = 1,209, T_pre = 19, T_post = 12, M = 5, p = 2) `e(S_pre_se)` under `overall` changes from 43.589 (old, equal to the iterative value) to 181.205 (corrected overall-frame value). Iterative-mode and `delta_bar` / CI scalars remain identical.
- Accompanying Stata Journal paper `stlog` block for Step 4 of the Proposition 99 worked example has been regenerated against v0.1.3.

---

## [0.1.2] - 2026-04-17

### Changed

- **`_pretest_output.ado`**: display labels converted to pure ASCII (e.g. `Alpha:`, `Kappa:`, `Severity (S_pre)`, `delta_bar (vs t0)`, `phi = 1{S_pre > M}`, `CI = delta_bar +/- {kappa*S_pre + f(a,S)/sqrt(n)}`) to avoid SMCL rendering issues on non-UTF8 locales and in log files; `t0` now shows the calendar value rather than the internal 1-based index
- **`_pretest_output.ado`**: `S_pre` precision tightened from 4 decimals to 3 decimals in the Pre-Test Results block to match the scale of the statistic reported in the paper stlog

### Added

- **`_pretest_output.ado`**: new `SE(S_pre)` display line below `Severity (S_pre)` reporting the delta-method standard error of the severity estimate (value passed through from `pretest.ado` via the new `sdpre()` option)
- **`pretest.ado`**: pipes the previously stored `e(S_pre_se)` through to `_pretest_output` via a new internal `sdpre()` option (no public syntax change)

### Notes

- No changes to estimators, interval constructions, or stored results; all `e()` scalars and macros continue to match v0.1.1 numerically
- Accompanying Stata Journal paper aligned with package output: Theorem 2 coverage target stated as the onset-relative DID summary delta_bar, with a remark connecting to the ATT under the onset normalization

---

## [0.1.1] - 2026-04-02

### Fixed

- **`_pretest_graph.ado`**: `saving("file.png", replace)` syntax now correctly parses the filename and replace flag; previously produced a malformed `.gph` file with `, replace` embedded in the filename (BUG-017)
- **`_pretest_output.ado`**: footer note "PASS means φ=0 (extrapolation justified)" is now suppressed when `phi` is missing (data-invalid / no-decision path); replaced with "pre-test decision unavailable (data issue)" (BUG-019)
- **`examples/example_prop99.log`**: regenerated to include all four analyses, remove stale "Coverage check passed" text, and eliminate graph-generation error messages (BUG-016)

---

## [0.1.0] - 2025-12-22

### Added

**Core functionality**

- DID estimators for δ̂ₜ and ν̂ₜ (Section 2.1)
- Severity measurement with *p*-norm, *p* ∈ [1, ∞] (Section 3.1)
- κ constant with closed-form solutions (Section 3.2, Proposition 1)
- ψ function for Monte Carlo critical values (Section 5.1)
- Conditionally valid confidence intervals (Section 5.1, Theorem 2)

**Stata interface**

- Complete command syntax with required and optional arguments
- Formatted output display following Stata conventions
- Comprehensive return values in `e()`
- Event study visualization
- SMCL help documentation (`help pretest`)

**Two violation modes**

- Iterative (default): CI = δ̄̂ ± {κ · Ŝₚᵣₑ + f(α, Σ̂) / √n}
- Overall (Appendix C): CI = δ̄̂ ± {Ŝᐩₚᵣₑ + fᐩ(α, Σ̂ᐩ) / √n}

**Additional features**

- Cluster-robust standard errors
- Coverage simulation command (`pretest_coverage`)

### Requirements

- Stata 17.0 or later
