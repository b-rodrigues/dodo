# Deferred Stata 19 `[R]` Base Reference Manual Items

All numerical parity gaps across the `[R]` manual suite are resolved as of commit
`998f2dd`. The remaining failures listed below are strictly non-numerical
(formatting/printing differences, test-side label/index expectations, or
implementation-architecture differences vs Stata's `.ado` library).

## Summary

| Test file | Failures | Category |
| --- | ---: | --- |
| [test-190-rmargins.R](../tests/r/manual-base/test-190-rmargins.R) | 2 | Printing (`count` thousands separators) |
| [test-309-rsuest.R](../tests/r/manual-base/test-309-rsuest.R) | 3 | Printing (`mlogit` iteration log lines) |
| [test-198-rmfp.R](../tests/r/manual-base/test-198-rmfp.R) | 8 | Printing (`stcox` header) & test-side `e(Fp_x*)` slot offset |
| [test-348-rwhich.R](../tests/r/manual-base/test-348-rwhich.R) | 2 | Architecture (`test` is built-in in Dodo, not `test.ado`) |

---

## Details

### 1. `test-190-rmargins.R` — `count` thousands separators (2 failures)

- **Lines 870, 956:** Expects `^\s*3,000\s*$` and `^\s*2,727\s*$` from `count`.
- **Reason deferred:** Dodo prints raw integers (`3000`, `2727`) for `count`. A
  repo-wide thousands-separator refactor was intentionally skipped because
  `coef_table::fmt_int_commas` is already applied in estimation tables and Stata
  itself does not apply commas uniformly across commands (e.g., `count` prints
  `3,000` while `correlate` prints `(obs=10351)`).

### 2. `test-309-rsuest.R` — `mlogit` iteration log (3 failures)

- **Lines 176–178:** Expects Stata's `Iteration 0: Log likelihood = -555.85446`,
  `Iteration 1: Log likelihood = -551.32973`, and
  `Iteration 2: Log likelihood = -551.32802` lines for `mlogit insure age male`.
- **Reason deferred:** Cosmetic optimization trace only; Dodo's final log
  likelihood, LR chi2, p-value, coefficients, and `suest` results all match.

### 3. `test-198-rmfp.R` — `stcox` header & test-side slot indexing (8 failures)

- **Lines 134, 222 (printing):** Expects `Entry time _t0` on its own header line
  in `stcox` output (separate from `Number of obs`).
- **Lines 156–157, 162–163, 170–171 (test-side off-by-one):** Checks
  `M2_FP_X5`/`M2_FP_X6`, `M2_FP_K5`/`M2_FP_K6`, and `M2_FD5`/`M2_FD6` expecting
  `x5`/`x6` (`-2 -1`/`.5`, df `4`/`2`), whereas Dodo stores `x4b` at slot 5
  (`"."`, df `0`), `x5` at slot 6 (`"-2 -1"`, df `4`), and `x6` at slot 7. The
  fractional-polynomial model selection itself (`zero()`/`catzero()`) passes.

### 4. `test-348-rwhich.R` — `which test` (2 failures)

- **Lines 36–37:** Expects `which test` to report a `test.ado` path and a
  `^*! version ` header line.
- **Reason deferred:** In Stata 19, `test` is shipped as an ado-file
  (`test.ado`). In Dodo, `test` is a built-in Rust command, so `which test`
  correctly reports `built-in command: test`.
