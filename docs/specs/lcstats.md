# Command spec: `lcstats`

- **Manual reference:** <https://www.stata.com/manuals/fmmlcstats.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `lcstats [namelist] [, options]` |
| Abbreviations | `lcstats` |
| Prefixes | `quietly`, `noisily`, `capture` |
| Inputs | Optional `namelist` of stored estimation names, `.` (active estimates, default), `all`, or `*` |
| Options | `all`, `noentropy`, `allic`, `aic`, `bic`, `aicc`, `caic`, `noicnotes`, `nolrtests`, `lmr`, `vlmr`, `nolrnotes`, `pformat([%fmt][, minimum([#][, label(str)])])`, `nformat(%fmt [results][, basestyle])`, `split`, `results(results)` (repeatable), `[no]shownames`, `extraspace(#)`, `[no]wrapnotes`, `name(cname)`, `replace`, `label(filename)`, `style(filename[, override])` |
| Data effects | No dataset modification; creates or replaces collection `LCStats` (or `name(cname)`) |
| Printed output | `Latent class statistics` table(s) with selected columns, default formats, and IC / LR-test notes |
| Returned results | `r(S)` matrix (one row per model in `namelist` order, 14 columns in canonical order) |
| Errors | Missing estimation result (`r(111)` / `r(301)`), repeated result across `results()` specs (`r(198)`), invalid option (`r(198)`), existing collection without `replace` when `name()` differs from `LCStats` (`r(110)`) |
| Edge cases | Entropy omitted/missing for 1-class models; LR tests omitted/missing when no preceding model has `C - 1` classes on matching sample/model; p-values below minimum formatted as `<0.001` (or custom label) |

## Statistics and formulas

Canonical column order of `r(S)` (and allowed names in `results()`):

1. `k_classes` — `e(lclass_k_levels)`
2. `N` — `e(N)`
3. `ll` — `e(ll)`
4. `rank` — rank of `e(V)` (`k`)
5. `aic` — `-2 * ll + 2 * k`
6. `bic` — `-2 * ll + k * ln(N)`
7. `aicc` — `aic + 2 * k * (k + 1) / (N - k - 1)`
8. `caic` — `-2 * ll + k * (ln(N) + 1)`
9. `entropy` — `1 + (1 / (N * ln(C))) * sum_{j=1}^N sum_{i=1}^C p_{ij} * ln(p_{ij})` for `C >= 2` (with `0 * ln(0) = 0`), missing for `C = 1`
10. `df` — `k2 - k1`
11. `vlmr` — `2 * (ll2 - ll1)`
12. `p_vlmr` — upper tail probability of weighted chi-squared(1) sum via Imhof's integral
13. `lmr` — `vlmr / (1 + 1 / ((k2 - k1) * ln(N)))`
14. `p_lmr` — upper tail probability of the same weighted chi-squared(1) distribution at `lmr`

## Default columns, `split`, and formats

- Default columns: `k_classes N ll rank entropy df lmr p_lmr` (with `df`, `lmr`, `p_lmr` shown when at least one pairwise comparison applies).
- `all` enables `aic bic aicc caic entropy lmr vlmr`.
- `allic` enables `aic bic aicc caic`.
- `split` partitions output into two tables:
  - Default: `results(N rank entropy)` and `results(k_classes ll df lmr p_lmr)`.
  - With `all`: `results(N rank aic bic aicc caic entropy)` and `results(k_classes ll df vlmr p_vlmr lmr p_lmr)`.
- Default formats:
  - `k_classes`, `N`, `rank`, `df`: `%21.0fc`
  - `ll`, `aic`, `bic`, `aicc`, `caic`, `lmr`, `vlmr`: `%21.2fc`
  - `entropy`: `%6.4f`
  - `p_lmr`, `p_vlmr`: `pformat(%6.3f, minimum(.001))`

## Collection integration

Results are stored in collection `LCStats` (replaced on each call unless a custom `name(cname)` is specified, which requires `replace` to overwrite an existing collection), compatible with `collect preview` and `collect export`.

## Verification test cases

Covered by `tests/r/manual-fmm/test-025-lcstats.R`, `test-026-example1a.R`, `test-027-example1b.R`, and `test-029-example1d.R`.
