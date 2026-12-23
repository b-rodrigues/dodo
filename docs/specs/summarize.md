# Command spec: `summarize`

- **Manual reference:** <https://www.stata.com/manuals/rsummarize.pdf>
- **Status in Dodo:** `partial` (unweighted summary, `if`/`in`, `by`/`bysort`, `meanonly`, and core `r()` scalars; `detail` percentiles and weights pending)
- **Class:** `r-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `summarize [varlist] [if] [in] [weight] [, options]` |
| Abbreviations | `su`, `sum`, `summ`, `summa`, `summar`, `summari`, `summariz`, `summarize` |
| Prefixes | `by`, `bysort`, `quietly`, `noisily`, `capture` |
| Inputs | Active dataset, optional `varlist` (defaults to all variables), optional `if`/`in` qualifiers |
| Options | `detail`, `meanonly` (others currently rejected) |
| Data effects | None |
| Printed output | Table of Variable, Obs, Mean, Std. dev., Min, Max; suppressed under `quietly` or `meanonly` |
| Returned results | `r(N)`, `r(sum_w)`, `r(mean)`, `r(Var)`, `r(sd)`, `r(min)`, `r(max)`, `r(sum)` (for the last summarized variable) |
| Errors | No data in memory, unknown variable name, unsupported option |
| Edge cases | `N = 0` (all-missing/string/empty): `r(N)=0`, `r(sum_w)=0`, other stats missing; `N = 1`: `r(Var)` and `r(sd)` are missing; `meanonly` omits `r(Var)` and `r(sd)` |

## Detailed semantics

- Missing values (`.` and `.a`–`.z`) and string values are excluded from numeric
  calculations (`N` counts non-missing numeric observations).
- Sample variance uses denominator `N - 1` (`1 / (N - 1) * sum((x_i - mean)^2)`),
  so when `N <= 1`, variance and standard deviation are undefined (missing `.`).
- When multiple variables are listed (e.g., `summarize x y`), `r()` stores the
  results of the **last** variable summarized.
- Running `summarize` under `quietly` suppresses printed output but **still**
  computes and stores `r()`.
- Running `summarize, meanonly` suppresses printed output and stores `r(N)`,
  `r(sum_w)`, `r(mean)`, `r(min)`, `r(max)`, and `r(sum)`, leaving `r(Var)` and
  `r(sd)` undefined.

## Returned results contract

Clearing and populating `r()` on each `summarize` call:

- Always stored: `r(N)`, `r(sum_w)`.
- Stored when `N > 0`: `r(mean)`, `r(min)`, `r(max)`, `r(sum)`.
- Stored when `N > 1` and not `meanonly`: `r(Var)`, `r(sd)`.
- Any `r()` scalar not stored evaluates to missing (`.`).

## Verification test cases

Covered in [tests/r/testthat/test-stored-results.R](../../tests/r/testthat/test-stored-results.R):

1. Basic `summarize` (`x = {10, 20, 30, .}`) verifying `r(N) = 3`, `r(sum_w) = 3`,
   `r(mean) = 20`, `r(Var) = 100`, `r(sd) = 10`, `r(min) = 10`, `r(max) = 30`,
   `r(sum) = 60`, and `display r(mean)`.
2. `quietly summarize` still stores `r()` and allows downstream `gen z = (x - r(mean)) / r(sd)`.
3. `summarize, meanonly` suppresses output, stores `r(mean)`/`r(min)`/`r(max)`/`r(sum)`,
   and leaves `r(sd)`/`r(Var)` missing.
4. Single-observation (`N = 1`) and zero-observation (`N = 0`) edge cases.
5. Multiple variables (`summarize x y`) storing `r()` for `y`.
