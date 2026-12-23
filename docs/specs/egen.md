# Command Specification: `egen`

- **Official manual:** `[D] egen` — <https://www.stata.com/manuals/degen.pdf>
- **Target Stata version:** Stata 19

## Syntax

```stata
[by varlist:] egen [type] newvar = fcn(arguments) [if] [in] [, options]
```

## Supported Functions

- **Group / summary functions** (support `by varlist:` prefix and `, by(varlist)` option, plus `if`/`in`):
  - `mean(exp)`, `median(exp)`, `sd(exp)`, `min(exp)`, `max(exp)`, `count(exp)`
  - `total(exp) [, missing]` (and alias `sum(exp)`): sum of nonmissing values; returns `0` when all values are missing unless `, missing` is specified (then `.`).
  - `pc(exp) [, prop]`: scales `exp` as percentage of group total (`0..100`), or proportion (`0..1`) with `, prop`.
  - `rank(exp) [, field | track | unique]`: ranks nonmissing observations within group (default: average rank for ties; `field`: 1 + count greater; `track`: 1 + count smaller; `unique`: 1..N breaking ties arbitrarily).
- **Row-wise functions** (not combined with `by`):
  - `rowmean(varlist)`, `rowmin(varlist)`, `rowmax(varlist)` (ignore missings; `.` if all missing)
  - `rowtotal(varlist) [, missing]` (treat missings as 0; `.` if all missing and `, missing` specified)
  - `rowmiss(varlist)`, `rownonmiss(varlist) [, strok]`
- **Categorical / tagging functions**:
  - `group(varlist) [, missing]`: assigns `1, 2, ...` in sort order of `varlist`; observations with missing values in any key variable receive `.` unless `, missing` is specified.
  - `tag(varlist) [, missing]`: assigns `1` to the first observation of each distinct nonmissing group and `0` to all others (including observations excluded by `if`/`in` or containing missings unless `, missing` is specified).

## Semantics & Edge Cases

- Observations excluded by `if`/`in` receive `.` for summary/row/group functions and `0` for `tag()`.
- Missing values (`.` and `.a`–`.z`) are ignored in numeric summaries and row aggregations.
