# Command specification template

Before implementing or substantially changing a Stata command in Dodo, write a
short, clean-room specification under `docs/specs/<command>.md` using the
template below.

Read the official Stata manual entry locally first (see
[stata-references.md](stata-references.md) and
[scripts/fetch-stata-manual.sh](../scripts/fetch-stata-manual.sh)), then
summarize the behaviour in your own words. Never copy verbatim manual text into
the repository.

## Why capture both printed output and returned results

A Stata command can print a formatted table while also storing numerical or
string results in `r()`, `e()`, or `s()` for subsequent commands to consume.
For example:

```stata
sysuse auto, clear
summarize price
display r(mean)
```

Dodo must reproduce not only the printed summary table, but also the stored
result `r(mean)` so later commands and expressions work identically.

---

## Template (`docs/specs/<command>.md`)

```markdown
# Command spec: `<command>`

- **Manual reference:** <https://www.stata.com/manuals/<entry>.pdf>
- **Status in Dodo:** `not started` | `partial` | `implemented`
- **Class:** `r-class` | `e-class` | `s-class` | `n-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `<canonical syntax diagram>` |
| Abbreviations | `<minimum unambiguous abbreviation, e.g. su[mmarize]>` |
| Prefixes | `<supported prefixes, e.g. by, quietly, capture>` |
| Inputs | `<dataset, varlist, exp, if/in qualifiers, weights>` |
| Options | `<supported options and defaults>` |
| Data effects | `<none / modifies dataset / modifies metadata / changes sort order>` |
| Printed output | `<summary of what is printed to stdout/log>` |
| Returned results | `<r(), e(), s() scalars, macros, matrices>` |
| Errors | `<common error conditions and Stata return codes r(...)>` |
| Edge cases | `<missing values, extended missings, strings, empty datasets, weights>` |

## Detailed semantics

- Describe exact evaluation order (`if`/`in`, missing-value rules, type promotion,
  sorting, label preservation, etc.).
- Note any intentional differences or currently unsupported options in Dodo.

## Returned results contract

List every scalar, macro, and matrix stored by the command (and when it is
cleared or left undefined).

## Verification test cases

List the command-level oracle cases to maintain under `tests/<command>/`:

1. `basic` — nominal usage, verifying printed output and returned results.
2. `missing-values` — numeric `.` and extended missing values `.a`..`.z`.
3. `edge-cases` — empty dataset, `if`/`in` filtering to 0 observations, string
   variables, or invalid syntax errors.
```

---

## Worked example: `summarize`

| Dimension | Specification |
| --- | --- |
| Syntax | `summarize [varlist] [if] [in] [weight] [, options]` |
| Abbreviations | `su`, `sum`, `summ`, `summa`, `summar`, `summari`, `summariz`, `summarize` |
| Prefixes | `by`, `bysort`, `quietly`, `noisily`, `capture` |
| Inputs | Active dataset, optional `varlist` (defaults to all variables), optional `if`/`in` qualifiers, optional weights |
| Options | `detail`, `meanonly`, `format`, `separator(#)` |
| Data effects | No dataset modification |
| Printed output | Table with Variable, Obs, Mean, Std. dev., Min, Max (suppressed under `meanonly`; expanded percentiles/moments under `detail`) |
| Returned results | `r(N)`, `r(sum_w)`, `r(mean)`, `r(Var)`, `r(sd)`, `r(min)`, `r(max)`, `r(sum)` (plus percentiles/skewness/kurtosis under `detail`) |
| Errors | Invalid variable name (`r(111)`), invalid syntax (`r(198)`), invalid weight |
| Edge cases | All-missing numeric variable (`Obs = 0`, stats blank), string variables (`Obs = 0`), empty dataset, extended missing values `.a`..`.z` excluded from calculations |

Minimal end-to-end check:

```stata
sysuse auto, clear
summarize price
display r(mean)
```
