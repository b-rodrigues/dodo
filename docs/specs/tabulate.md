# Command spec: `tabulate` (one-way & `summarize()`)

- **Manual references:**
  - <https://www.stata.com/manuals/rtabulateoneway.pdf>
  - <https://www.stata.com/manuals/rtabulatesummarize.pdf>
- **Status in Dodo:** `partial` (one-way frequency table, `summarize(varname)`, `missing`, `nolabel`, `if`/`in`, `by`/`bysort`, `r(N)` and `r(r)`)
- **Class:** `r-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `tabulate varname [if] [in] [, missing nolabel summarize(varname)]` |
| Abbreviations | `ta`, `tab`, `tabu`, `tabul`, `tabula`, `tabulat`, `tabulate`; option `sum(var)` for `summarize(var)` |
| Prefixes | `by`, `bysort`, `quietly`, `noisily`, `capture` |
| Inputs | Active dataset, category variable `varname`, optional `if`/`in` qualifiers |
| Options | `missing`, `nolabel`, `summarize(varname)` / `sum(varname)` |
| Data effects | None |
| Printed output | One-way frequency table, or Mean / Std. dev. / Freq. table with Total row when `summarize(var)` is specified; suppressed under `quietly` |
| Returned results | `r(N)` (number of observations included in table), `r(r)` (number of category rows) |
| Errors | No data in memory, missing variable name, unknown variable in `varlist` or `summarize()`, unsupported option |
| Edge cases | Missing category values excluded unless `, missing` is specified; under `summarize(var)`, observations with missing `var` are excluded from Mean/SD/Freq, and SD is `.` when category count `<= 1` |
