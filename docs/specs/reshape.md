# Command spec: `reshape`

- **Manual reference:** <https://www.stata.com/manuals/dreshape.pdf>
- **Status in Dodo:** `implemented` (`reshape wide` and `reshape long`, numeric and `, string` `j()`)
- **Class:** `n-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `reshape wide stub [stub ...], i(varlist) j(varname) [string]` / `reshape long stub [stub ...], i(varlist) j(varname) [string]` |
| Data effects | Replaces active dataset in memory with wide or long form, sorted by `i` (wide) or `i j` (long) |
| Errors | Duplicate `i` in wide form; duplicate `(i, j)` in long form; unmentioned variable not constant within `i` in `reshape wide`; missing `i()` or `j()` |
| Edge cases | Unbalanced panels (missing `(i, j)` pairs) produce `.` / `""` in wide form; round-trip `long -> wide -> long` preserves all data |
