# Command spec: `append`

- **Manual reference:** <https://www.stata.com/manuals/dappend.pdf>
- **Status in Dodo:** `partial` (`append using filename [...] [, generate(newvar) keep(varlist) nolabel force]`)
- **Class:** `n-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `append using filename [filename ...] [, generate(newvar) keep(varlist) nolabel force]` |
| Inputs | Active dataset in memory (master) plus one or more `.dta` files on disk (using) |
| Options | `generate(newvar)` (0 for master, 1..k for using files), `keep(varlist)`, `nolabel`, `force` |
| Data effects | Stacks rows from using dataset(s) onto master; adds missing variables from using; widens numeric/string types as needed; clears sort order |
| Errors | Missing using file, numeric/string type mismatch (unless `force`), invalid option |
| Edge cases | Disjoint columns filled with `.` (numeric) or `""` (string); auto-appends `.dta` if omitted |
