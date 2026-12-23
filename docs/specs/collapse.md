# Command spec: `collapse`

- **Manual reference:** <https://www.stata.com/manuals/dcollapse.pdf>
- **Status in Dodo:** `partial` (`mean`, `sd`, `sum`, `rawsum`, `count`, `max`, `min`, `median`, `p50`, `first`, `last`, `firstnm`, `lastnm`, `if`/`in`, `by(varlist)`)
- **Class:** `n-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `collapse clist [if] [in] [, by(varlist)]` |
| Inputs | Active dataset; `clist` of `[(stat)] [target=]varname ...` (default stat is `mean`) |
| Options | `by(varlist)` (groups observations by unique values of `varlist`, sorted ascending) |
| Data effects | Replaces dataset in memory with one row per group (or one row overall without `by()`) |
| Errors | No data in memory, unknown variable, duplicate target name, unsupported stat or option |
| Edge cases | All-missing group yields `0` for `count`/`sum`/`rawsum` and `.` for `mean`/`median`/`min`/`max`/`sd`; `sd` on `N <= 1` yields `.` |
