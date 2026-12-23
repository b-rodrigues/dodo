# Command spec: `duplicates`

- **Manual reference:** <https://www.stata.com/manuals/dduplicates.pdf>
- **Status in Dodo:** `implemented` (`report`, `tag`, `drop`)
- **Class:** `r-class`

## Summary

| Subcommand | Syntax | Behavior & stored results |
| --- | --- | --- |
| `report` | `duplicates report [varlist] [if] [in]` | Prints copies / observations / surplus table; stores `r(N)`, `r(unique_value)` |
| `tag` | `duplicates tag [varlist] [if] [in], generate(newvar)` | Creates `newvar` holding surplus copy count (`copies - 1`: `0` = unique, `1` = 2 copies, etc.); stores `r(N)` |
| `drop` | `duplicates drop [varlist] [if] [in] [, force]` | Drops duplicate observations keeping first occurrence; requires `, force` when `varlist` is specified; stores `r(N)`, `r(N_drop)` |
