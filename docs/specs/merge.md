# Command spec: `merge`

- **Manual reference:** <https://www.stata.com/manuals/dmerge.pdf>
- **Status in Dodo:** `partial` (`1:1`, `m:1`, `1:m`, `generate(newvar)`, `nogenerate`, `noreport`, `_merge` value labels)
- **Class:** `n-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `merge {1:1 \| m:1 \| 1:m} varlist using filename [, generate(newvar) nogenerate noreport]` |
| Inputs | Active dataset (master), key `varlist`, using `.dta` file |
| Options | `generate(newvar)` (default `_merge`), `nogenerate`, `noreport` |
| Data effects | Joins columns from using onto master; master values win on overlapping non-key variables; adds `_merge` (`1` = Master only, `2` = Using only, `3` = Matched) with value label `_merge` |
| Errors | Missing key variable in master or using, duplicate keys on a `1` side, missing using file, `_merge` already exists |
| Edge cases | Unmatched master rows get `.`/`""` for using-only vars (`_merge == 1`); unmatched using rows appended with `.`/`""` for master-only vars (`_merge == 2`) |
