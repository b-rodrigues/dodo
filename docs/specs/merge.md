# Command Specification: `merge`

- **Official manual:** `[D] merge` — <https://www.stata.com/manuals/dmerge.pdf>
- **Target Stata version:** Stata 19

## Syntax

```stata
merge 1:1 varlist using filename [, options]
merge m:1 varlist using filename [, options]
merge 1:m varlist using filename [, options]
```

Supported options:
- `keepusing(varlist)` — bring only the listed non-key variables from `using`.
- `generate(newvar)` — name of match-result indicator variable (default `_merge`).
- `nogenerate` / `nogen` — suppress creation of `_merge`.
- `noreport` — suppress match summary table.
- `nolabel` — do not copy value-label definitions from `using`.
- `nonotes` — do not copy dataset notes from `using`.
- `sorted` — accepted for compatibility.
- `update` — for matched observations, replace missing values of overlapping master variables with nonmissing values from `using`.
- `replace` — requires `update`; for matched observations, also replace conflicting nonmissing master values with nonmissing `using` values.
- `assert(results)` — require all merge result codes to belong to `results`; otherwise leave the merged dataset in memory and fail (Stata rc 9).
- `keep(results)` — retain only observations whose merge result code is in `results` (applied after `assert()`).

## Result codes (`_merge`)

| Code | Words (synonyms) | Meaning |
|------|------------------|---------|
| `1` | `master`, `masters` | Master only |
| `2` | `using`, `usings` | Using only |
| `3` | `match`, `matches`, `matched` | Matched (no updates/conflicts) |
| `4` | `match_update`, `match_updates` | Matched; missing master value(s) updated (only with `update`) |
| `5` | `match_conflict`, `match_conflicts` | Matched; conflicting nonmissing value(s) (only with `update`; takes precedence over 4) |

## Semantics & Edge Cases

- `1:1` checks uniqueness in both master and using; `m:1` checks uniqueness in using; `1:m` checks uniqueness in master.
- `replace` without `update` is an error.
- When `assert()` fails, the merged dataset remains in memory for inspection and an error is returned.
- Value label `_merge` is attached when the merge variable is generated.
