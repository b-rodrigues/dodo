# Command spec: `webuse`

- **Manual reference:** <https://www.stata.com/manuals/dwebuse.pdf>
- **Status in Dodo:** `partial`
- **Class:** `n-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `webuse ["]filename["] [, clear]` · `webuse query` · `webuse set [https://]url[/]` · `webuse set` |
| Abbreviations | None documented for the command name |
| Prefixes | `quietly`, `capture` (as for ordinary Stata commands) |
| Inputs | Dataset name (`.dta` assumed when absent), optional `clear`, or `query`/`set` subcommand |
| Options | `clear` — replace the dataset in memory even if it has unsaved changes |
| Data effects | Replaces the active dataset and its metadata |
| Printed output | Dataset loading message `(N observations, V variables)` unless quiet; `query` prints the configured source URL |
| Returned results | None |
| Errors | Missing filename (`webuse requires a dataset name`), unsaved data in memory without `clear`, download failure, unsupported option |
| Edge cases | URL may omit scheme (https:// assumed) or trailing slash; `webuse set` with no argument resets to the Stata Press Stata 19 documentation dataset URL |

## Detailed semantics

- Default source URL: `https://www.stata-press.com/data/r19/` (Stata Press
  datasets for the Stata 19 base reference documentation).
- `filename` without a `.dta` suffix is treated as `<filename>.dta`. A fully
  qualified URL may be supplied instead of a bare filename.
- `webuse set url` normalizes the source: a missing `https://` scheme is added
  and a trailing `/` is appended when absent.
- `webuse query` reports the current source URL.
- `webuse` always loads the requested dataset from the configured source URL;
  local `.dta` files in the working directory or adopaths are not treated as a
  substitute for the source.
- Downloads are performed with `curl` into a temporary file and loaded with the
  standard `.dta` reader; the temporary file is removed after loading.

## Returned results contract

`webuse` stores no `r()`, `e()`, or `s()` results.

## Verification test cases

1. `webuse set file:///...` followed by `webuse <name>, clear` loads the
   dataset from the configured source URL, even when a local file with the same
   name exists in the working directory.
2. `webuse <name>, clear` loads a dataset from the Stata Press Stata 19 URL
   when network access is available.
3. `webuse query` prints the active URL; `webuse set` with no argument resets it
   to the default.
4. `webuse` refuses to replace modified data unless `clear` is specified.
