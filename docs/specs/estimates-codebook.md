# Command Specification: `estimates`, `codebook`, `dtable`, and `etable`

- **Official manuals:** `[R] estimates store` (<https://www.stata.com/manuals/restimatesstore.pdf>), `[D] codebook` (<https://www.stata.com/manuals/dcodebook.pdf>)
- **Target Stata version:** Stata 19

## Syntax

```stata
estimates store name
estimates restore name
estimates drop {name ... | _all}
estimates clear
estimates dir

codebook [varlist] [if] [in] [, compact]
dtable varlist [if] [in] [, by(varname ...) title(...) note(...) export(filename [, replace])]
etable [, estimates(namelist) title(...) note(...) export(filename [, replace])]
```

## Semantics

- **`estimates`**: saves and restores named estimation snapshots (`FittedRegression`, `e()`, `_b[]`, `_se[]`).
- **`codebook`**: prints variable storage type, range, unique nonmissing count, missing count, and mean/SD (or example values for strings).
- **`dtable` / `etable`**: renders descriptive balance tables and multi-model estimation tables from stored `estimates`, and writes formatted text output when `export(path, replace)` is specified.
