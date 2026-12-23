# Command Specification: `xtile`, `levelsof`, `tsset`/`xtset`, and `format`

- **Official manuals:** `[D] pctile` (<https://www.stata.com/manuals/dpctile.pdf>), `[P] levelsof` (<https://www.stata.com/manuals/plevelsof.pdf>), `[TS] tsset`, `[D] format`
- **Target Stata version:** Stata 19

## Syntax

```stata
xtile newvar = exp [if] [in] [, nquantiles(#)]
levelsof varname [if] [in] [, local(macname) missing separate(string) clean]
tsset [panelvar] timevar
xtset panelvar [timevar]
format varlist %fmt
format %fmt varlist
```

## Semantics & Stored Results

- **`xtile`**: divides nonmissing values of `exp` into `k = nquantiles(#)` (default `2`, alias `nq(#)`) quantile bins `1..k` using Stata's percentile cutpoints `p = 100*j/k` (`j = 1..k-1`), assigning `.` to missing or excluded observations.
- **`levelsof`**: collects sorted distinct values of `varname` (excluding missing values unless `, missing` is given), formats them into a space-separated (or `separate()`-separated) string, stores `r(levels)`, `r(r)`, and `r(N)`, and optionally binds local macro `local(macname)`.
- **`tsset` / `xtset`**: validates variable existence, sorts by `(panelvar, timevar)` (or `timevar`), and stores `r(panelvar)`, `r(timevar)`, `r(tmin)`, `r(tmax)`.
- **`format`**: updates the display format (`VariableMeta.format`) of each variable in `varlist`.
