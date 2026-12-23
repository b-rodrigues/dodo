# Command spec: `correlate`

- **Manual reference:** <https://www.stata.com/manuals/rcorrelate.pdf>
- **Status in Dodo:** `partial` (unweighted Pearson correlation matrix with listwise deletion, `if`/`in`, `r(N)`, `r(sum_w)`, `r(rho)`)
- **Class:** `r-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `correlate [varlist] [if] [in]` |
| Abbreviations | `cor`, `corr`, `corre`, `correl`, `correla`, `correlat`, `correlate` |
| Prefixes | `by`, `bysort`, `quietly`, `noisily`, `capture` |
| Data effects | None |
| Printed output | Lower-triangular correlation matrix and `(obs=N)` header (suppressed under `quietly`) |
| Returned results | `r(N)` (complete observations), `r(sum_w)`, `r(rho)` (correlation of first two variables when `>= 2` vars) |
| Edge cases | Listwise deletion across all listed variables; `r(rho)` is missing if `N < 2` or either variable has zero variance |
