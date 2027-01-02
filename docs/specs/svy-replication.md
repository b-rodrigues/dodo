# Command spec: `svy` replication methods (`brr`, `jackknife`, `bootstrap`, `sdr`)

- **Manual reference:** <https://www.stata.com/manuals/svysvybrr.pdf>, <https://www.stata.com/manuals/svybrr_options.pdf>, <https://www.stata.com/manuals/svysvyjackknife.pdf>, <https://www.stata.com/manuals/svyjackknife_options.pdf>, <https://www.stata.com/manuals/svysvybootstrap.pdf>, <https://www.stata.com/manuals/svybootstrap_options.pdf>, <https://www.stata.com/manuals/svysvysdr.pdf>, <https://www.stata.com/manuals/svysdr_options.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `svy {brr\|jackknife\|bootstrap\|sdr} [exp_list] [, options] : command ...` \| `{brr\|sdr} [exp_list] [, options] : command ...` |
| Abbreviations | `brr`, `jknife`/`jackknife`, `bs`/`bootstrap`, `sdr` |
| Prefixes | `svy`, `quietly`, `capture` |
| Inputs | Active `svyset` design (with precomputed replicate weights or Hadamard matrix / leave-one-PSU-out generation) and estimation command or `exp_list` (including standalone `_b`) |
| Options | `mse`, `nodots`, `dots(#)`, `fay(#)`, `hadamard(matname)`, `bsn(#)`, `fpc(#)`, `saving(file[, replace double])`, `title()`, `reject(exp)`, `verbose`, `noisily`, `nodrop`, `dof(#)`, `level(#)`, `subpop()`, `over()`, `eform`/`or`/`hr`/`irr`/`rrr` |
| Data effects | No dataset modification unless `saving()` writes replicate estimates to a `.dta` file |
| Printed output | Replication header (method, replications, strata/PSUs, obs, population size, design df, optional custom title and dot log) and coefficient table |
| Returned results | `e(N)`, `e(N_pop)`, `e(N_strata)`, `e(N_psu)` (jackknife), `e(N_reps)`, `e(N_misreps)`, `e(df_r)`, `e(mse)`, `e(fay)`, `e(bsn)`, `e(sdrfpc)`, `e(vce)`, `e(vcetype)`, `e(b)`, `e(V)`, `r(table)` |
| Errors | Missing replicate weights or Hadamard matrix (`r(198)` / `r(111)`), non-conformable Hadamard matrix, invalid `fay()` or `bsn()` |
| Edge cases | Fast native Rust loop for large descriptive surveys (`mean`/`total`/`proportion`/`ratio` with precomputed replicate weights); Hadamard BRR orders strata and PSUs numerically; `saving()` resolves paths relative to the working directory; standalone `_b` expands to all `e(b)` coefficients |

## Detailed semantics

- **BRR / Fay's BRR:** Variance uses factor `1 / (R * (1 - fay)^2)` around either the replicate mean (default) or the full-sample estimate (`mse`). Hadamard matrices are validated and mapped in numeric stratum/PSU order.
- **Jackknife:** Delete-one-PSU replicates support stratum-specific FPCs, multipliers, and `e(N_psu)` reporting.
- **Bootstrap:** Uses `bsn(#)` scaling over `R` replicate weights with optional `mse` centering.
- **SDR:** Successive difference replication uses scale `(4 / R) * (1 - fpc)` with optional `mse` centering and `sdrfpc` metadata.
- Replicates triggering `reject()` or estimation errors increment `e(N_misreps)` and are excluded from the variance calculation.

## Verification test cases

- [tests/r/manual-svy/test-002-bootstrap_options.R](../../tests/r/manual-svy/test-002-bootstrap_options.R)
- [tests/r/manual-svy/test-003-brr_options.R](../../tests/r/manual-svy/test-003-brr_options.R)
- [tests/r/manual-svy/test-007-jackknife_options.R](../../tests/r/manual-svy/test-007-jackknife_options.R)
- [tests/r/manual-svy/test-010-sdr_options.R](../../tests/r/manual-svy/test-010-sdr_options.R)
- [tests/r/manual-svy/test-013-svybootstrap.R](../../tests/r/manual-svy/test-013-svybootstrap.R)
- [tests/r/manual-svy/test-014-svybrr.R](../../tests/r/manual-svy/test-014-svybrr.R)
- [tests/r/manual-svy/test-016-svyjackknife.R](../../tests/r/manual-svy/test-016-svyjackknife.R)
- [tests/r/manual-svy/test-018-svysdr.R](../../tests/r/manual-svy/test-018-svysdr.R)
