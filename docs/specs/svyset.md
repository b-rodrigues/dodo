# Command spec: `svyset`

- **Manual reference:** <https://www.stata.com/manuals/svysvyset.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `svyset [psu] [weight] [, design_options]` \| `svyset stage1_opts [\|\| stage2_opts ...] [, overall_opts]` \| `svyset, clear[(opnames)]` \| `svyset` |
| Abbreviations | `svyset` |
| Prefixes | `quietly`, `capture` |
| Inputs | Active dataset variables (PSUs, strata, FPCs, sampling weights, replicate weights, poststrata, calibration variables) |
| Options | `strata()`, `fpc()`, `singleunit(missing\|certainty\|scaled\|centered)`, `vce(linearized\|bootstrap\|brr\|jackknife\|sdr)`, `mse`, `dof(#)`, `dofsubpop`, `brrweight()`, `fay(#)`, `bsrweight()`, `bsn(#)`, `jkrweight(..., stratum() fpc() multiplier() reset)`, `sdrweight(..., fpc())`, `poststrata()`, `postweight()`, `rake()`, `regress()`, `noclear`, `clear`, `clear(opnames)` |
| Data effects | Modifies dataset characteristics (`_svy_*`, `jk_*`, `_svy_jk_*`) so design metadata persists across `save`/`use` |
| Printed output | Displays weights, VCE method, subpop. df setting, poststratification/calibration summary, single-unit rule, and per-stage strata/sampling unit/FPC lines |
| Returned results | `r(stages)`, `r(wtype)`, `r(wexp)`, `r(wvar)`, `r(vce)`, `r(mse)`, `r(dof)`, `r(dofsubpop)`, `r(singleunit)`, `r(su#)`, `r(strata#)`, `r(fpc#)`, `r(weight#)`, `r(poststrata)`, `r(postweight)`, `r(brrweight)`, `r(fay)`, `r(bsrweight)`, `r(bsn)`, `r(jkrweight)`, `r(sdrweight)`, `r(sdrfpc)`, `r(settings)` |
| Errors | Missing variables (`r(111)`), invalid option values such as `fay()` outside `[0, 2]` or equal to `1` (`r(198)`), no dataset in memory (`r(3)`) |
| Edge cases | Wildcard replicate weight lists, `clear` leaving an unset design, `noclear` incremental updates, FPC without explicit PSU, `_n` observation-level sampling units |

## Detailed semantics

- Multistage designs separated by `||` store stage-level sampling units, strata, FPCs, and optional stage weights (`weight()`), persisted via `_svy_su#`, `_svy_strata#`, `_svy_fpc#`, and `_svy_weight#` characteristics.
- Re-running `svyset` replaces the prior design unless `noclear` is specified. `clear(opnames)` removes only the named design components while preserving remaining settings.
- `jkrweight()` supports per-variable stratum, FPC, and multiplier metadata stored as variable characteristics and hydrated on `use`.
- `rake()` and `regress()` store calibration auxiliary variable specifications, target totals (inline or matrix), and optional weight bounds.
- Calling `svyset` without arguments queries and displays the active design and populates `r()`.

## Returned results contract

Scalars: `r(stages)`, `r(fay)`, `r(bsn)`, `r(dof)`, `r(sdrfpc)` (when defined).
Macros: `r(settings)`, `r(wtype)`, `r(wexp)`, `r(wvar)`, `r(vce)`, `r(mse)`, `r(singleunit)`, `r(dofsubpop)`, `r(su#)`, `r(strata#)`, `r(fpc#)`, `r(weight#)`, `r(poststrata)`, `r(postweight)`, `r(brrweight)`, `r(bsrweight)`, `r(jkrweight)`, `r(sdrweight)`.

## Verification test cases

- [tests/r/manual-svy/test-023-svyset.R](../../tests/r/manual-svy/test-023-svyset.R) — single/multistage setup, replicate weight options, `clear`/`noclear`, `save`/`use` persistence, and `r()` checks.
- [tests/r/manual-svy/test-022-svymarkout.R](../../tests/r/manual-svy/test-022-svymarkout.R) — `svymarkout` sample marking across design variables.
- [tests/r/manual-svy/test-021-svydescribe.R](../../tests/r/manual-svy/test-021-svydescribe.R) — `svydescribe` (`stage()`, `single`, `finalstage`, `generate()`).
