# Command spec: `svy` poststratification and calibration

- **Manual reference:** <https://www.stata.com/manuals/svypoststratification.pdf>, <https://www.stata.com/manuals/svycalibration.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class` (`svyset`) / `e-class` (`svy:`)

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `svyset ..., poststrata(varname) postweight(varname)` \| `svyset ..., {rake\|regress}(varlist, [noconstant] totals(spec) [ll(#) ul(#) ...])` |
| Abbreviations | Configured via `svyset` |
| Prefixes | `svy:` |
| Inputs | Active sampling weights, poststratum/population-size variables or auxiliary calibration varlist (including factor interactions such as `i.hosptype#c.beds`) with inline or matrix target totals |
| Options | `poststrata()`, `postweight()`, `rake()`, `regress()`, `noconstant`, `totals()`, `ll()`, `ul()`, `force` |
| Data effects | Design metadata persisted in dataset characteristics (`_svy_poststrata`, `_svy_postweight`, `_svy_rake`, `_svy_regress`); adjusted weights are computed at estimation time without altering original weight variables |
| Printed output | Displays `Poststrata:` / `Post. pop. sizes:` or `Calibration: rake` / `Calibration: regress` in both `svyset` and `svy:` headers; `e(N_poststrata)` and `N. of poststrata` printed for poststratified estimates |
| Returned results | `e(N_poststrata)`, `e(N_pop)` reflecting poststratified/calibrated total, linearized `e(V)` with residualized scores |
| Errors | Missing auxiliary variables (`r(111)`), mismatched target total count or invalid bounds (`r(198)`), singular calibration system |
| Edge cases | Poststratification with FPC and no explicit PSU (`svyset, poststrata() postweight() fpc()`); optional `ll()`/`ul()` truncated calibration bounds |

## Detailed semantics

- **Poststratification:** Rescales sampling weights within each poststratum so weighted sums equal `postweight`, and residualizes Taylor-linearized scores within each poststratum prior to multistage variance aggregation.
- **Calibration (`rake` / `regress`):** Computes calibrated weights matching supplied population totals via iterative proportional fitting / generalized regression (`rake` exponential tilting or `regress` linear g-weights, optionally bounded by `ll()`/`ul()`), and residualizes linearized scores on the calibration auxiliary matrix before variance estimation.

## Verification test cases

- [tests/r/manual-svy/test-004-calibration.R](../../tests/r/manual-svy/test-004-calibration.R)
- [tests/r/manual-svy/test-009-poststratification.R](../../tests/r/manual-svy/test-009-poststratification.R)
