# Command spec: `ssd`

- **Manual reference:** <https://www.stata.com/manuals/semssd.pdf>
- **Status in Dodo:** `in progress`
- **Class:** `r-class` (`ssd describe`) / `n-class` (mutating subcommands)

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `ssd init varlist`; `ssd set [#] observations # \| means vec \| {variances\|sd} vec \| {covariances\|correlations} mat`; `ssd addgroup varname`; `ssd addgroup`; `ssd unaddgroup #`; `ssd build varlist [, group(varname) clear]`; `ssd status [#]`; `ssd describe`; `ssd list [#]`; `ssd repair` |
| Abbreviations | Subcommand names accept standard Stata unambiguous abbreviations (`obs`, `cov`, `corr`, `var`, `desc`, `stat`) |
| Prefixes | `collect` allowed with `ssd describe`; `quietly`/`capture`/`noisily` |
| Inputs | Space-separated numeric vectors/matrices, `(ltd)` lower-triangle+diagonal, `(dut)` diagonal+upper-triangle, `(stata) matname`, `(mata) matname`; raw dataset for `ssd build` |
| Options | `group(varname)`, `clear` (for `ssd build`) |
| Data effects | Stores summary statistics data in Stata-compatible `.dta` format with `_type_` (string/int record tags), optional `_group_`, and `_dta[ssd_*]` characteristics |
| Printed output | Completeness tables (`ssd status`), metadata summary (`ssd describe`), means/SDs/covariances/correlations (`ssd list`), confirmation messages |
| Returned results | `ssd describe`: `r(N)`, `r(k)`, `r(G)`, `r(complete)`, `r(complete_means)`, `r(complete_covariances)`, `r(v#)`, `r(groupvar)` |
| Errors | Corrupt SSD detection, missing/duplicate vars (`r(110)`/`r(111)`), non-positive-definite / dimension mismatch (`r(198)`/`r(506)`), unsaved data without `clear` (`r(4)`) |
| Edge cases | Multi-group SSDs, missing means (allowed when `sem` fits covariances only), variable `rename` preserving SSD integrity, compatibility with Stata Press `.dta` SSD files (`sem_sm2.dta`, `sem_2fmmby.dta`) |

## Detailed semantics

- `ssd init varlist` initializes an empty single-group SSD skeleton with variables `varlist` and observation count unset.
- Matrix entry supports backslash-delimited rows (either lower-triangle+diagonal or diagonal+upper-triangle), flat `(ltd)` / `(dut)` lists, `(stata) matname`, and `(mata) matname`.
- `ssd set sd` stores standard deviations and converts internally to variances; `ssd set correlations` stores correlations convertible with SDs/variances into covariances.
- `ssd build varlist [, group(varname) clear]` computes sample counts, means, variances, and covariances (listwise-complete within each group) from the active raw dataset using Stata's `N-1` or `1/N` convention consistently stored in the SSD format (`sem` scales with `1/N` when fitting ML).
- `ssd describe` validates SSD structural invariants (`_type_`, `_group_`, characteristics, positive-semidefinite covariances where complete) and returns completeness flags.
