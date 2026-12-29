# Command spec: `finreturns`

- **Manual reference:** <https://www.stata.com/manuals/finfinreturns.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `finreturns varlist [if] [in] [, options]` |
| Abbreviations | `finreturns` (no documented shorter alias) |
| Prefixes | `quietly`, `noisily`, `capture` |
| Inputs | Active `tsset` dataset; numeric `varlist` of price series; optional `if`/`in` |
| Options | `simple[(newvars \| stub[, retopts])]`, `ratio[...]`, `fdiff[...]`, `log[...]`, `annual[...]`, `logannual[...]`, `replace`, `multiply(varname \| #)`, `add(varname \| #)`, `annualfreq(#)`, `ceiling`, `preview(listspec)`, `nopreview`, `numbered`, `stlabel`, `float` |
| Data effects | Adds (or replaces with `replace`) return variables with `double` storage (or `float` with `float`) and variable labels |
| Printed output | Optional adjustment/annualization notes, generation header, and first-10-observation preview per input variable (suppressed by `nopreview`, customized by `preview(listspec)`) |
| Returned results | `r(annualfreq)`, `r(ceiling)`, `r(varlist)`, `r(newvars)`, per-type variable lists, and global/per-type adjustment macros |
| Errors | Missing `tsset` (`r(459)`), existing target var without `replace` (`r(110)`), combining `multiply()` and `add()` (`r(198)`), combining global and per-option adjustments (`r(198)`), invalid syntax (`r(198)`) |
| Edge cases | Gaps in time variable yield missing values; nonpositive prices yield missing `log`/`logannual`; division by zero yields missing `simple`/`ratio`/`annual`; empty selection yields all-missing return columns |

## Detailed semantics

- For a time-ordered series $P_t$ lagged by the declared `tsset` step $\Delta$ (gaps yield missing):
  - `ratio`: $P_t / P_{t-\Delta}$
  - `fdiff`: $P_t - P_{t-\Delta}$
  - `simple`: $P_t / P_{t-\Delta} - 1$ (default when no return-type option is given)
  - `log`: $\ln(P_t / P_{t-\Delta})$
  - `annual`: $(P_t / P_{t-\Delta})^m - 1$
  - `logannual`: $\ln(P_t / P_{t-\Delta}) \cdot m$
- Default annualization factor $m$ is derived from the time variable format (`%td`/`%tb` -> 365, `%tw` -> 52, `%tm` -> 12, `%tq` -> 4, `%th` -> 2, `%ty` -> 1) divided by $\Delta$, rounded with `floor()` by default or `ceil()` with `ceiling`. `annualfreq(#)` overrides $m$ directly without rounding.
- `multiply(x)` multiplies generated returns by scalar or variable `x`; `add(x)` adds `x`. Only one of `multiply()` or `add()` may be used globally or inside a given option's `retopts`, and global adjustments may not be combined with per-option adjustments of the same kind.
- Naming rules:
  - Omitted argument uses default stubs `_simple_`, `_ratio_`, `_fdiff_`, `_log_`, `_annual_`, `_logannual_`.
  - Single input variable and single name in option uses that exact variable name.
  - Multiple input variables and a single token in option treats it as a stub `<stub><var>` (or `<stub><index>` if `numbered`).
  - Explicit list matching `varlist` length assigns names positionally.
- Default variable label is the uppercased source variable name. With `stlabel`, labels follow `"Simple returns for <var>"`, `"Ratio returns for <var>"`, `"First-difference returns for <var>"`, `"Log returns for <var>"`, `"Annual returns for <var>"`, and `"Log annual returns for <var>"`.
- Preview defaults to listing the time variable, source variable, and generated return variables for the first 10 observations; `preview(listspec)` forwards subset/list options.

## Returned results contract

- Scalars: `r(annualfreq)`, `r(ceiling)` (1 if specified, else 0).
- Macros: `r(varlist)`, `r(newvars)`, and when requested: `r(simplevars)`, `r(ratiovars)`, `r(fdiffvars)`, `r(logvars)`, `r(annualvars)`, `r(logannualvars)`, `r(multiply)`, `r(add)`, `r(<type>_multiply)`, `r(<type>_add)`.

## Verification test cases

Maintained in `tests/r/manual-fin/test-007-finreturns.R`:
1. Examples 1–4 on `finex.dta` (default simple returns, stub expansion, multiple return types + `stlabel`, `multiply(100)` and `add(ffr)` with `preview(in 1/5)`, `annualfreq(240)`).
2. `fdiff`, `logannual`, `numbered`, `replace`, `nopreview`, `float`, `ceiling`, `if`/`in`, per-option `retopts`, error checks, and `haven::read_dta()` R oracle comparisons.
