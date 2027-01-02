# Command spec: `svy: tabulate`

- **Manual reference:** <https://www.stata.com/manuals/svysvytabulateoneway.pdf>, <https://www.stata.com/manuals/svysvytabulatetwoway.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `svy: tabulate varname1 [varname2] [if] [in] [, options]` \| `svy: tabulate [, replay_options]` |
| Abbreviations | `svy: tab[ulate]` |
| Prefixes | `svy`, `svy, subpop():`, `quietly`, `capture` |
| Inputs | One or two categorical variables plus optional `tab(varname)` for weighted totals |
| Options | `count`, `cell`, `row`, `column`, `obs`, `se`, `ci`, `deff`, `deft`, `cv`, `srssubpop`, `percent`, `proportion`, `vertical`, `nomarginals`, `nolabel`, `missing`, `pearson`, `lr`, `null`, `wald`, `llwald`, `noadjust` (`noadj`), `format(%fmt)`, `level(#)`, `tab()`, `stdize()`, `stdweight()`, `collect[(name)]` |
| Data effects | No dataset modification; `collect` populates the named collection (default `Tabulate`) |
| Printed output | One-way or two-way survey table with requested statistics, logit-transformed CIs, optional DEFF/DEFT/CV, and Rao–Scott Pearson/LR/Wald/LL-Wald independence tests |
| Returned results | `e(r)`, `e(c)`, `e(N)`, `e(N_pop)`, `e(N_strata)`, `e(N_psu)`, `e(df_r)`, `e(b)`, `e(V)`, `e(Prop)`, `e(Row)`, `e(Col)`, `e(Deff)`, `e(Deft)` (stored `1 x rc`), `e(V_srs)`, `e(V_row)`, `e(V_col)`, `e(mgdeff)`, `e(cvgdeff)`, `e(cun_Pear)`, `e(F_Pear)`, `e(df1_Pear)`, `e(df2_Pear)`, `e(p_Pear)`, `e(cun_Penl)`, `e(F_Penl)`, `e(df1_Penl)`, `e(df2_Penl)`, `e(p_Penl)`, `e(cun_LR)`, `e(F_LR)`, `e(df1_LR)`, `e(df2_LR)`, `e(p_LR)`, `e(cun_LRnl)`, `e(F_LRnl)`, `e(df1_LRnl)`, `e(df2_LRnl)`, `e(p_LRnl)`, `e(cun_Wald)`, `e(Fun_Wald)`, `e(pun_Wald)`, `e(F_Wald)`, `e(p_Wald)`, `e(cun_LLW)`, `e(Fun_LLW)`, `e(F_LLW)`, `e(p_LLW)` |
| Errors | Design not set (`r(119)`), invalid option (`r(198)`), replaying an item not computed in the original run (`r(111)`) |
| Edge cases | Zero cells set LR tests to missing; subpopulation tests use `n_obs` for uncorrected chi-squared scaling (`e(cun_Pear)`, `e(cun_LR)`) and `n_sub` for Rao–Scott corrections; `%w.dg` formats large counts in scientific notation with `d` significant digits |

## Detailed semantics

- Confidence intervals for proportions use the logit transformation with design degrees of freedom.
- Two-way tables compute all eight design-based independence tests (Pearson, Pearson-null, LR, LR-null, Wald, LL-Wald, plus unadjusted variants).
- `svy: tabulate, ...` replays the stored tabulation and enforces `r(111)` when requesting variance-dependent items (`se`, `ci`, `deff`, `deft`, `cv`) that were not computed on the estimation run.
- `collect` registers dimensions, value labels, and cell values so `collect layout` and `collect export` work directly on survey tables.

## Verification test cases

- [tests/r/manual-svy/test-019-svytabulateoneway.R](../../tests/r/manual-svy/test-019-svytabulateoneway.R)
- [tests/r/manual-svy/test-020-svytabulatetwoway.R](../../tests/r/manual-svy/test-020-svytabulatetwoway.R)
