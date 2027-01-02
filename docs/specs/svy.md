# Command spec: `svy`

- **Manual reference:** <https://www.stata.com/manuals/svysvy.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `svy [vcetype] [, svy_options] : command ...` \| `svy [, replay_options]` |
| Abbreviations | `svy` |
| Prefixes | `quietly`, `noisily`, `capture` |
| Inputs | Active `svyset` design and supported estimation command (`mean`, `total`, `proportion`, `ratio`, `tabulate`, `regress`, `logit`, `logistic`, `probit`, `cloglog`, `poisson`, `ologit`, `oprobit`, `mlogit`, `nbreg`, `glm`, `tobit`, `intreg`, `truncreg`, `stcox`, `streg`, `ivregress`, `me*`, `irt`, `fmm`) |
| Options | `subpop([varname] [if])`, `over(varlist)`, `stdize(varname)`, `stdweight(varname)`, `dof(#)`, `dofsubpop`, `noadjust`, `level(#)`, `noheader`, `nolegend`, `or`, `hr`, `irr`, `rrr`, `eform`, `coef`, `vce()` |
| Data effects | No dataset modification |
| Printed output | Design header (strata, PSUs, obs, population size, optional subpop obs/size, design df, optional calibration/poststratification/standardization lines, adjusted Wald F-test for regression models) and formatted coefficient table (no `t`/`P>|t|` columns for `mean`/`total`/`proportion`/`ratio`; optional `Subpop. df` column under `dofsubpop`) |
| Returned results | `e(prefix)="svy"`, `e(vce)`, `e(vcetype)`, `e(estat_cmd)="svy_estat"`, `e(N)`, `e(N_pop)`, `e(N_strata)`, `e(N_strata_omit)`, `e(N_psu)`, `e(N_sub)`, `e(N_subpop)`, `e(N_subpsu)`, `e(df_r)`, `e(stages)`, `e(census)`, `e(N_poststrata)`, `e(N_std)`, `e(N_stdstrata)`, `e(over)`, `e(N_over)`, `e(b)`, `e(V)`, `e(V_srs)`, `e(V_srswr)`, `e(V_srssub)`, `e(V_srssubwr)`, `e(V_msp)`, `r(table)` |
| Errors | Design not set (`r(119)`), unsupported subcommand (`r(119)`), invalid options (`r(198)`), no observations (`r(2000)`), replay without prior estimates (`r(301)`) |
| Edge cases | Missing values in target variables excluded from `e(sample)` only inside the active subpopulation; missing `over()` values excluded from `subpop` only when `subpop()` is active; census FPC (`fpc=1`) sets `e(census)=1` and prints the 100% sampling rate note; single-unit strata follow `singleunit()` mode |

## Detailed semantics

- Taylor linearization computes multistage variance across stages `1..K` using stage-level strata, sampling units, FPCs, and single-unit variance rules (`missing`, `certainty`, `scaled`, `centered`).
- Direct standardization (`stdize()` / `stdweight()`) applies to `mean`, `total`, `proportion`, and `ratio`, weighting stratum-level estimates and linearized scores by normalized standard weights.
- Postestimation commands (`lincom`, `nlcom`, `test`, `testnl`, `margins` incl. `vce(unconditional)` and `dydx() over()`, `predictnl`, `contrast`, `pwcompare`, `suest`) integrate with `e(prefix)="svy"`, `e(V)`, and `e(df_r)`.
- `ml model ..., svy` uses multistage survey linearization and supports automatic feasible initial-value search when default starting values evaluate to missing or non-finite log-likelihood.

## Returned results contract

Stores standard `e()` scalars, macros, and matrices (`e(b)`, `e(V)`, `e(sample)`), reference covariance matrices (`e(V_srs)`, `e(V_srswr)`, `e(V_srssub)`, `e(V_srssubwr)`, `e(V_msp)`), and `r(table)`.

## Verification test cases

- [tests/r/manual-svy/test-001-survey.R](../../tests/r/manual-svy/test-001-survey.R)
- [tests/r/manual-svy/test-005-directstandardization.R](../../tests/r/manual-svy/test-005-directstandardization.R)
- [tests/r/manual-svy/test-008-mlforsvy.R](../../tests/r/manual-svy/test-008-mlforsvy.R)
- [tests/r/manual-svy/test-011-subpopulationestimation.R](../../tests/r/manual-svy/test-011-subpopulationestimation.R)
- [tests/r/manual-svy/test-012-svy.R](../../tests/r/manual-svy/test-012-svy.R)
- [tests/r/manual-svy/test-015-svyestimation.R](../../tests/r/manual-svy/test-015-svyestimation.R)
- [tests/r/manual-svy/test-017-svypostestimation.R](../../tests/r/manual-svy/test-017-svypostestimation.R)
- [tests/r/manual-svy/test-024-varianceestimation.R](../../tests/r/manual-svy/test-024-varianceestimation.R)
