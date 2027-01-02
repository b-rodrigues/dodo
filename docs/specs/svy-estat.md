# Command spec: `estat` (survey subcommands)

- **Manual reference:** <https://www.stata.com/manuals/svyestat.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `estat svyset` \| `estat effects [, deff deft meff meft srssubpop]` \| `estat lceffects exp [, deff deft meff meft srssubpop]` \| `estat size` \| `estat sd [, variance]` \| `estat strata` \| `estat cv [, nolegend]` \| `estat gof [, group(#)]` |
| Abbreviations | `estat` with unambiguous subcommand names |
| Prefixes | `quietly`, `capture` |
| Inputs | Active survey estimation result (`e(estat_cmd) == "svy_estat"`) |
| Options | `deff`, `deft`, `meff`, `meft`, `srssubpop`, `variance`, `nolegend`, `group(#)` |
| Data effects | No dataset modification |
| Printed output | Formatted diagnostic tables for design effects, linear-combination effects, subpopulation/domain sizes, population SD/variance, singleton/certainty strata counts, coefficients of variation, and Archer–Lemeshow goodness-of-fit F-test |
| Returned results | `r(deff)`, `r(deft)`, `r(meff)`, `r(meft)`, `r(_N)`, `r(_N_subp)`, `r(mean)`, `r(sd)`, `r(variance)`, `r(cv)`, `r(b)`, `r(se)`, `r(estimate)`, `r(F)`, `r(p)`, `r(df1)`, `r(df2)` |
| Errors | No active survey estimates (`r(301)`), unsupported subcommand (`r(321)`), missing variance reference matrix (`r(111)`) |
| Edge cases | `srssubpop` works with both `subpop()` and `over()` estimates; `over()` labels are preserved cleanly in `estat effects` and `estat size`; `estat sd` and `estat cv` display high-precision statistics compatible with Neyman allocation scripts |

## Detailed semantics

- `estat effects` and `estat lceffects` compute DEFF/DEFT relative to `e(V_srs)`/`e(V_srswr)` (or `e(V_srssub)`/`e(V_srssubwr)` under `srssubpop`) and MEFF/MEFT relative to `e(V_msp)`.
- For `svy: mean ..., over(...)`, `e(V_msp)` uses unweighted within-group sample variances and covariances so MEFF/MEFT match Stata 19.
- `estat size` reports weighted and unweighted counts per parameter/domain (`r(_N)`, `r(_N_subp)`).
- `estat strata` reports singleton and certainty strata counts per stage.
- `estat gof` implements the design-based Archer–Lemeshow goodness-of-fit test for survey logistic regression.

## Verification test cases

- [tests/r/manual-svy/test-006-estat.R](../../tests/r/manual-svy/test-006-estat.R)
