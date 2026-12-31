# Command spec: `meta summarize`

- **Manual reference:** <https://www.stata.com/manuals/metametasummarize.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class`

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `meta summarize [if] [in] [, options]` |
| Estimators | Random-effects (`reml`, `mle`, `ebayes`, `dlaird`, `sjonkman`, `hedges`, `hschmidt`, `icma`); common-effect / fixed-effects (`invvariance`, `mhaenszel`, `peto`) |
| Adjustments | `se(khartung[, truncated])`, `tdistribution`, `tau2(#)`, `i2(#)`, `level(#)`, `predinterval[(#)]`, `credinterval[(#)]` (default 80%) |
| Modes | Standard summary, `subgroup(varlist)`, `cumulative(var [, by(gvar) descending])`, `leaveoneout`, `sort(var)` |
| Transforms | `eform`, `or`, `rr`, `correlation`, `proportion`/`prevalence`, `transform([label:] fn[, invftopts])`, `citype(wilson)` |
| Printed output | Header (with only the 3 `Effect-size`/`Effect size`/`Std. err.` lines gated on `!nometashow`), study/group/cumulative/LOO table, pooled `theta` row, optional PI/CrI, `Test of theta = 0` (`%6.4f`), and `Test of homogeneity` (omitted for `common` model) |

## Detailed semantics

- **Individual-correction & bare-bones pooling (`icma`)**: Uses `w_j* = n_j * A_j^2` for summary estimation, heterogeneity (`tau2`, `I2`, `H2`), and `Q = H2 * (k - 1)`. For bare-bones datasets (`A_j = 1`), the printed `% weight` column displays inverse-variance percentages proportional to `n_j - 1`, matching Stata 19 output.
- **Freeman–Tukey proportions (`invftukey`)**: Supports `hmean` (default), `gmean`, `amean`, and `ivariance` back-transformation sample sizes for the overall pooled proportion. Individual study CIs use unclamped Miller (1978) back-transformation (matching Stata 19), while `citype(wilson)` reports Wilson score bounds in proportion units with a note that they apply only to individual studies. The `Test of theta = 0` statistic applies the boundary shift `asin(sqrt(1 / (n_theta + 1)))`.
- **Subgroup analysis**: Single-variable `subgroup(var)` prints per-group study tables, group `theta`, overall `theta`, the `Heterogeneity summary` table, and `Q_b`. Multi-variable `subgroup(v1 v2 ...)` prints compact group summaries, `Heterogeneity summary`, and `Tests of group differences`.
- **Precision formatting**: Header/footer p-values (`Prob > |z|`, `Prob > |t|`, `Prob > Q`) default to `%6.4f`; table `p-value` columns and `Prob > Q_b` default to `%6.3f`.

## Returned results contract

`r(N)`, `r(theta)`, `r(se)`, `r(ci_lb)`, `r(ci_ub)`, `r(tau2)`, `r(I2)`, `r(H2)`, `r(Q)`, `r(df_Q)`, `r(p_Q)`, `r(p)`, `r(z)` or (`r(t)`, `r(df_t)`), optional `r(pi_lb)`/`r(pi_ub)`, `r(seadj)`, `r(Q_b)`/`r(df_Q_b)`/`r(p_Q_b)`, `r(model)`, `r(method)`, and `r(level)`.

## Verification test cases

- [test-008-metasummarize.R](../../tests/r/manual-meta/test-008-metasummarize.R) (Examples 1–13)
- [test-027-r-oracles.R](../../tests/r/manual-meta/test-027-r-oracles.R) (`metafor::rma` and `meta::metabin`)
