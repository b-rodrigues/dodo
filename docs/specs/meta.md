# Command spec: `meta`, `meta data`, `meta set`, `meta esize`, `meta psycorr`, `meta update`, `meta query`, `meta clear`

- **Manual references:**
  - <https://www.stata.com/manuals/metameta.pdf>
  - <https://www.stata.com/manuals/metametadata.pdf>
  - <https://www.stata.com/manuals/metametaesize.pdf>
  - <https://www.stata.com/manuals/metametaset.pdf>
  - <https://www.stata.com/manuals/metametapsycorr.pdf>
  - <https://www.stata.com/manuals/metametaupdate.pdf>
- **Status in Dodo:** `implemented`
- **Class:** dataset-declaring commands (`n-class` / characteristic-backed) and `meta query` (`r-class`)

## Summary

| Dimension | Specification |
| --- | --- |
| Syntax | `meta set esvar sevar \| cilvar ciuvar [, options]`; `meta esize varlist [, options]`; `meta psycorr rvar nvar [, options]`; `meta update [, options]`; `meta query [, short]`; `meta clear` |
| Data effects | Writes `_meta_*` dataset characteristics and `_meta_id`, `_meta_studylabel`, `_meta_es`, `_meta_se`, `_meta_cil`, `_meta_ciu` (plus `_meta_studysize`, `_meta_var`, `_meta_A`, `_meta_a`, `_meta_rxy`, artifact columns for `meta psycorr`) |
| Printed output | Structured setting summary block (`Study information`, `Data information`, `Effect size`, `Precision`, `Model and method`; `meta query` prints `data not meta set` with rc 0 when undeclared) |
| Errors | Undeclared data (`r(119)`), invalid option or missing `nu()` with BVIRR + unrestricted reliability (`r(198)`), zero-observation sets (`r(2000)`) |

## Detailed semantics

- **Generic declaration (`meta set`)**: Accepts either `(esvar, sevar)` or `(esvar, cilvar, ciuvar)` and derives the standard error from symmetric normal confidence bounds controlled by `civarlevel(#)` (default 95).
- **Effect-size computation (`meta esize`)**:
  - 6 variables (`n1 m1 sd1 n2 m2 sd2`): Hedges' *g* (default; exact Gamma or approximate bias factor, optional `holkinse`), Cohen's *d*, Glass's Δ, and mean difference (`mdiff`, pooled homoscedastic default matching Stata 19 and `metafor::escalc(vtype="HO")`, optional `unequal`).
  - 4 variables (`n11 n12 n21 n22`): log odds ratio (`lnoratio`), log risk ratio (`lnrratio`), risk difference (`rdiff`), log Peto odds ratio (`lnpetoor`), with `zerocells()` supporting `default`, `none`, `tacc`, and constant adjustments (`only0`, `allif0`, `all`).
  - 2 variables (`r n` with `fisherz`/`correlation`, or `e n` for single proportions): Fisher's *z*, raw correlation, or Freeman–Tukey double-arcsine proportion (`ftukeyprop`, scaled at `2 × metafor::escalc(measure="PFT")` per Stata 19 convention) and logit proportion (`logitprop`).
- **Psychometric correlations (`meta psycorr`)**:
  - Pre-correction for artificial dichotomization (`xdich()`, `ydich()`) and small-sample bias (`small`), adjusting sample size `n*` using individual observed correlation variance `((1 - r^2)^2) / (n - 1)` before reliability/range-restriction steps.
  - Supports bare-bones, measurement-error-only, univariate direct/indirect range restriction (`uvdrr`, `uvirr` on X or Y, including unrestricted reliability and true *u*-ratios with optional `idvar` mixtures), bivariate direct (`bvdrr`, Alexander et al. 1987), and bivariate indirect (`bvirr`, Case V / Bryant & Gokhale 1972 / Dahlke & Wiernik 2020 with sample-size weighted artifact means in the delta-method variance and delta-transformed reliability variance).
  - Missing-artifact imputation supports `bootstrap` (deterministic `seed()`/`rseed()`), `mean`, `wmean`, `perfect`, and `none`.
- **Update/Query/Clear**: `meta update` updates declared model, method, level, labels, show flags, effect-size/zero-cell settings (for `meta esize` data), and psychometric options such as `nu()`, `signrxz()`, `signryz()`, and `impute()` (re-running `meta psycorr`). `meta clear` removes all `_meta_*` variables and characteristics.

## Returned results contract

`meta query` stores `r(K)`, `r(datatype)`, `r(estype)`, `r(eslabel)`, `r(esvar)`, `r(sevar)`, `r(model)`, `r(method)`, and `r(level)`.

## Verification test cases

- [test-001-meta.R](../../tests/r/manual-meta/test-001-meta.R) through [test-006-metaupdate.R](../../tests/r/manual-meta/test-006-metaupdate.R)
- [test-027-r-oracles.R](../../tests/r/manual-meta/test-027-r-oracles.R) (`metafor::escalc` and exact R psychometric checks)
