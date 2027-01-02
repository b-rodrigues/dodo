# Command spec: MANOVA, Canonical Correlation, and Procrustes

- **Manual references:**
  - `manova`: <https://www.stata.com/manuals/mvmanova.pdf>
  - `manova postestimation`: <https://www.stata.com/manuals/mvmanovapostestimation.pdf>
  - `canon`: <https://www.stata.com/manuals/mvcanon.pdf>
  - `canon postestimation`: <https://www.stata.com/manuals/mvcanonpostestimation.pdf>
  - `procrustes`: <https://www.stata.com/manuals/mvprocrustes.pdf>
  - `procrustes postestimation`: <https://www.stata.com/manuals/mvprocrustespostestimation.pdf>
  - `matrix dissimilarity`: <https://www.stata.com/manuals/mvmatrixdissimilarity.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class` (`manova`, `canon`, `procrustes`), `r-class` (`manovatest`, `estat`)

## Summary

| Dimension | Specification |
| --- | --- |
| `manova` | `depvarlist = terms [if] [in] [, noconstant]`. Uses Stata full-rank base-level dummy indicator coding (matching `regress`/`mvreg`; `test()` contrast columns match `manovatest, showorder`), `b\|a` nesting, and `/` stratum error terms. Reports Wilks' lambda, Pillai's trace, Lawley–Hotelling trace, and Roy's largest root with F-approximations. |
| `manova` postestimation | `mvreg` (replays multivariate regression equations), `manovatest` (`showorder`, term lists with optional `/ err_term`, `test(C)`, `ytransform(A)` storing `r(stat/H/E/eigvals/df/df_r/F/p)`), `predict` (`xb`, `stdp`, `residuals`, `difference`, `stddp`, `equation()`), and shared `lincom`/`test`/`contrast`/`margins`/`estat vce`/`estat summarize` (note: `margins, within()` is not yet implemented). |
| `canon` | Two-set canonical correlation with raw/standardized coefficients, canonical correlations, and sequential Wilks/Pillai/Lawley–Hotelling/Roy tests. `estat loadings` populates `r(canload11)`, `r(canload22)`, `r(canload12)`, `r(canload21)`. `predict` produces `u`, `v`, `stdu`, `stdv`. |
| `procrustes` | Orthogonal, oblique ($\text{diag}(\mathbf{A}'\mathbf{A}) = \mathbf{I}$), and unrestricted Procrustes matching with optional `norho` and `noconstant`, exact Stata `df_m`/`df_r`, `e(c)`, `e(A)`, `e(rho)`, `e(ystats)`, `predict` (`fitted`, `residuals`, `q`), and `estat summarize`/`compare`. |
| `matrix dissimilarity` | Pairwise observation or `variables` dissimilarity/similarity matrix (`L2`, `L1`, `Linf`, `Jaccard`, `matching`, `Gower`, `correlation`, `cosine`, `canberra`). |
