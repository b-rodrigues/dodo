# Command spec: Correspondence Analysis and Multidimensional Scaling

- **Manual references:**
  - `ca`: <https://www.stata.com/manuals/mvca.pdf>
  - `ca postestimation`: <https://www.stata.com/manuals/mvcapostestimation.pdf>
  - `mca`: <https://www.stata.com/manuals/mvmca.pdf>
  - `mca postestimation`: <https://www.stata.com/manuals/mvmcapostestimation.pdf>
  - `mds`: <https://www.stata.com/manuals/mvmds.pdf>
  - `mdslong`: <https://www.stata.com/manuals/mvmdslong.pdf>
  - `mdsmat`: <https://www.stata.com/manuals/mvmdsmat.pdf>
  - `mds postestimation`: <https://www.stata.com/manuals/mvmdspostestimation.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class` (`ca`, `camat`, `mca`, `mds`, `mdslong`, `mdsmat`), `r-class` (`estat`)

## Summary

| Dimension | Specification |
| --- | --- |
| `ca` / `camat` | Contingency-table SVD with exact floating-point totals, `normalize(symmetric\|principal\|standard\|rprincipal\|cprincipal\|#)` where numeric power scales rows by $\sigma_k^q$ and columns by $\sigma_k^{1-q}$, crossed variables, `missing`, `rowsupp()`, `colsupp()` transition-formula projections, `rowname()`/`colname()` table titles, `, plot`, `estat` (`profiles`, `distances`, `table`, `inertia`, `loadings`, `coordinates`, `summarize`), and `predict` (`row`, `col`, `fit`, `row(#)`, `col(#)`). |
| `mca` | Weighted Burt matrix $\mathbf{B} = \mathbf{Z}'\mathbf{D}(w)\mathbf{Z}$ (linear in $w$). Supports `method(burt)` with Benzécri/Greenacre inertia adjustment (default, applied to Burt eigenvalues $\phi_t$, not $\phi_t^2$) or `noadjust`, `method(indicator)`, and `method(joint)` (Greenacre ALS diagonal-block iteration with `iterate()`, `tolerance()`, `log`). `predict` supports `rowscores` (default indicator formula) and `score(varname)` in `standard` or `principal` normalization; `estat` supports `coordinates`, `subinertia`, `inertia`, `summarize`. |
| `mds` / `mdslong` / `mdsmat` | Classical metric MDS (Mardia1/Mardia2 over all eigenvalues, Lingoes `addconstant`), modern metric MDS (SMACOF majorization for `stress`/`nstress`, gradient descent for `sammon`/`sstress`/`nsstress`/`strain`), nonmetric MDS (alternating SMACOF + PAVA isotonic regression with primary tie handling), `transform(power)` golden-section $\alpha$, `protect(#)`, `initialize(classical\|random\|from())`, `normalize(principal\|classical\|target())`, strict-triangle `shape(llower\|uupper)`, `s2d(standard\|oneminus)`. Stores configuration in `e(Y)`, plus `e(D)`, `e(W)`, `e(Ev)`, `e(Disparities)`, `e(ic)`, `e(converged)`, `e(critval)`. `predict` supports `config` (aligned to estimation sample) and `pairwise()` (including `saving()` creating a pairwise dataset). `estat` supports `config`, `stress`, `correlations`, `quantiles`, `summarize`. |
