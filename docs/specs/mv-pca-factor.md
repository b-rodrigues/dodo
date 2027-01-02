# Command spec: Multivariate PCA, Factor Analysis, and Rotation

- **Manual references:**
  - `pca`: <https://www.stata.com/manuals/mvpca.pdf>
  - `pca postestimation`: <https://www.stata.com/manuals/mvpcapostestimation.pdf>
  - `factor`: <https://www.stata.com/manuals/mvfactor.pdf>
  - `factor postestimation`: <https://www.stata.com/manuals/mvfactorpostestimation.pdf>
  - `rotate`: <https://www.stata.com/manuals/mvrotate.pdf>
  - `rotatemat`: <https://www.stata.com/manuals/mvrotatemat.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class` (`pca`, `pcamat`, `factor`, `factormat`, `rotate`), `r-class` (`rotatemat`, `estat`)

## Summary

| Dimension | Specification |
| --- | --- |
| Commands | `pca`, `pcamat`, `factor`, `factormat`, `rotate`, `rotatemat` |
| Options (`pca`/`pcamat`) | `correlation` (default), `covariance`, `components(#)`, `mineigen(#)` (default `1e-5`), `vce(normal)`, `novce`, `blanks(#)`, `means`, `norotated`, `sds()`, `shape()` |
| Options (`factor`/`factormat`) | `pf` (default, SMC diagonal, `mineigen=5e-6`), `pcf` (`mineigen=1.0`), `ipf` (`citerate()`, `tolerance()`), `ml` (`protect()`, `random`, `seed()`), `factors(#)`, `mineigen(#)`, `altdivisor`, `blanks(#)`, `norotated`, `sds()`, `shape()` |
| Options (`rotate`/`rotatemat`) | `varimax`, `quartimax`, `equamax`, `parsimax`, `entropy`, `oblimax`, `quartimin`, `oblimin(#)`, `promax(#)`, `cf(#)`, `target()`, `partial()`, `kaiser`/`normalize`, `blanks(#)`, `norotation`, `clear` |
| Postestimation | `predict` (`score`, `fit`, `residual`, `rstandard`, `q`, `norotated`, `center`, `regression`, `bartlett`, `stub*`), `estat` (`loadings`, `smc`, `kmo`, `anti`, `common`, `structure`, `residuals`, `rotatecompare`, `factors`, `vce`, `summarize`), `testparm` (Wald chi2 using `e(V)` after `pca, vce(normal)`) |

## Key mathematical contracts

- **PCA scores:** Eigenvectors in `e(L)` are unit-norm ($\mathbf{v}_k'\mathbf{v}_k = 1$). Component scores compute $\mathbf{z}'\mathbf{v}_k$ directly (variance $\lambda_k$), without dividing by $\sqrt{\lambda_k}$.
- **PCA VCE:** With `vce(normal)`, `e(b)` and `e(V)` follow Anderson (1963) / Girshick (1939) normal-theory asymptotics across equation `Eigenvalues` followed by `Comp1`..`Comp{f}`.
- **Factor ML:** Minimizes Jöreskog discrepancy via projected Barzilai–Borwein updates with EM fallback and Heywood floor `0.005`, reporting `e(ll)`, `e(ll_0)`, `e(chi2_1)`, `e(df_1)`.
- **Rotation identity:** Orthogonal rotations preserve $\mathbf{AT} = \mathbf{A}\mathbf{T}$; oblique rotations preserve $\mathbf{AT} = \mathbf{A}(\mathbf{T}')^{-1}$ with factor correlation matrix $\mathbf{\Phi} = (\mathbf{T}'\mathbf{T})^{-1}$. Column sign flips are applied consistently to both $\mathbf{AT}$ and $\mathbf{T}$. `rotate` preserves unrotated `e(L)` and writes `e(r_L)`, `e(r_T)`, `e(r_Phi)`, `e(r_Ev)`, `e(r_f)`.
