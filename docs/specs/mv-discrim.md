# Command spec: Discriminant Analysis (`discrim` and `candisc`)

- **Manual references:**
  - `discrim knn`: <https://www.stata.com/manuals/mvdiscrimknn.pdf>
  - `discrim lda`: <https://www.stata.com/manuals/mvdiscrimlda.pdf>
  - `discrim qda`: <https://www.stata.com/manuals/mvdiscrimqda.pdf>
  - `discrim logistic`: <https://www.stata.com/manuals/mvdiscrimlogistic.pdf>
  - `candisc`: <https://www.stata.com/manuals/mvcandisc.pdf>
  - `discrim estat`: <https://www.stata.com/manuals/mvdiscrimestat.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `e-class` (`discrim`, `candisc`), `r-class` (`estat`)

## Summary

| Dimension | Specification |
| --- | --- |
| Methods | `discrim lda`, `discrim qda`, `discrim logistic`, `discrim knn`, and `candisc`. Supports `i.`/`ib#.`/`ibn.` factor-variable expansion, `fweight`/`aweight`, `priors(equal\|proportional\|numlist)`, `ties(missing\|first\|nearest\|random)`, `lootable`, `notable`. |
| `knn` | Supports `mahalanobis` (whitened by $\mathbf{S}_{\text{pooled}}^{-1/2}$), uncentered `cosine`, `L2`, `L1`, `Linf`, `L(#)`, `canberra`, `Gower`, `correlation`, `matching`, `Jaccard`, `Dice`. Includes all observations tied at the $k$-th distance; posterior proportional to $(v_g / n_g)\pi_g$. |
| `logistic` | Multinomial logit MLE with Bayes log-odds adjustment $\ln(\pi_g / (n_g/N))$ for non-proportional priors, and genuine leave-one-out classification/probabilities (warm-started refit for $N \le 200$, one-step Newton–Raphson influence for $N > 200$). |
| `candisc` | Canonical discriminant eigenvalues, correlations, Wilks' lambda/chi2/p table, canonical sign based on largest-magnitude standardized loading, full `e()` matrices (`L_unstd`, `L_std`, `L_totalstd`, `canstruct`, `cmeans`, `C`, `S`, `Sinv`, `SSCP_W`, `SSCP_B`, `SSCP_T`, `Ev`, `canorr`). |
| Postestimation | `predict` (`classification`, `looclass`, `pr`, `loopr`, `clscore`, `dscore`, `mahalanobis`, `loomahal`, `group()`, `priors()`, storage type prefixes). `estat` (`summarize`, `grsummarize [, transpose]`, `grmean`, `grdistances [, generalized]`, `covariance`/`correlations`, `classfunctions`, `manova`, `anova`, `canontest`, `errorrate [, loo]`, `classtable [, loo]`, `list [, loo misclassified]`, `loadings`, `structure`) storing matrices in `r()`. |
