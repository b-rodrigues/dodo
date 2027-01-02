# Command spec: Multivariate Hypothesis Tests, Reliability, and Plots

- **Manual references:**
  - `hotelling`: <https://www.stata.com/manuals/mvhotelling.pdf>
  - `mvtest means`: <https://www.stata.com/manuals/mvmvtestmeans.pdf>
  - `mvtest covariances`: <https://www.stata.com/manuals/mvmvtestcovariances.pdf>
  - `mvtest correlations`: <https://www.stata.com/manuals/mvmvtestcorrelations.pdf>
  - `mvtest normality`: <https://www.stata.com/manuals/mvmvtestnormality.pdf>
  - `alpha`: <https://www.stata.com/manuals/mvalpha.pdf>
  - `[MV]` plots: `mvscreeplot`, `mvscoreplot`, `mvbiplot`, `mvcapostestimationplots`, `mvmcapostestimationplots`, `mvmdspostestimationplots`, `mvclusterdendrogram`
- **Status in Dodo:** `implemented`
- **Class:** `r-class` (`hotelling`, `mvtest`, `alpha`, `biplot`), graph commands (`screeplot`, `loadingplot`, `scoreplot`, `cabiplot`, `caprojection`, `mcaplot`, `mcaprojection`, `mdsconfig`, `mdsshepard`, `procoverlay`, `cluster dendrogram`)

## Summary

| Dimension | Specification |
| --- | --- |
| `hotelling` | One-sample and two-sample Hotelling's $T^2$ with exact $F$ transformation and `Prob > F`. |
| `mvtest means` | One-sample, `equal`, `zero`, `equals()`, and `by()` (homogeneous Wilks/Pillai/Lawley–Hotelling/Roy; heterogeneous MNV, Wald, James, LR). |
| `mvtest covariances` | `diagonal`, `spherical`, `compound`, `block`, `equals()`, and `by()` (Box's $M$ with modified LR $\chi^2$ and Box $F$/$\chi^2$). |
| `mvtest correlations` | `compound` (Lawley $\chi^2$), `equals()` and `by()` (Jennrich $\chi^2 = \frac{1}{2}\operatorname{tr}(\mathbf{Z}^2) - \operatorname{diag}(\mathbf{Z})'(\mathbf{I} + \mathbf{R}\odot\mathbf{R}^{-1})^{-1}\operatorname{diag}(\mathbf{Z})$). |
| `mvtest normality` | Default `stats(dhansen)`. Supports Mardia skewness & kurtosis, Henze–Zirkler (standard lognormal $Z = (\ln T - (\ln E[T] - V^2/2))/V$, two-sided $p = 2\Phi(-|Z|)$), Doornik–Hansen ($\delta = 1/\sqrt{\ln\sqrt{\omega^2}}$), and `stats(all)`. |
| `alpha` | Cronbach's alpha reliability (`std`, `item`, `asis`, `generate()`). |
| Headless SVG plots | Pure SVG renderers in `src/mv_plots.rs` producing valid, data-driven SVGs stored in `last_graph_svg` and `named_graphs`, writing files on `saving(file[, replace])` (`r(602)` without `replace`), and enforcing `r(301)` when no compatible fit exists. |
