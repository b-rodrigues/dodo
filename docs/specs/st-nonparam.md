# Command spec: Nonparametric survival, life tables, and epidemiological rates (`[ST]` Tier B)

- **Manual references:**
  - `ltable`: <https://www.stata.com/manuals/stltable.pdf>
  - `stci`: <https://www.stata.com/manuals/ststci.pdf>
  - `stir`: <https://www.stata.com/manuals/ststir.pdf>
  - `stmc` / `stmh`: <https://www.stata.com/manuals/ststmc.pdf>, <https://www.stata.com/manuals/ststmh.pdf>
  - `stptime` / `strate`: <https://www.stata.com/manuals/ststptime.pdf>, <https://www.stata.com/manuals/ststrate.pdf>
  - `sts` (`list`, `generate`, `test`, `graph`):
    <https://www.stata.com/manuals/ststs.pdf>,
    <https://www.stata.com/manuals/ststslist.pdf>,
    <https://www.stata.com/manuals/ststsgenerate.pdf>,
    <https://www.stata.com/manuals/stststest.pdf>,
    <https://www.stata.com/manuals/ststsgraph.pdf>
  - `stphplot` / `stcoxkm`: <https://www.stata.com/manuals/stphplotsright-censored.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class` (`stci`, `stir`, `stmc`, `stmh`, `stptime`, `sts test`), `n-class` (`ltable`, `strate`, `sts list|generate|graph`, `stphplot`, `stcoxkm`)

## Summary

- `ltable` produces actuarial life tables over unit, equal-width, or custom/open-ended intervals with optional `noadjust`, `by()`, `failure`, `hazard` (Gehan variance), `[fweight=]`, and SVG `graph`.
- `stci` computes Kaplan–Meier percentiles with Brookmeyer–Crowley log–log CIs and Collett density-based SEs, restricted mean survival time with Klein–Moeschberger SEs, and exponentially extended mean survival time (with SVG `graph`).
- `stir` computes unstratified incidence-rate differences, exact Cornfield/Clopper–Pearson IRR CIs, attributable/prevented fractions, and exact + mid-p binomial p-values.
- `stmc` computes the Mantel–Cox rate ratio controlling for analysis time clicks.
- `stmh` computes Mantel–Haenszel stratified rate ratios, `by()` effect-modification heterogeneity tests, and score tests for linear trend across exposure levels.
- `stptime` and `strate` compute person-time, failures, failure rates, log-normal CIs, SMRs against external/merged reference-rate tables (`smr() using`), and SVG rate plots.
- `sts` implements `list` (KM, failure, Nelson–Aalen, `compare`, `enter`, `risktable()`, `tmax()`), `generate` (`s`, `se(s)`, `lb(s)`, `ub(s)`, `f`, `lb(f)`, `ub(f)`, `na`/`h`, `se(na)`, `lb(na)`, `ub(na)`, `n`, `d`), `test` (`logrank`, `wilcoxon`, `tware`, `peto`, `fh(p q)`, `cox`, `strata()`, `detail`, `trend`), and `graph` (SVG survivor, failure, cumulative hazard, kernel-smoothed hazard, `risktable`/`altrisktable`, `lost`, `enter`).
- `stphplot` and `stcoxkm` render diagnostic PH-assumption SVG plots.
