# Command spec: Multilevel `estat` Postestimation Subcommands

- **Manual references:**
  - <https://www.stata.com/manuals/meestatdf.pdf>
  - <https://www.stata.com/manuals/meestatgroup.pdf>
  - <https://www.stata.com/manuals/meestaticc.pdf>
  - <https://www.stata.com/manuals/meestatrecovariance.pdf>
  - <https://www.stata.com/manuals/meestatsd.pdf>
  - <https://www.stata.com/manuals/meestatwcorrelation.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class` (with `e-class` posting via `estat sd, post`)

## Subcommands

1. **`estat df [, method(methods) post]`**
   - Reports small-sample denominator degrees of freedom (`residual`, `repeated`, `anova`, `satterthwaite`, `kroger`) for `mixed` models and stores `r(df)`.
2. **`estat group`**
   - Displays the grouping hierarchy table (number of groups, min/avg/max observations per group) for any `[ME]` model and stores `r(N_g)`, `r(g_min)`, `r(g_avg)`, `r(g_max)`.
3. **`estat icc [, level(#)]`**
   - Computes residual intraclass correlations (or conditional ICCs for random-slope models) with delta-method SEs and logit-transformed CIs, storing `r(icc#)`, `r(se#)`, and `r(ci#)`. Supports `mixed`, `melogit`, `meprobit`, `mecloglog`, `meologit`, `meoprobit`, `metobit`, `meintreg`, and Bernoulli `meglm` (using `pi^2/3` for logit, `pi^2/6` for cloglog, and `1` for probit latent variance; not allowed for `binomial(n)` with `n > 1`).
4. **`estat recovariance [, relevel(level) correlation]`**
   - Prints estimated random-effects covariance or correlation matrices per level and stores `r(Cov#)` / `r(Corr#)`.
5. **`estat sd [, variance level(#) post coeflegend]`**
   - Transforms estimated random-effects variance components to standard deviations and correlations (or variances/covariances), with delta-method SEs and CIs. With `post`, replaces `e(b)` and `e(V)`.
6. **`estat wcorrelation [, at(id=#) covariance format(%fmt)]`**
   - Reports within-cluster marginal covariance or correlation matrices for `mixed` models and stores `r(Cov)` / `r(Corr)` and `r(G)`.
