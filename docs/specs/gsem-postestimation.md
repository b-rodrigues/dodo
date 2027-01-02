# Command spec: `gsem` postestimation (`estat *`, `lcstats`, `predict`, `margins`)

- **Manual reference:** <https://www.stata.com/manuals/semgsempostestimation.pdf>
- **Status in Dodo:** `in progress`
- **Class:** `r-class` (`estat *`) / dataset-mutating (`predict`)

## Summary

| Subcommand | Purpose & Key Returned Results |
| --- | --- |
| `estat eform` | Displays exponentiated coefficients with family-specific labels (OR, RRR, IRR, HR, TR) |
| `estat sd [, variance coeflegend]` | Displays random-effect/error variance components as SDs and correlations with delta-method SEs |
| `estat lcprob [, classpr classposteriorpr nose post]` | Latent class marginal/posterior probabilities |
| `estat lcmean [, nose post]` | Latent class marginal means per outcome and class |
| `estat lcgof` | Pearson and likelihood-ratio $\chi^2$ goodness of fit over observed response patterns |
| `lcstats [namelist] [, ...]` | Latent class model comparison across both `fmm` and `gsem, lclass(...)` stored estimates |
| `estat summarize` / `estat vce` / `estat ic` | Sample summary, parameter VCE, AIC/BIC |
| `predict [type] newvarlist [if] [in] [, options]` | `mu`, `pr`, `eta`, `density`, `distribution`, `survival`, `latent` / `latent(varlist)` (`ebmeans`/`ebmodes`, `se()`), `classpr`, `classposteriorpr`, `outcome()`, `class()`, `conditional(ebmeans\|ebmodes\|fixedonly)`, `marginal`, `scores` |
| `margins` / `marginsplot` | Marginal predictions and effects for `mu`, `pr`, `eta`, `classpr`, `expression()` |

## Detailed semantics

- Postestimation routes to native `gsem` handlers strictly when `e(cmd) == "gsem" && e(cmd2).is_none() && self.last_gsem.is_some()`, preserving full compatibility with `fmm`, `irt`, `mestreg`, `xtmlogit`, and `xtheckman`.
