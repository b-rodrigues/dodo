# contdid: Continuous Treatment Difference-in-Differences for Stata

A Stata implementation of the continuous treatment DiD estimator from Callaway, Goodman-Bacon, and Sant'Anna (2024), "Difference-in-Differences with a Continuous Treatment" ([arXiv: 2107.02637](https://arxiv.org/abs/2107.02637)).

---

> **DISCLAIMER**
>
> This is an **UNOFFICIAL** Stata translation of the R package [`contdid`](https://github.com/bcallaway11/contdid). It is **NOT** authored by or endorsed by Callaway, Goodman-Bacon, or Sant'Anna.
>
> The R-to-Stata translation was done with the assistance of **Claude** (Anthropic AI).
>
> **Users should verify results against the official R package and report any discrepancies.** The official R implementation is at: https://github.com/bcallaway11/contdid

---

## Installation

```stata
net install contdid, from("https://raw.githubusercontent.com/Seb-f-Johansson/contdid-stata/main") replace
```

Or clone the repository and add the directory to your Stata ado-path:

```stata
adopath + "path/to/contdid-stata"
```

**Requirements:** Stata 14.0 or later.

## Quick Start

```stata
* Simulate test data
contdid_simulate, n(5000) seed(42)

* Estimate
contdid Y, dose(dose) group(group) time(time) id(id) biters(500)

* Plot dose-response curves
contdid_plot_att
contdid_plot_acrt

* Event study
contdid_plot_es
```

## Commands

### `contdid` -- Main estimation

```
contdid depvar, dose(varname) time(varname) id(varname)
    [group(varname) degree(#) nknots(#) biters(#)
     baseperiod(#) ndvals(#) alpha(#) nocomparison comppctile(#)]
```

| Option | Default | Description |
|--------|---------|-------------|
| `dose(varname)` | *required* | Continuous treatment dose (0 for never-treated) |
| `time(varname)` | *required* | Time period variable |
| `id(varname)` | *required* | Panel unit identifier |
| `group(varname)` | -- | Treatment cohort (0 = never-treated, positive = cohort period) |
| `degree(#)` | 3 | B-spline degree |
| `nknots(#)` | 0 | Number of interior knots |
| `biters(#)` | 1000 | Multiplier bootstrap iterations |
| `baseperiod(#)` | gval - 1 | Base (reference) period |
| `ndvals(#)` | 50 | Number of dose evaluation points |
| `alpha(#)` | 0.05 | Significance level |
| `nocomparison` | -- | No comparison group mode (ATT relative to d_min) |
| `comppctile(#)` | -- | Use bottom #% of dose as comparison group |

One of `group()`, `nocomparison`, or `comppctile()` must be specified.

### `contdid_plot_att` -- ATT dose-response plot

```
contdid_plot_att [, title(string) saving(filename) scheme(schemename)
    lcolor(colorstyle) lwidth(linewidthstyle) lpattern(linepatternstyle)
    cicolor(colorstyle) ubcolor(colorstyle) citype(string)
    nouband noci xtitle(string) ytitle(string) yline(string) noyline
    legend(string) graphopts(string)]
```

### `contdid_plot_acrt` -- ACRT dose-response plot

Same options as `contdid_plot_att`.

### `contdid_plot_es` -- Event study plot

```
contdid_plot_es [, att acrt title(string) saving(filename) scheme(schemename)
    mcolor(colorstyle) msymbol(symbolstyle) msize(markersizestyle)
    cicolor(colorstyle) ciwidth(linewidthstyle)
    xtitle(string) ytitle(string) noyline noxline
    legend(string) graphopts(string)]
```

By default plots the overall ATT by period. Specify `acrt` to plot overall ACRT instead.

### `contdid_export` -- Export results to datasets

```
contdid_export, prefix(string) [replace]
```

Exports three `.dta` files:
- `{prefix}_att_dose.dta` -- ATT(d) dose-response curve
- `{prefix}_acrt_dose.dta` -- ACRT(d) dose-response curve
- `{prefix}_event_study.dta` -- Period-by-period overall ATT and ACRT

### `contdid_simulate` -- Simulate test data

```
contdid_simulate, n(#) [tmin(#) tmax(#) gval(#)
    share_treated(#) dose_linear(#) dose_quadratic(#) seed(#)]
```

| Option | Default | Description |
|--------|---------|-------------|
| `n(#)` | *required* | Number of cross-sectional units |
| `tmin(#)` | 2010 | First time period |
| `tmax(#)` | 2019 | Last time period |
| `gval(#)` | 2013 | Treatment cohort period |
| `share_treated(#)` | 0.7 | Share of units that are treated |
| `dose_linear(#)` | 2 | Linear coefficient in true ATT(d) |
| `dose_quadratic(#)` | -1 | Quadratic coefficient in true ATT(d) |
| `seed(#)` | 12345 | Random number seed |

The DGP produces: `ATT(d) = dose_linear * d + dose_quadratic * d^2` and `ACRT(d) = dose_linear + 2 * dose_quadratic * d`.

## Stored Results

After `contdid`, the following are stored in `e()`:

**Scalars:**
- `e(overall_att)`, `e(overall_acrt)` -- Overall estimates
- `e(se_overall_att)`, `e(se_overall_acrt)` -- Bootstrap standard errors
- `e(crit_att)`, `e(crit_acrt)` -- Sup-t critical values for uniform bands
- `e(N)`, `e(N_treated)`, `e(N_comparison)` -- Sample sizes
- `e(n_post)`, `e(ndvals)` -- Number of post-periods and dose evaluation points

**Matrices:**
- `e(att_dose)` -- ATT(d) results (dose, att, se, ci_lo, ci_hi, ub_lo, ub_hi)
- `e(acrt_dose)` -- ACRT(d) results (dose, acrt, se, ci_lo, ci_hi, ub_lo, ub_hi)
- `e(period_results)` -- Per-period results (period, att, se_att, ci_lo_att, ci_hi_att, acrt, se_acrt, ci_lo_acrt, ci_hi_acrt)

## Examples

See `examples/example_contdid.do` for a complete worked example.

## References

Callaway, B., Goodman-Bacon, A., and Sant'Anna, P. H. C. (2024). "Difference-in-Differences with a Continuous Treatment." *arXiv preprint arXiv:2107.02637*. https://arxiv.org/abs/2107.02637

Official R package: https://github.com/bcallaway11/contdid

## License

MIT License. See [LICENSE](LICENSE).

## Author

Unofficial Stata translation by Sebastian F. Johansson (BI Norwegian Business School), with the assistance of Claude (Anthropic AI).

Bug reports and contributions: https://github.com/Seb-f-Johansson/contdid-stata/issues
