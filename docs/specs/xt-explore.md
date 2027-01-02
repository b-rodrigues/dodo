# Command spec: Panel setup, exploration, and quadrature checks (`[XT]`)

- **Manual references:**
  - `xt`: <https://www.stata.com/manuals/xtxt.pdf>
  - `xtset`: <https://www.stata.com/manuals/xtxtset.pdf>
  - `xtdescribe`: <https://www.stata.com/manuals/xtxtdescribe.pdf>
  - `xtsum`: <https://www.stata.com/manuals/xtxtsum.pdf>
  - `xttab` / `xttrans`: <https://www.stata.com/manuals/xtxttab.pdf>
  - `xtdata`: <https://www.stata.com/manuals/xtxtdata.pdf>
  - `xtline`: <https://www.stata.com/manuals/xtxtline.pdf>
  - `quadchk`: <https://www.stata.com/manuals/xtquadchk.pdf>
- **Status in Dodo:** `implemented`
- **Class:** `r-class` (`xtset`, `xtdescribe`, `xtsum`, `xttab`, `xttrans`), `n-class` (`xtdata`, `xtline`, `quadchk`)

## Summary

| Command | Canonical syntax | Primary effect |
| --- | --- | --- |
| `xtset` | `xtset [panelvar [timevar]] [, clear delta(#) format(%fmt) noquery]` | Declares/queries panel and optional time identifiers in `_dta[_TSpanel]`, `_dta[_TStvar]`, `_dta[_TSdelta]`, sorts data, reports balance/gaps, and stores `r(panelvar)`, `r(timevar)`, `r(balanced)`, `r(imin)`, `r(imax)`, `r(tmin)`, `r(tmax)`, `r(tdelta)`, `r(tdeltas)`, `r(tmins)`, `r(tmaxs)`, `r(tsfmt)`, `r(unit)`, `r(unit1)`, `r(gaps)`. |
| `xtdescribe` | `xtdescribe [if] [in] [, patterns(#) width(#)]` | Prints participation frequency histogram and top pattern strings; stores `r(N)`, `r(n)`, `r(min)`, `r(max)`, `r(mean)`, `r(sd)`, `r(sum)`, `r(p5)`..`r(p95)`. |
| `xtsum` | `xtsum [varlist] [if] [in]` | Decomposes mean, standard deviation, min, and max into overall, between-panel, and within-panel components; stores `r(N)`, `r(n)`, `r(Tbar)`, `r(mean)`, `r(sd)`, `r(sd_b)`, `r(sd_w)`, `r(min)`, `r(max)`, `r(min_b)`, `r(max_b)`, `r(min_w)`, `r(max_w)`. |
| `xttab` / `xttrans` | `xttab var [if] [in]` / `xttrans var [if] [in] [, freq i() t()]` | One-way overall/between/within panel tabulation (`xttab`) and one-step Markov transition matrix (`xttrans`, optionally printing counts under `freq`). |
| `xtdata` | `xtdata [varlist] [if] [in] [, be fe re ratio(#) clear]` | Transforms variables in memory to between-panel means, within-demeaned deviations, or GLS quasi-demeaned form (replaces data when `clear` is specified). |
| `xtline` | `xtline varlist [if] [in] [, overlay i() t() saving(file.svg, replace)]` | Renders panel line plots (small multiples or overlaid curves) as headless SVG into `last_graph_svg`. |
| `quadchk` | `quadchk [#1 #2] [, nooutput nofrom]` | Refits the preceding quadrature-based RE panel model at two alternative Gauss–Hermite point counts (defaulting near `2q/3` and `4q/3`), prints absolute and relative differences for the log-likelihood and every parameter, and restores the original `e()` snapshot. |

## Detailed semantics and edge cases

- `xtset` rejects duplicate `(panelvar, timevar)` pairs with `r(451)` and missing panel keys are excluded from balance calculations. Calendar display formats (`%td`, `%tw`, `%tm`, `%tq`, `%th`, `%ty`, `%tc`, `%tC`) determine `r(unit)`, `r(unit1)`, and `r(tdeltas)`.
- `xtsum` defines within-transformed values as `x_it - mean_i(x) + mean(x)`, matching the convention where within min/max are centered at the global mean.
- `xttab` counts distinct panels ever holding each value, so between percentages can sum above 100%; within percentage averages the fraction of a panel's observations matching a given value.
- `quadchk` preserves `e()`, `e(b)`, `e(V)`, `e(sample)`, and postestimation metadata regardless of whether a refit encounters an error.
- All exploration commands require a declared panel variable (`r(459)` if unset) unless overridden via `i(varname)`.
