# stacked

Stacked difference-in-differences with corrective (Q) weights, in **R** and
**Stata**.

Wing, Freedman & Hollingsworth, *Stacked Difference-in-Differences*. 2024 (https://www.nber.org/papers/w32054). New version coming soon. 

Project site: <https://stacked-did.pages.dev>.

This repository hosts both R and Stata implementations.

## Layout

```
stacked/
├── R/
│   └── stacked/     # the R package (DESCRIPTION, R/, man/, data/, vignettes/, tests/, inst/)
└── Stata/           # the Stata package (ado/, help, data/, examples/, cert test)
```

Each implementation has the same workflow: build the stack, screen the
kappa (pre/post window) trade-offs, run the Q-weighted regression, and plot /
summarize the results.

| Task | R | Stata |
| --- | --- | --- |
| Build the stacked dataset | `build_stack()` | `stacked build` |
| Screen kappa trade-offs | `kappa_trade_offs()` | `stacked kappa` |
| Q-weighted regression | `stackreg()` | `stacked reg` |
| Event-study / level plots | `stack_plot()`, `stack_plot_levels()` | `stacked plot`, `stacked levels` |
| Timing-group decomposition | `stack_summary()` | `stacked summary` |
| Propensity-score weights | `add_pscore_weights()` | `stacked pscore` |
| Larger-than-memory (DuckDB) | `build_stack(duck = TRUE)` | `stacked ... , duck` |

## Install

**R** (from this repository, until it is on CRAN):

```r
# install.packages("remotes")
remotes::install_github("hollina/stacked", subdir = "R/stacked")
```

**Stata** (from this repository, until it is on SSC):

```stata
net install stacked, ///
    from("https://raw.githubusercontent.com/hollina/stacked/main/Stata") replace
```

## Datasets

Both implementations ship the same example datasets (`medicaid`, `smoke`,
`acs_micro`, `signflip`, `unparallel`) — as `.rda` under `R/stacked/data/` and
as `.dta`/`.parquet` under `Stata/data/` — so results can be cross-checked
across languages.

## Regenerating the Stata test fixtures

The large DuckDB test artifacts are intentionally **not** committed (they are
listed in `.gitignore`). `Stata/test/cert_stacked.do` regenerates them on
demand: it downloads the DuckDB JDBC jar from Maven if it is missing and writes
the parquet fixtures from `Stata/data/*.dta`. Just run the certification
script from the `Stata/` directory.

## License

MIT — see [LICENSE](LICENSE). © 2025 Coady Wing, Alex Hollingsworth, and Seth
Freedman.
