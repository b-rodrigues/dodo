# stacked for Stata

Stacked difference-in-differences estimation (Wing, Hollingsworth & Freedman)
— the Stata port of the R package
[stacked](https://github.com/coadywing/stacked_did_package).

Both implementations are certified against the **same golden numbers**: the
certification script (`test/cert_stacked.do`) pins the values from the R
package's test suite, so `stacked` in Stata and `stacked` in R produce
numerically identical results on the bundled datasets (ATT estimates and
standard errors agree with `fixest::feols` to 1e-6).

## Installation

Clone the repository and add the `ado` folder to your adopath:

```stata
adopath ++ "path/to/stacked_did_package_stata/ado"
```

(or copy the contents of `ado/` into your `PLUS` directory / personal ado
folder). No dependencies are required for the core commands; `reghdfe`
(`ssc install reghdfe`) is used automatically when installed and is required
only for the `absorb()` option.

## Quick start

```stata
use data/medicaid, clear

* 1. choose the event window
stacked kappa, time(year) unit(state) adopt(adopt_year) kpre(1/4) kpost(1/4)

* 2. build the stacked dataset (replaces data in memory; adds sub_exp,
*    event_time, treat, post, q_weight)
stacked build, time(year) unit(state) adopt(adopt_year) kpre(3) kpost(2)

* 3. estimate and plot
stacked reg uninsured, cluster(state)
stacked plot
stacked levels uninsured, plot
```

## Subcommands

| Command | Purpose |
|---|---|
| `stacked kappa`  | sample-size trade-offs across (kappa_pre, kappa_post) choices |
| `stacked build`  | construct the stacked dataset with Q-weights |
| `stacked reg`    | Q-weighted event-study regression + average post-period ATT |
| `stacked plot`   | event-study plot from the last `stacked reg` |
| `stacked levels` | Q-weighted mean outcome by event time and treatment status |
| `stacked pscore` | propensity-score-adjusted Q-weights (Appendix A4) |

Full syntax: `help stacked`.

Supported, matching the R package: all three control types (`both`,
`never_treated`, `not_yet_treated`) with an optional not-yet-treated horizon;
panel and repeated cross-section data; survey weights; all weight types
including the time-varying population weights (`pop_period_specific`,
`pop_total_periods`, `pop_constant`, `population_between`, `sample_share`);
high-dimensional fixed effects in `stacked reg` via `absorb()` (reghdfe).

## Larger-than-memory data (parquet via DuckDB)

The R package's `duck = TRUE` backend is ported too: `stacked` can run
directly against parquet files through DuckDB, using Stata's built-in `jdbc`
command and DuckDB's self-contained JDBC driver. The heavy work (stacking,
Q-weights, kappa counting, and the regression's exact cell compression)
happens inside DuckDB; only tiny aggregated results enter Stata memory.

```stata
* one-time: fetch the DuckDB JDBC driver (~75 MB) into your PERSONAL folder
stacked duckconnect, download

stacked duckconnect
stacked kappa, parquet("panel/*.parquet") time(year) unit(id) adopt(adopt_year)
stacked build, parquet("panel/*.parquet") time(year) unit(id) ///
    adopt(adopt_year) kpre(3) kpost(2)      // stack stays in DuckDB
stacked reg outcome, duck cluster(state)   // exact; <1s even at 75M rows
stacked plot
stacked levels outcome, duck
stacked duckdisconnect
```

The duck regression is numerically exact, not an approximation: with no
covariates the event-study model is saturated in treat x event time, so
DuckDB compresses the stack to one cell per [cluster x] treat x event time
and the WLS on cells reproduces the full-data point estimates, clustered and
iid standard errors exactly (verified against the in-memory path in the
certification suite). `examples/duck_demo.do` runs the pipeline on a 60M-row
generated panel: kappa in ~14s, build ~78s, regression ~0.5s.

Duck limitations (clear errors): panel data only for now (no repeated
cross-sections), no covariates()/absorb() in `stacked reg, duck`. All
weight types including time-varying population weights are supported.
One JDBC quirk to know: Stata's `jdbc load` cannot read DuckDB VARCHAR
results, so all internal queries return numerics only.

## Testing

```
stata-mp -b do test/cert_stacked.do
```

runs the certification suite (golden numbers from R, weight identities,
error handling). The bundled `.dta` files in `data/` are exported from the
R package's datasets.

## References

If you use this package, please cite the working paper:

Wing, C., Hollingsworth, A., & Freedman, S. (2024). Stacked
Difference-in-Differences. *Working Paper*.

The DuckDB/parquet backend builds on ideas developed in:

Lal, A., Fischer, A., & Wardrop, M. (2024). Large Scale Longitudinal
Experiments: Estimation and Inference. *arXiv:2410.09952*.
<https://arxiv.org/abs/2410.09952>

McDermott, G. [dbreg: Fast regressions on database
backends](https://github.com/grantmcdermott/dbreg).

## Acknowledgments

The DuckDB backend owes a great deal to **Grant McDermott** and his
[dbreg](https://github.com/grantmcdermott/dbreg) R package. dbreg pioneered
running regressions directly inside DuckDB via SQL sufficient statistics,
and its compression strategy — collapsing the data to design cells and
fitting weighted least squares on the compressed table — is the intellectual
blueprint for how `stacked reg, duck` estimates exactly on
larger-than-memory stacks. Our implementation is independent code
specialized to stacked DiD (Q-weights, saturated event-study designs, exact
cluster-robust corrections, and a Stata/JDBC transport), but the
architecture follows his lead. Thank you, Grant.

## Authors

Coady Wing, Alex Hollingsworth, Seth Freedman.
