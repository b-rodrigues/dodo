# ineqrif

`ineqrif` is a Stata command for estimating inequality statistics and their
standard errors using recentered influence functions (RIFs). Its main
contribution is to bring RIF-based inequality estimation and inference into a
single command, reporting point estimates, analytic standard errors, and
confidence intervals for a broad range of inequality measures.

The command also allows users to save observation-level RIFs for further
distributional analysis and regression-based decomposition. It includes a
custom analytic linearization for the relative S-Gini index.

## Requirements

- Stata 15.1 or newer
- [`dstat`](https://github.com/benjann/dstat) and `moremata` for statistics other than S-Gini

Install the dependencies from SSC:

```stata
ssc install moremata, replace
ssc install dstat, replace
```

## Installation

Install the latest release directly from GitHub:

```stata
net install ineqrif, replace ///
    from("https://raw.githubusercontent.com/MarkoLedic/ineqrif/main/")
```

After installation, open the full documentation with:

```stata
help ineqrif
```

## Examples

```stata
sysuse auto, clear

* Default: S-Gini with v = 2
ineqrif price

* Weighted S-Gini and generated RIF
generate double w = weight/1000
ineqrif price [pw=w], statistics(sgini(4)) rif(rif_sg4)

* Estimate several inequality statistics and their standard errors; save RIFs
ineqrif price [pw=w], statistics(gini theil top(10)) ///
    rif(rif_gini rif_theil rif_top10)
```

Additional examples are available in [`ineqrif_examples.do`](ineqrif_examples.do).

## Supported statistics

The command supports Hoover, Gini, generalized entropy, Theil, Atkinson, mean
log deviation, coefficient of variation, logarithmic variance, variance and
standard deviation of logs, top/bottom/middle shares, Palma, quantile and share
ratios, Lorenz ordinates, percentile shares, and the relative S-Gini index.

S-Gini cannot be combined with other statistics in a single call. The custom
S-Gini implementation requires nonnegative data. Analytic linearization is
available for `v = 1` and `v > 1`; for `0 < v < 1`, use a resampling method.
S-Gini standard errors use a Kish effective sample size and do not account for
complex survey design.

## Returned results

For S-Gini, the point estimate and standard error are available as
`_b[sgini]` and `_se[sgini]`. The command also stores `e(sgini)`, `e(se)`,
`e(abs_sgini)`, `e(mean)`, `e(sum_w)`, `e(neff)`, `e(v)`, and the other results
documented in `help ineqrif`.

## Authors

- Marko Ledić
- Ivica Rubil
- Ivica Urban

## License

This project is licensed under the MIT License. See [`LICENSE`](LICENSE).

