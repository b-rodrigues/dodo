# stacked <img src="man/figures/logo.svg" align="right" height="200" alt="stacked logo" />

Stacked Difference-in-Differences Estimation for R

## Overview

The `stacked` package implements the stacked difference-in-differences method for causal inference with staggered treatment adoption. This approach avoids the biases that can arise with two-way fixed effects (TWFE) estimators when treatment timing varies across units.

**Documentation:** [https://coadywing.github.io/stacked_did_package/](https://coadywing.github.io/stacked_did_package/)

## Installation

```r
# Install from CRAN
install.packages("stacked")
```

## Quick Start

```r
library(stacked)
data(medicaid)

# 1. Explore kappa trade-offs
kappa_trade_offs(medicaid, "year", "state", "adopt_year",
                 kappa_pre_range = 1:4, kappa_post_range = 1:4)

# 2. Build the stacked dataset
stack <- build_stack(medicaid, "year", "state", "adopt_year",
                     kappa_pre = 3, kappa_post = 2,
                     weight_type = "unit_weights", control_type = "both")

# 3. Fit event study regression
model <- stackreg(stack, "uninsured", cluster_var = "state")

# 4. Plot results
stack_plot(model)
```

## Interactive Example

Explore stacked DiD methods interactively with a Shiny app:

```r
library(stacked)
runInteractiveExample()
```

The app demonstrates:
- Problems with stacked TWFE (sign flip, unparallel trends)
- How Q-weights solve these issues
- Decompositions and weight comparisons
- Event-study visualizations

## Key Functions

| Function | Description |
|----------|-------------|
| `build_stack()` | Create stacked dataset with Q-weights |
| `add_pscore_weights()` | Add propensity score adjusted weights |
| `kappa_trade_offs()` | Preview stacked dataset composition for different kappa values |
| `stackreg()` | Fit weighted event study regression |
| `stack_plot()` | Visualize event study results |
| `stack_plot_levels()` | Plot Q-weighted mean outcome levels for treatment and control groups |
| `stack_plot_compare()` | Compare event studies from multiple outcomes on one plot |
| `stack_coefs()` | Extract event study coefficients as a data.table |
| `stack_levels()` | Extract Q-weighted mean outcome levels as a data.table |
| `runInteractiveExample()` | Launch interactive Shiny app |

## Features

- **Flexible controls:** Use never-treated, not-yet-treated, or both as control groups
- **Multiple estimands via `weight_type`:**
  - `"unit_weights"` (default): Weight sub-experiments by share of treated units
  - `"population_between"`: Weight sub-experiments by treated population share
  - `"pop_constant"`: Full population weighting (between AND within) for constant populations
  - `"pop_total_periods"`: Full population weighting, time-invariant (sums pop across event times)
  - `"pop_period_specific"`: Full population weighting, period-specific (weights vary by event time)
  - `"sample_share"`: Weight by share of total sample
- **Survey weights:** Full support for micro-data with survey weights
- **Minimal dependencies:** Core functionality requires only `data.table`
- **Use your own regression:** The stacked data works with any regression package

## References

If you use this package, please cite the working paper:

Wing, C., Hollingsworth, A., & Freedman, S. (2024). Stacked Difference-in-Differences. *Working Paper*.

The larger-than-memory (`duck = TRUE`) backend builds on ideas developed in:

Lal, A., Fischer, A., & Wardrop, M. (2024). Large Scale Longitudinal Experiments: Estimation and Inference. *arXiv:2410.09952*. <https://arxiv.org/abs/2410.09952>

McDermott, G. [dbreg: Fast regressions on database backends](https://github.com/grantmcdermott/dbreg).

## Acknowledgments

The design of the `duck = TRUE` backend owes a great deal to **Grant
McDermott** and his [dbreg](https://github.com/grantmcdermott/dbreg)
package. dbreg pioneered running regressions directly inside DuckDB via SQL
sufficient statistics, and its compression strategy — collapsing the data to
design cells and fitting weighted least squares on the compressed table — is
the intellectual blueprint for how `stackreg()` estimates exactly on
larger-than-memory stacks here. Our implementation is independent code
specialized to the stacked DiD setting (Q-weights, saturated event-study
designs, exact cluster-robust corrections), but the architecture follows his
lead, and we expect to lean on dbreg directly for covariate models once it
gains weighted regression support. Thank you, Grant.

## Authors

- Coady Wing (Indiana University)
- Alex Hollingsworth (Ohio State University and NBER)
- Seth Freedman (Indiana University)
