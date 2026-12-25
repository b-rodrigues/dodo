# stacked 0.1.0

* First release.
* Core workflow: `build_stack()` builds a stacked, Q-weighted dataset from a
  staggered-adoption panel; `stackreg()` fits the weighted event-study
  regression; `stack_coefs()`, `stack_levels()`, and `stack_summary()`
  summarise the result; `stack_plot()` and friends visualise it.
* `kappa_trade_offs()` tabulates the pre/post event-window (kappa) trade-off.
* `add_pscore_weights()` adds propensity-score weights for repeated
  cross-sections.
* Larger-than-memory support via a DuckDB backend (`duck_src()`,
  `duck_collect()`, `duck_write_parquet()`, `duck_disconnect()`).
* Bundled teaching datasets: `medicaid`, `smoke`, `acs_micro`, `signflip`
  (sign-flip example), and `unparallel` (non-parallel-trends example).
* Interactive Shiny explorer via `runInteractiveExample()`.
