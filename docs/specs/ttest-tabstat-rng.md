# Command specs: `ttest`, `tabstat`, `set seed`, `runiform()`, `rnormal()`

- **Manual references:**
  - <https://www.stata.com/manuals/rttest.pdf>
  - <https://www.stata.com/manuals/rtabstat.pdf>
  - <https://www.stata.com/manuals/rsetseed.pdf>
- **Status in Dodo:** `partial`

## Summary

- **`ttest varname == # [if] [in]`:** One-sample t-test; stores `r(N_1)`, `r(mu_1)`, `r(sd_1)`, `r(se)`, `r(t)`, `r(df_t)`.
- **`ttest varname [if] [in], by(groupvar) [unequal welch]`:** Two-sample t-test (equal-variance pooled by default, Satterthwaite under `unequal`/`welch`); stores `r(N_1)`, `r(N_2)`, `r(N_combined)`, `r(mu_1)`, `r(mu_2)`, `r(sd_1)`, `r(sd_2)`, `r(se)`, `r(t)`, `r(df_t)`.
- **`tabstat varlist [if] [in] [, statistics(list) stats(list) s(list) by(var)]`:** Prints table of summary statistics (`mean`, `sd`, `min`, `max`, `count`/`N`, `sum`, `median`/`p50`, `p25`, `p75`, `variance`).
- **`set seed #` + `runiform([a, b])` + `rnormal([m [, s]])`:** Deterministic pseudo-random number generation reproducible for a fixed seed.
