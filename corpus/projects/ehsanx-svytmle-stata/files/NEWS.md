# svytmle for Stata: news

## 0.2.1 (16 October 2026): first public release

* IRLS steps for the logistic nuisance and fluctuation fits are now QR least squares, as in R's
  `glm.fit`. Under complete separation the earlier normal-equations step could drop a column
  mid-iteration and report a false convergence.
* Risk and odds ratios are reported as missing, with `e(rr_clamped)`, when a potential-outcome
  mean falls outside (0, 1). This can happen with AIPW.
* Clearer training-fold warnings (split by cause). A single-fold `foldvar()` is now an error.
  `estimator(aipw)` with `replace` removes stale `Q0star`/`Q1star` variables.
* The header shows the raw design df (inference still uses max(1, df)).
* The help gains a fold-balance section, the with-replacement first-stage caveat for PPS
  designs, the `subpop(if)` missing-value rule, the near-collinearity tolerance and the
  `mi estimate` seed advice. Its public-data examples now run on `webuse nhanes2`; the NHANES
  2007-2018 and `mi estimate` examples need the analytic files, which are not shipped.
* `e(cmdversion)` records the version that produced the results.
* Certification: complete-separation cases added; 909 checks across 19 cases. The 14 simulated
  cases now ship with the repository, so `cert/run_cert.do` runs without R.
* New: `R_VS_STATA.md`, a verified list of every difference from the R package.

## 0.2.0

* `estimator(aipw)`: the cross-fitted survey AIPW (R `svyaipw(arms = "cf")`, the DML ATE score)
  on the same folds and nuisance fits as the TMLE, with potential-outcome means, a full `e(V)`
  and RR/OR.
* Fold-balance diagnostics: `e(fold_exact)`, `e(n_uneven)` and `e(fold_psu)`, shown in the
  header.
* `strictfolds`: V must divide every stratum's domain PSU count and is never reduced.

## 0.1.0

* First version: the R package's primary cross-fitted survey TMLE (`arms = "cf"`).
  * PSU-level cross-fitting within strata.
  * Logistic nuisances that replicate R's `glm.fit`.
  * Weighted two-parameter targeting as in tmle 2.1.1.
  * A stratified first-stage linearization variance with t on the design df.
  * Domains through `subpop()`; nested PSU ids; RR/OR.
  * `seed()`, `foldvar()` and `generate()`.
  * Postestimation with `lincom`, `nlcom`, `test` and `mi estimate`.
* Certified against R svytmle with the R package's own folds.
