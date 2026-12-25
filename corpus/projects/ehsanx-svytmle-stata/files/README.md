# svytmle for Stata

Survey-weighted, PSU-level cross-fitted **TMLE** (or **AIPW**, the DML estimator) of the
population average treatment effect (risk difference) with a **design-based variance**, for
complex survey data such as NHANES.

This is the Stata implementation of the R package
[svytmle](https://github.com/ehsanx/svytmle) (Karim 2026): its primary cross-fitted TMLE and its
cross-fitted AIPW comparator. With the same folds, it reproduces
the R package to about 1e-12 (see [Certification](#certification)).

## Install

```stata
net install svytmle, from("https://raw.githubusercontent.com/ehsanx/svytmle-stata/main/")
```

Update later with `adoupdate svytmle, update`. From a local clone:
`net install svytmle, from("<path to the clone>") replace`.

Requires Stata 15 or newer (tested on Stata 15.1). There are no other dependencies.

## Quick start (public data)

NHANES II is one of Stata's example datasets (`webuse` downloads it, so it needs internet). It
has 2 PSUs in each of 31 strata, so 2 folds split every stratum evenly:

```stata
webuse nhanes2
svytmle highbp, treatment(rural) covariates(c.age##c.age i.female i.race bmi i.region) folds(2) strictfolds seed(12345)
```

```
Survey-weighted cross-fitted TMLE               Number of strata  =          31
Estimand:  ATE (risk difference)                Number of PSUs    =          62
Outcome:   highbp                               Number of obs     =      10,351
Treatment: rural                                Population size   = 117,157,513
Nuisance:  logit, unweighted                    Design df         =          31
Cross-fit: 2 folds of whole PSUs
           within strata, balanced

------------------------------------------------------------------------------
             |             Linearized
      highbp |      Coef.   Std. Err.      t    P>|t|     [95% Conf. Interval]
-------------+----------------------------------------------------------------
         ATE |   .0007339   .0245843     0.03   0.976    -.0494062    .0508739
     POmean1 |   .3682191   .0213726    17.23   0.000     .3246295    .4118087
     POmean0 |   .3674852   .0170196    21.59   0.000     .3327735     .402197
------------------------------------------------------------------------------
```

## NHANES 2007–2018 example

Example E1 of Karim (2026): short sleep (< 7 h vs 7–9 h) and obesity (BMI ≥ 30) in adults
aged 20+, six pooled cycles. The analytic file is not distributed here. The public pipeline at
[Survey-TMLE-codes](https://github.com/ehsanx/Survey-TMLE-codes) (`nhanes/00`–`02`) builds it as
an R file (`E1_imputed.rds`), and `cert/make_fixtures.R` converts it to Stata
(`cert/fixtures/N1_nhanes_E1.dta`). In the block below, `///` continues a line in a do-file; in
the Command window, type each command on one line.

```stata
* declare the design once (first-stage PSU, strata, pweight)
svyset SDMVPSU [pweight=WTMEC_POOLED], strata(SDMVSTRA)

* ATE of A on Y in the analytic domain inpop, with risk and odds ratios
svytmle Y, treatment(A) covariates(age i.sex i.race i.educ pir i.cycle i.smk i.married i.pa phq) ///
    subpop(inpop) seed(20260607) rr or
```

```
Survey-weighted cross-fitted TMLE               Number of strata  =          90
Estimand:  ATE (risk difference)                Number of PSUs    =         184
Outcome:   Y                                    Number of obs     =      57,414
Treatment: A                                    Population size   = 309,033,079
Nuisance:  logit, unweighted                    Subpop. no. obs   =      30,983
Cross-fit: 2 folds of whole PSUs                Subpop. size      = 212,636,714
           within strata, 4 strata uneven       Design df         =          94
Subpop.:   inpop

------------------------------------------------------------------------------
             |             Linearized
           Y |      Coef.   Std. Err.      t    P>|t|     [95% Conf. Interval]
-------------+----------------------------------------------------------------
         ATE |   .0435657   .0080033     5.44   0.000     .0276749    .0594565
     POmean1 |   .4044401   .0074681    54.16   0.000     .3896119    .4192682
     POmean0 |   .3608744   .0060738    59.42   0.000     .3488148     .372934
------------------------------------------------------------------------------

Relative effects (delta method on the log scale, t with design df):
  Risk ratio     1.1207   [95% CI    1.0756,    1.1677]
  Odds ratio     1.2027   [95% CI    1.1247,    1.2861]
```

Estimates depend on the folds, so a different seed gives slightly different numbers (over 20
seeds the ATE varied with an SD of about 0.09 of its SE).

Key points:

* The design is read from `svyset` and never changed. PSU ids that repeat across strata are
  treated as nested.
* Select domains with `subpop()`, not `if`. The variance is computed on the full design
  (subset the design, not the data).
* Nuisance models are main-terms logistic regressions; put flexibility into `covariates()`
  (factor variables, interactions, polynomials). Out-of-fold nuisance models are unweighted by
  default, which is consistent when sampling is non-informative given the covariates.
  `nuisance(survey)` fits them survey-weighted, as a sensitivity analysis that the theory does
  not cover.
* Domains never silently lose observations: missing outcome, treatment, covariate, or design
  variables inside the domain are errors (define the domain as complete cases, or impute).
* `e(b)` holds `ATE POmean1 POmean0` with the full design covariance `e(V)` and the design df
  `e(df_r)`, so `lincom`, `nlcom`, `test`, and `mi estimate:` work.
* `estimator(aipw)` gives the cross-fitted AIPW (one-step / DML) estimator on the same folds
  and nuisance models; with the same `seed()` the two estimators use identical folds.
* Fold balance: `e(fold_exact)`, `e(n_uneven)`, and `e(fold_psu)` report whether the PSU folds
  split every stratum evenly. `strictfolds` requires exact balance: V must divide every stratum's
  domain PSU count, and it is never reduced.

See `help svytmle` for all options, the method, and stored results, and [NEWS.md](NEWS.md) for
the version history.

## Scope of v0.2

Included:

* the cross-fitted TMLE and AIPW for a binary outcome and a binary treatment;
* `svyset` designs (strata, first-stage PSUs, pweights) and domains;
* unweighted or survey-weighted nuisances;
* RR/OR;
* reproducible folds (`seed()`, `foldvar()`) and fold-balance diagnostics.

Not yet included:

* machine-learning learners;
* continuous outcomes;
* replicate-weight variance;
* the R package's single-fit comparison arms.

## Differences from the R package

The reference is R **svytmle 0.1.2** (`remotes::install_github("ehsanx/svytmle@5534234")`).
With the same folds and `learners = "SL.glm"`, the Stata command reproduces R's
`svytmle(arms = "cf")` and the ATE of `svyaipw(arms = "cf")` to about 1e-12. The differences are:

* **R only:** SuperLearner libraries, the comparison arms, Gaussian outcomes, replicate-weight
  variance.
* **Stata only:**
  * AIPW on the same folds as the TMLE, with PO means and RR/OR;
  * fold-balance diagnostics and `strictfolds`;
  * `foldvar()`, `e(rngstate)`, `generate()`;
  * up-front errors for degenerate inputs.
* **Different conventions:**
  * seeds and the random-number generator;
  * missing values inside a `subpop(if ...)` condition (Stata counts missing as +infinity, so
    `subpop(if bmi >= 25)` keeps missing `bmi`; R stops on NA);
  * seeds under `mi estimate`;
  * the RR/OR clamp;
  * the near-collinearity tolerance.

See [R_VS_STATA.md](R_VS_STATA.md) for the full, verified list and for how to reproduce an R
analysis in Stata.

## Certification

`cert/make_fixtures.R` runs the R package (`svytmle(arms = "cf")` and `svyaipw(arms = "cf")`,
both with `learners = "SL.glm"`) on 19 cases and exports the data, the exact folds R drew, and
R's results. The cases are the four NHANES analyses E1–E4 (E1 also with survey-weighted
nuisances) plus 14 simulated designs:

* nested PSU ids, and domains that leave PSUs empty;
* unstratified and observation-level designs;
* n = 80, and 2 PSUs per stratum;
* a factor base level confined to one PSU, so a training fold is rank-deficient;
* a covariate with a huge offset, zero weights, and complete separation;
* survey-weighted nuisances.

`cert/run_cert.do` re-estimates each case in Stata with `foldvar()` and compares every reported
quantity, down to the per-observation propensity scores and influence functions. It also checks
invariants, postestimation (`lincom`, `mi estimate`), and 20 error paths.

**Rerun the Stata side (no R needed).** The 14 simulated fixtures ship in `cert/fixtures/`. From
the repository root:

```
stata -b do cert/run_cert.do      # 679 checks on the 14 simulated cases
# Windows: StataSE-64.exe /e do cert/run_cert.do
# Stata batch always exits 0: read run_cert.log (in the current directory) for
# "CERTIFICATION PASSED"; with a path argument the log is named after the path's last folder
```

With the NHANES fixtures present as well, the run covers all 19 cases: 909 checks, all passing
(`cert/cert_results.csv`). A run with fixtures missing writes `cert/cert_results_partial.csv`
instead, and it fails if the number of checks is not the expected 46 per case plus 35.

**Rebuild the R reference.** Use the certified stack: R 4.5.1, svytmle 0.1.2 (commit 5534234),
tmle 2.1.1, survey 4.4-8, SuperLearner 2.0-29, and haven. Other versions may move the reference
values. Then run:

```
Rscript cert/make_fixtures.R . <folder with E1_imputed.rds ... E4_imputed.rds>
```

Without the NHANES folder, the script rebuilds the simulated cases and keeps the earlier NHANES
rows of `expected.csv` and `manifest.csv`.

Stata and R agree to about 1e-12, with two exceptions. Under complete separation, where R's
`glm.fit` itself does not converge, they agree to about 1e-10. For a covariate whose mean is about
a million times its SD, they agree to 2.5e-9 because of R's own rounding.

## Poster

[docs/poster](docs/poster) holds the poster for the 2026 Canadian Stata Conference (Vancouver,
5–6 November 2026): the PDF, its sources, and the do-files behind every number.

## Citation

If you use svytmle, please cite the paper (the [CITATION.cff](CITATION.cff) file also describes
the software):

> Karim, M. E. (2026). Cross-Fitted Survey-Weighted TMLE with Design-Based Variance for Causal
> Machine Learning. arXiv:2606.30918. https://doi.org/10.48550/arXiv.2606.30918

```bibtex
@misc{karim2026svytmle,
  author        = {Karim, M. Ehsan},
  title         = {Cross-Fitted Survey-Weighted {TMLE} with Design-Based Variance for Causal Machine Learning},
  year          = {2026},
  eprint        = {2606.30918},
  archivePrefix = {arXiv},
  primaryClass  = {stat.ME},
  doi           = {10.48550/arXiv.2606.30918}
}
```

Methods: van der Laan and Rose (2011), *Targeted Learning*; Chernozhukov et al. (2018),
*Econometrics Journal* 21: C1–C68; Binder (1983), *International Statistical Review* 51:
279–292. Data in the examples: NHANES 2007–2018, National Center for Health Statistics; NHANES II
as distributed by StataCorp (`webuse nhanes2`).

## License and contact

GPL-3.0-or-later; see [LICENSE.md](LICENSE.md). Copyright (C) 2026 M. Ehsan Karim.

Report problems at [github.com/ehsanx/svytmle-stata/issues](https://github.com/ehsanx/svytmle-stata/issues),
with the output of `which svytmle` and your Stata version. Contact: M. Ehsan Karim,
School of Population and Public Health, University of British Columbia (ehsan.karim@ubc.ca).
