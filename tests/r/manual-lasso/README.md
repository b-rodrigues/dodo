# Stata 19 Lasso Reference Manual (`[LASSO]`) example tests

These tests walk the table of contents of the
[Stata 19 Lasso Reference Manual](https://www.stata.com/bookstore/lasso-reference-manual/)
entry by entry. Each entry gets one dedicated test file faithfully encoding the
worked examples, quick starts, options, printed output, exported SVG plots,
and stored `e()`/`r()` results from the manual (exact manual URL cited in each
file), supplemented by R oracles (`glmnet`, base `stats`, and exact closed-form
formulas) verified against Stata 19 manual printouts.

Assets are downloaded on demand from Stata Press R19 into the gitignored
`tests/r/manual-lasso/data/` directory (see `data/README.md`).

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-lasso/runner.R'
```

## Non-command / reference entries

| TOC entry | Manual entry | Notes |
| --- | --- | --- |
| `Inference requirements` | <https://www.stata.com/manuals/lassoinferencerequirements.pdf> | Advisory narrative, no runnable commands |
| `Glossary` | <https://www.stata.com/manuals/lassoglossary.pdf> | Terminology glossary |

## Index

| # | TOC entry | Manual entry | Test file | Notes |
| --- | --- | --- | --- | --- |
| 001 | `Lasso intro` | <https://www.stata.com/manuals/lassolassointro.pdf> | `test-001-lassointro.R` | Overview workflows across linear/logit/probit/poisson/cox & `dsregress` |
| 002 | `Lasso inference intro` | <https://www.stata.com/manuals/lassolassoinferenceintro.pdf> | `test-002-lassoinferenceintro.R` | Conceptual workflow comparing `lasso`, `dsregress`, `poregress`, `xporegress` |
| 003 | `bicplot` | <https://www.stata.com/manuals/lassobicplot.pdf> | `test-003-bicplot.R` | SVG export, `xunits()`, `nobicline`, `nolsline`, `minmax`, `alpha()`, `for()`, `xfold()`, `resample()`, `data(, replace)` |
| 004 | `coefpath` | <https://www.stata.com/manuals/lassocoefpath.pdf> | `test-004-coefpath.R` | `auto` linear + `elasticnet`, `legend(on)`, `xunits(rlnlambda)`, `xline()`, `alpha(.75)`, `rawcoefs`, `breathe` `dsregress`/`xporegress` |
| 005 | `Collinear covariates` | <https://www.stata.com/manuals/lassocollinearcovariates.pdf> | `test-005-collinearcovariates.R` | Full collinear indicator sets `g1 g2 g3`, `i.group`, `(alwaysvars)` collinearity |
| 006 | `cvplot` | <https://www.stata.com/manuals/lassocvplot.pdf> | `test-006-cvplot.R` | SVG export, `xunits()`, `se`, `nocvline`, `nolsline`, `seline`, `hrefline`, `for()`, `xfold()`, `resample()`, `data(, replace)` |
| 007 | `dslogit` | <https://www.stata.com/manuals/lassodslogit.pdf> | `test-007-dslogit.R` | `or` default vs `coef`, `vce(robust|cluster|oim)`, `offset()`, `selection()`, `sqrtlasso`, `missingok`, `reestimate`, `e()`, R oracle |
| 008 | `dspoisson` | <https://www.stata.com/manuals/lassodspoisson.pdf> | `test-008-dspoisson.R` | `irr` default vs `coef`, `vce(robust|cluster|oim)`, `offset()`, `exposure()`, `selection()`, `reestimate`, `e()`, R oracle |
| 009 | `dsregress` | <https://www.stata.com/manuals/lassodsregress.pdf> | `test-009-dsregress.R` | `vce(robust|cluster|ols|hc2|hc3)`, `selection()`, `sqrtlasso`, `missingok`, `reestimate`, `e()`, R oracle |
| 010 | `elasticnet` | <https://www.stata.com/manuals/lassoelasticnet.pdf> | `test-010-elasticnet.R` | Examples 1–4 on `fakesurvey_vl` and `fakesurvey2_vl`, `alpha()`, `alpha(0)` ridge, `crossgrid()`, `lassogof`, R `glmnet` oracle |
| 011 | `estimates store` | <https://www.stata.com/manuals/lassoestimatesstore.pdf> | `test-011-estimatesstore.R` | `estimates store`/`restore`/`save`/`use` (`.ster` + `.stxer`), `lassogof`, `lassocoef`, `lassoselect`, `cvplot`, `bicplot` |
| 012 | `Inference examples` | <https://www.stata.com/manuals/lassoinferenceexamples.pdf> | `test-012-inferenceexamples.R` | Sections 1–6 on `breathe`+`no2.do`, `mroz`, `lassoex` |
| 013 | `lasso` | <https://www.stata.com/manuals/lassolasso.pdf> | `test-013-lasso.R` | `sysuse auto` CV, `lassoknots`, `cvplot`, `alllambdas`, `stop(0)`, `lassocoef`, `regress`, `predict`, `lassoselect id = 15`, R `glmnet` oracle |
| 014 | `lasso postestimation` | <https://www.stata.com/manuals/lassolassopostestimation.pdf> | `test-014-lassopostestimation.R` | `predict` `penalized`/`postselection`/`xb`/`pr`/`n`/`ir`/`hr`/`basesurv`/`basechazard`/`basehc`/`nooffset` |
| 015 | `lassocoef` | <https://www.stata.com/manuals/lassolassocoef.pdf> | `test-015-lassocoef.R` | Examples 1–3 on `fakesurvey_vl`, `mroz2`, `breathe`; `display(x|u|coef)`, `sort()`, `nofvlabel`, `nolegend`, `r(coef)` |
| 016 | `lasso examples` | <https://www.stata.com/manuals/lassolassoexamples.pdf> | `test-016-lassoexamples.R` | Full `fakesurvey` -> `vl` -> linear/adaptive/20-fold/BIC/high-dim/logit/probit/poisson and `lungcancer` Cox workflow |
| 017 | `lasso fitting` | <https://www.stata.com/manuals/lassolassofitting.pdf> | `test-017-lassofitting.R` | `stop()`, `cvtolerance()`, `alllambdas`, `strict`, `stopok`, `gridminok`, `bictolerance()`, `selection(none)` |
| 018 | `lassogof` | <https://www.stata.com/manuals/lassolassogof.pdf> | `test-018-lassogof.R` | Examples 1–2 linear/logit/probit on `fakesurvey_vl`, `over(sample)`, `postselection`, `noweights`, out-of-sample `.ster`, R oracle |
| 019 | `lasso inference postestimation` | <https://www.stata.com/manuals/lassolassoinferencepostestimation.pdf> | `test-019-lassoinferencepostestimation.R` | `predict`, `predictnl`, `contrast`, `lincom`, `nlcom`, `test`, `testnl`, `estat vce`/`summarize` |
| 020 | `lassoinfo` | <https://www.stata.com/manuals/lassolassoinfo.pdf> | `test-020-lassoinfo.R` | Examples 1–4 for `lasso`, `dsregress`, `poivregress`, `xporegress`, `, each`, `r(table)` |
| 021 | `lassoknots` | <https://www.stata.com/manuals/lassolassoknots.pdf> | `test-021-lassoknots.R` | Examples 1–3 linear, logit, `dsregress`, `alllambdas`, `steps`, `display(...)`, `for()`, `r(table)` |
| 022 | `lasso options` | <https://www.stata.com/manuals/lassolassooptions.pdf> | `test-022-lassooptions.R` | `lasso(varlist, ...)` & `sqrtlasso(varlist, ...)` overrides, `*`/`all`, `grid()`, `stop()`, `tolerance()`, `dtolerance()` |
| 023 | `lassoselect` | <https://www.stata.com/manuals/lassolassoselect.pdf> | `test-023-lassoselect.R` | Examples 1–2 on `fakesurvey_vl` (`lasso` and `dsregress, reestimate`), `id =`, `lambda =`, `alpha =`, `r(varlist)` |
| 024 | `poivregress` | <https://www.stata.com/manuals/lassopoivregress.pdf> | `test-024-poivregress.R` | Exogenous + endogenous + high-dim instruments, `selection()`, `sqrtlasso`, `vce()`, `reestimate`, `e()`, R GMM oracle |
| 025 | `pologit` | <https://www.stata.com/manuals/lassopologit.pdf> | `test-025-pologit.R` | `or` vs `coef`, `offset()`, `vce(robust|cluster)`, `reestimate`, `e()`, R GMM oracle |
| 026 | `popoisson` | <https://www.stata.com/manuals/lassopopoisson.pdf> | `test-026-popoisson.R` | `irr` vs `coef`, `offset()`, `exposure()`, `vce(robust|cluster)`, `reestimate`, `e()`, R GMM oracle |
| 027 | `poregress` | <https://www.stata.com/manuals/lassoporegress.pdf> | `test-027-poregress.R` | POLR & `semi` SPOLR, `vce(robust|cluster)`, `sqrtlasso`, `reestimate`, `e()`, R GMM oracle |
| 028 | `sqrtlasso` | <https://www.stata.com/manuals/lassosqrtlasso.pdf> | `test-028-sqrtlasso.R` | Example 1 on `fakesurvey_vl` CV vs `lasso`, `selection(plugin)` homo/het, `selection(bic)`, `e()`, R oracle |
| 029 | `xpoivregress` | <https://www.stata.com/manuals/lassoxpoivregress.pdf> | `test-029-xpoivregress.R` | `xfolds()`, `resample()`, `technique(dml2|dml1)`, `vce()`, `e()` |
| 030 | `xpologit` | <https://www.stata.com/manuals/lassoxpologit.pdf> | `test-030-xpologit.R` | `or`/`coef`, `xfolds()`, `resample()`, `technique(dml2|dml1)`, `e()` |
| 031 | `xpopoisson` | <https://www.stata.com/manuals/lassoxpopoisson.pdf> | `test-031-xpopoisson.R` | `irr`/`coef`, `xfolds()`, `resample()`, `technique(dml2|dml1)`, `e()` |
| 032 | `xporegress` | <https://www.stata.com/manuals/lassoxporegress.pdf> | `test-032-xporegress.R` | `semi`, `xfolds()`, `resample()`, `technique(dml2|dml1)`, `vce()`, `e()` |
