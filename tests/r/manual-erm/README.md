# Stata Extended Regression Models Reference Manual example tests

These tests walk the table of contents of the
[Stata 19 Extended Regression Models Reference Manual](https://www.stata.com/bookstore/extended-regression-models-reference-manual/)
command by command. Each command, postestimation, predict, options,
triangularization, and worked-intro entry gets one dedicated test file that runs
Dodo on the manual's worked examples and asserts the printed output, stored
`e()`/`r()` results, and exported SVG plots against the manual.

These tests describe the manual specification, not Dodo's current behavior. A
failing test marks a real gap or discrepancy and must not be weakened to pass.
Datasets are downloaded on demand from the official Stata Press Stata 19
documentation datasets into the gitignored `data/` directory.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-erm/runner.R'
```

## Non-command entries

| TOC topic | Manual entry | Notes |
| --- | --- | --- |
| Intro | <https://www.stata.com/manuals/ermintro.pdf> | Overview chapter |
| Intro 1 | <https://www.stata.com/manuals/ermintro1.pdf> | Introduction to ERM commands |
| Intro 2 | <https://www.stata.com/manuals/ermintro2.pdf> | Kinds of dependent variables |
| Intro 3 | <https://www.stata.com/manuals/ermintro3.pdf> | Endogenous covariates features |
| Intro 4 | <https://www.stata.com/manuals/ermintro4.pdf> | Endogenous sample-selection features |
| Intro 5 | <https://www.stata.com/manuals/ermintro5.pdf> | Treatment assignment features |
| Intro 6 | <https://www.stata.com/manuals/ermintro6.pdf> | Panel data and grouped data features |
| Intro 8 | <https://www.stata.com/manuals/ermintro8.pdf> | Multiple equations / syntax overview |
| Glossary | <https://www.stata.com/manuals/ermglossary.pdf> | Glossary |

## Index

| # | TOC topic | Manual entry | Worked examples | Test file | Status |
| --- | --- | --- | --- | --- | --- |
| 001 | Intro 7 | <https://www.stata.com/manuals/ermintro7.pdf> | `ermexample` | `test-001-intro7.R` | Passing |
| 002 | Intro 9 | <https://www.stata.com/manuals/ermintro9.pdf> | `wellness` | `test-002-intro9.R` | Passing |
| 003 | eintreg | <https://www.stata.com/manuals/ermeintreg.pdf> | Ex 1b, 1c + `xteintreg` | `test-003-eintreg.R` | Passing |
| 004 | eintreg postestimation | <https://www.stata.com/manuals/ermeintregpostestimation.pdf> | `margins`, `estat`, `test`, `lincom` | `test-004-eintregpostestimation.R` | Passing |
| 005 | eintreg predict | <https://www.stata.com/manuals/ermeintregpredict.pdf> | `mean`, `xb`, `ystar()`, `e()`, `pr()`, `expmean`, `target()`, `fixedasf` | `test-005-eintregpredict.R` | Passing |
| 006 | eoprobit | <https://www.stata.com/manuals/ermeoprobit.pdf> | Ex 6a, 6b, 9 (`xteoprobit`) | `test-006-eoprobit.R` | Passing |
| 007 | eoprobit postestimation | <https://www.stata.com/manuals/ermeoprobitpostestimation.pdf> | Ex 6a, 6b, 9 `estat teffects`, `margins`, `test`, `estat` | `test-007-eoprobitpostestimation.R` | Passing |
| 008 | eoprobit predict | <https://www.stata.com/manuals/ermeoprobitpredict.pdf> | `pr`, `outlevel()`, `xb`, `mean`, `pomean`, `te`, `tet`, `equation()` | `test-008-eoprobitpredict.R` | Passing |
| 009 | eprobit | <https://www.stata.com/manuals/ermeprobit.pdf> | Ex 3a, 3b, 4a, 4b, 5 + `xteprobit` | `test-009-eprobit.R` | Passing |
| 010 | eprobit postestimation | <https://www.stata.com/manuals/ermeprobitpostestimation.pdf> | Ex 3a, 3b, 4b, 5 `margins`, `marginsplot`, `estat teffects`, `test` | `test-010-eprobitpostestimation.R` | Passing |
| 011 | eprobit predict | <https://www.stata.com/manuals/ermeprobitpredict.pdf> | `pr`, `xb`, `pomean`, `te`, `tet`, `target()`, `fixedasf`, `equation()` | `test-011-eprobitpredict.R` | Passing |
| 012 | eregress | <https://www.stata.com/manuals/ermeregress.pdf> | Ex 1a, 2a, 2b, 2c, 7, 8a, 8b | `test-012-eregress.R` | Passing |
| 013 | eregress postestimation | <https://www.stata.com/manuals/ermeregresspostestimation.pdf> | Ex 1a, 2b, 2c, 7 `margins`, `marginsplot`, `estat teffects` | `test-013-eregresspostestimation.R` | Passing |
| 014 | eregress predict | <https://www.stata.com/manuals/ermeregresspredict.pdf> | `mean`, `xb`, `expmean`, `asf`/`fixedasf`/`noasf`, `target()` | `test-014-eregresspredict.R` | Passing |
| 015 | ERM options | <https://www.stata.com/manuals/ermermoptions.pdf> | Suboptions, `tobitselect()`, `constraints()`, `vce()`, quadrature, `coeflegend` | `test-015-ermoptions.R` | Passing |
| 016 | estat teffects | <https://www.stata.com/manuals/ermestatteffects.pdf> | ATE, ATET, POMean, `subpop()`, `tlevel()`, `outlevel()`, `r()` contract | `test-016-estatteffects.R` | Passing |
| 017 | predict advanced | <https://www.stata.com/manuals/ermpredictadvanced.pdf> | `equation()`, `fix()`, `base()`, `scores`, validation | `test-017-predictadvanced.R` | Passing |
| 018 | predict treatment | <https://www.stata.com/manuals/ermpredicttreatment.pdf> | `pomean`, `te`, `tet`, `tlevel()`, `outlevel()`, multi-newvar | `test-018-predicttreatment.R` | Passing |
| 019 | Triangularize | <https://www.stata.com/manuals/ermtriangularize.pdf> | Recursive ordering & `r(459)` cycle rejection | `test-019-triangularize.R` | Passing |
| 020 | R oracle cross-checks | Cross-family verification | `lm`/`glm`/`sandwich`/`mvtnorm`/`sampleSelection` & bivariate-normal MLEs | `test-020-r-oracles.R` | Passing |
| 021 | Audit regressions | Specification & bug regressions | `fix()`/`base()`, `dydx()`, constraints, `.ster`, weights, `nocutsinteract`, `tobitselect()`, `margins` combos | `test-021-audit-regressions.R` | Passing |
| 022 | Audit round-2 regressions | `.ster` probit/oprobit, rebinding, `dydx()`, `fweight` IF VCE, `_rmcoll`, `cut2+` | `eprobit`/`eoprobit` `.ster`, stale snapshot guard, rebinding, `dydx(*)` excluded instruments/contrasts, `fweight` VCE, `nomain`, scores, `_rmcoll` `(omitted)`, `cut2+` constraints, `noesample vce(unconditional)` `r(198)` | `test-022-audit-round2.R` | Passing |
