# Stata Finite Mixture Models Reference Manual (`[FMM]`) example tests

These tests walk the table of contents of the
[Stata 19 Finite Mixture Models Reference Manual](https://www.stata.com/bookstore/finite-mixture-models-reference-manual/)
entry by entry. Each entry gets one dedicated test file faithfully encoding the
worked examples and quick starts printed in the Stata 19 manual (the exact
manual entry URL is cited in each file), supplemented where no worked numeric
output is printed in the PDF by R oracles verified to agree with Stata 19 on
the worked manual examples.

These tests describe the Stata 19 manual specification, not Dodo's current
behavior. A failing test marks a real gap or discrepancy and must not be
weakened to pass. Datasets are downloaded on demand from the official Stata
Press Stata 19 documentation datasets into the gitignored `data/` directory.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-fmm/runner.R'
```

## Non-command / index entries

| TOC entry | Manual entry | Notes |
| --- | --- | --- |
| `fmm estimation` | <https://www.stata.com/manuals/fmmfmmestimation.pdf> | Index table of supported estimation commands |
| `Glossary` | <https://www.stata.com/manuals/fmmglossary.pdf> | Terminology glossary |

## Index

| # | TOC entry | Manual entry | Test file | Notes |
| --- | --- | --- | --- | --- |
| 001 | `fmm intro` | <https://www.stata.com/manuals/fmmfmmintro.pdf> | `test-001-fmmintro.R` | `stamp.dta` normal & lognormal 3-class mixtures |
| 002 | `fmm` | <https://www.stata.com/manuals/fmmfmm.pdf> | `test-002-fmm.R` | Quick starts, options, `startvalues()`, `vce()`, `constraints()`, `svy:`, stored `e()` |
| 003 | `fmm: betareg` | <https://www.stata.com/manuals/fmmfmmbetareg.pdf> | `test-003-fmmbetareg.R` | 2-class beta mixtures (`logit`, `probit`, `cloglog`), R MLE oracle |
| 004 | `fmm: cloglog` | <https://www.stata.com/manuals/fmmfmmcloglog.pdf> | `test-004-fmmcloglog.R` | 2-class cloglog mixtures (`offset()`, `noconstant`, `lcprob()`), R MLE oracle |
| 005 | `fmm: glm` | <https://www.stata.com/manuals/fmmfmmglm.pdf> | `test-005-fmmglm.R` | All 11 families & valid links, R MLE oracle |
| 006 | `fmm: intreg` | <https://www.stata.com/manuals/fmmfmmintreg.pdf> | `test-006-fmmintreg.R` | 2-class interval regression (point, interval, left/right censored, missing), R MLE oracle |
| 007 | `fmm: ivregress` | <https://www.stata.com/manuals/fmmfmmivregress.pdf> | `test-007-fmmivregress.R` | 1- & 2-class IV regression with MVN correlated errors, R MLE oracle |
| 008 | `fmm: logit` | <https://www.stata.com/manuals/fmmfmmlogit.pdf> | `test-008-fmmlogit.R` | 2-class logit mixtures (`offset()`, `lcprob()`, `estat eform`), R MLE oracle |
| 009 | `fmm: mlogit` | <https://www.stata.com/manuals/fmmfmmmlogit.pdf> | `test-009-fmmmlogit.R` | 2-class multinomial logit mixtures (`baseoutcome()`, `estat eform`, `estat lcmean`), R MLE oracle |
| 010 | `fmm: nbreg` | <https://www.stata.com/manuals/fmmfmmnbreg.pdf> | `test-010-fmmnbreg.R` | 2-class NB mixtures (`dispersion(mean|constant)`, `exposure()`, `offset()`), R MLE oracle |
| 011 | `fmm: ologit` | <https://www.stata.com/manuals/fmmfmmologit.pdf> | `test-011-fmmologit.R` | 2-class ordered logit mixtures (`lcinvariant(cons)`, `estat eform`, `estat lcmean`), R MLE oracle |
| 012 | `fmm: oprobit` | <https://www.stata.com/manuals/fmmfmmoprobit.pdf> | `test-012-fmmoprobit.R` | 2-class ordered probit mixtures (`offset()`, `estat lcmean`, `predict`), R MLE oracle |
| 013 | `fmm: pointmass` | <https://www.stata.com/manuals/fmmfmmpointmass.pdf> | `test-013-fmmpointmass.R` | ZIP via `pscl::zeroinfl` (`fish2.dta`), `value(1)` inflation with `ologit`, errors |
| 014 | `fmm: poisson` | <https://www.stata.com/manuals/fmmfmmpoisson.pdf> | `test-014-fmmpoisson.R` | 2-class Poisson mixtures (`exposure()`, `offset()`, `lcinvariant(coef)`), R MLE oracle |
| 015 | `fmm: probit` | <https://www.stata.com/manuals/fmmfmmprobit.pdf> | `test-015-fmmprobit.R` | 2-class probit mixtures (`offset()`, `noconstant`, `lcinvariant()`), R MLE oracle |
| 016 | `fmm: regress` | <https://www.stata.com/manuals/fmmfmmregress.pdf> | `test-016-fmmregress.R` | Quick starts incl. 7-class `lcinvariant(errvar)`, `vce(robust)`, R MLE oracle |
| 017 | `fmm: streg` | <https://www.stata.com/manuals/fmmfmmstreg.pdf> | `test-017-fmmstreg.R` | All 5 survival distributions (PH & AFT), 2-param gamma, errors, R MLE oracle |
| 018 | `fmm: tobit` | <https://www.stata.com/manuals/fmmfmmtobit.pdf> | `test-018-fmmtobit.R` | 2-class Tobit mixtures (scalar & var `ll()`/`ul()`, `offset()`), R MLE oracle |
| 019 | `fmm: tpoisson` | <https://www.stata.com/manuals/fmmfmmtpoisson.pdf> | `test-019-fmmtpoisson.R` | 2-class truncated Poisson (`ll(0)`, custom `ll()`, `exposure()`, `offset()`), R MLE oracle |
| 020 | `fmm: truncreg` | <https://www.stata.com/manuals/fmmfmmtruncreg.pdf> | `test-020-fmmtruncreg.R` | 2-class truncated regression (`ll()`, `ul()`, `offset()`), R MLE oracle |
| 021 | `fmm postestimation` | <https://www.stata.com/manuals/fmmfmmpostestimation.pdf> | `test-021-fmmpostestimation.R` | `predict`, `margins`, `marginsplot`, `lincom`, `nlcom`, `test`, `testnl`, `contrast`, `estat ic`/`vce`/`summarize`, `lrtest` |
| 022 | `estat eform` | <https://www.stata.com/manuals/fmmestateform.pdf> | `test-022-estateform.R` | Exponentiated tables & labels for `logit`, `ologit`, `mlogit`, `poisson`, `nbreg`, `glm`, `streg` |
| 023 | `estat lcmean` | <https://www.stata.com/manuals/fmmestatlcmean.pdf> | `test-023-estatlcmean.R` | `nose`, `post`, `r()`/`e()`, multi-outcome tables, `marginsplot`, `collect:` |
| 024 | `estat lcprob` | <https://www.stata.com/manuals/fmmestatlcprob.pdf> | `test-024-estatlcprob.R` | `classpr`, `classposteriorpr`, `nose`, `post`, logit CIs, `marginsplot`, `collect:` |
| 025 | `lcstats` | <https://www.stata.com/manuals/fmmlcstats.pdf> | `test-025-lcstats.R` | All options, `results()`, `split`, `pformat()`, `nformat()`, `r(S)`, `LCStats` collection |
| 026 | `Example 1a` | <https://www.stata.com/manuals/fmmexample1a.pdf> | `test-026-example1a.R` | `mus03sub.dta` 3-class linear mixture, `estat lcprob`/`lcmean`, `lcstats` |
| 027 | `Example 1b` | <https://www.stata.com/manuals/fmmexample1b.pdf> | `test-027-example1b.R` | `mus03sub.dta` `lcprob(totchr)`, `lcstats fmm3 fmm3f, aic bic` |
| 028 | `Example 1c` | <https://www.stata.com/manuals/fmmexample1c.pdf> | `test-028-example1c.R` | `mus03sub.dta` `fmm, coeflegend`, `test`, `contrast sex#a.Class, equation(lmedexp)` |
| 029 | `Example 1d` | <https://www.stata.com/manuals/fmmexample1d.pdf> | `test-029-example1d.R` | `mus03sub.dta` hybrid syntax, `lcstats fmm3f fmm3ff, aic bic` |
| 030 | `Example 2` | <https://www.stata.com/manuals/fmmexample2.pdf> | `test-030-example2.R` | `gsem_mixture.dta` 2-class Poisson, `startvalues(randomid, draws(5) seed(15))`, `twoway histogram` |
| 031 | `Example 3` | <https://www.stata.com/manuals/fmmexample3.pdf> | `test-031-example3.R` | `fish2.dta` zero-inflated Poisson (`lcbase(2)`, `lcprob(child camper)`), `lrtest`, `pscl::zeroinfl` cross-check |
| 032 | `Example 4` | <https://www.stata.com/manuals/fmmexample4.pdf> | `test-032-example4.R` | `lenses.dta` Weibull mixture cure model, posterior probs, `tabulate prfail fail` |
