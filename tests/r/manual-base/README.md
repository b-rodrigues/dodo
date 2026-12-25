# Stata Base Reference Manual example tests

These tests walk the table of contents of the
[Stata 19 Base Reference Manual](https://www.stata.com/bookstore/base-reference-manual/#contents)
topic by topic. Each topic gets one dedicated test file containing:

1. a test that runs Dodo on the manual's worked example and checks the printed
   output and stored results against the manual (the exact manual entry URL is
   cited in each file);
2. an independent R oracle test that recomputes or validates the manual's
   reported results where the example is executable.

These tests describe the manual specification, not Dodo's current behavior. A
failing test marks a real gap or discrepancy and must not be weakened to pass.
Datasets are either already in the repository (`auto.dta`), downloaded on demand
from the official Stata Press Stata 19 documentation datasets into the
gitignored `data/` directory (see `data/README.md`), or reconstructed in R from
values printed in the manual;
entries that require network access, platform-specific state, or no worked
example are recorded as skipped with a reason.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-base/runner.R'
```

The suite is also a blocking CI job (`.github/workflows/ci.yml`).

## Index

| # | TOC topic | Manual entry | Test file | Status / notes |
| --- | --- | --- | --- | --- |
| 1 | Intro | <https://www.stata.com/manuals/rintro.pdf> | `test-001-rintro.R` | Skipped: explanatory chapter, no runnable example |
| 2 | about | <https://www.stata.com/manuals/rabout.pdf> | `test-002-rabout.R` | Runs `about`, checks documented informational fields |
| 3 | ado update | <https://www.stata.com/manuals/radoupdate.pdf> | `test-003-radoupdate.R` | Skipped: network-dependent package update check |
| 4 | ameans | <https://www.stata.com/manuals/rameans.pdf> | `test-004-rameans.R` | Example 1 (`ameans x`, `add(5)`), dataset reconstructed in R |
| 5 | anova | <https://www.stata.com/manuals/ranova.pdf> | `test-005-ranova.R` | Example 1 one-way ANOVA, apple data reconstructed in R |
| 6 | anova postestimation | <https://www.stata.com/manuals/ranovapostestimation.pdf> | `test-006-ranovapostestimation.R` | Examples 6–7 on reconstructed systolic data |
| 7 | areg | <https://www.stata.com/manuals/rareg.pdf> | `test-007-rareg.R` | Example 1 using in-repo `auto.dta` |
| 8 | areg postestimation | <https://www.stata.com/manuals/raregpostestimation.pdf> | `test-008-raregpostestimation.R` | Example 1 using in-repo `auto.dta` |
| 9 | bayesboot | <https://www.stata.com/manuals/rbayesboot.pdf> | `test-009-rbayesboot.R` | Example 1 using in-repo `auto.dta` |
| 10 | betareg | <https://www.stata.com/manuals/rbetareg.pdf> | `test-010-rbetareg.R` | Examples 1–3 using mirrored `sprogram.dta` |
| 11 | betareg postestimation | <https://www.stata.com/manuals/rbetaregpostestimation.pdf> | `test-011-rbetaregpostestimation.R` | Example 1 using mirrored `sprogram.dta` |
| 12 | BIC note | <https://www.stata.com/manuals/rbicnote.pdf> | `test-012-rbicnote.R` | Skipped: TOC PDF link returns HTTP 404; conceptual note |
| 13 | binreg | <https://www.stata.com/manuals/rbinreg.pdf> | `test-013-rbinreg.R` | Example 1 rr/coefficients/rd/hr, 18-group dataset reconstructed in R |
| 14 | binreg postestimation | <https://www.stata.com/manuals/rbinregpostestimation.pdf> | `test-014-rbinregpostestimation.R` | Skipped: syntax-only entry, no worked example |
| 15 | biprobit | <https://www.stata.com/manuals/rbiprobit.pdf> | `test-015-rbiprobit.R` | Example 1 using mirrored `school.dta` |
| 16 | biprobit postestimation | <https://www.stata.com/manuals/rbiprobitpostestimation.pdf> | `test-016-rbiprobitpostestimation.R` | Skipped: syntax-only entry, no worked example |
| 17 | bitest | <https://www.stata.com/manuals/rbitest.pdf> | `test-017-rbitest.R` | Examples 1–2 (`bitest`, `bitesti`), `quick` data reconstructed in R |
| 18 | bootstrap | <https://www.stata.com/manuals/rbootstrap.pdf> | `test-018-rbootstrap.R` | Example 1 using in-repo `auto.dta` |
| 19 | bootstrap postestimation | <https://www.stata.com/manuals/rbootstrappostestimation.pdf> | `test-019-rbootstrappostestimation.R` | Example 1 using in-repo `auto.dta` |
| 20 | boxcox | <https://www.stata.com/manuals/rboxcox.pdf> | `test-020-rboxcox.R` | Examples 1–3 using mirrored `nhanes2.dta` |
| 21 | boxcox postestimation | <https://www.stata.com/manuals/rboxcoxpostestimation.pdf> | `test-021-rboxcoxpostestimation.R` | Examples 1–2 using mirrored `nhanes2.dta` |
| 22 | brier | <https://www.stata.com/manuals/rbrier.pdf> | `test-022-rbrier.R` | Example 1 using mirrored `bball.dta` |
| 23 | bsample | <https://www.stata.com/manuals/rbsample.pdf> | `test-023-rbsample.R` | Examples 1–6 using mirrored `bsample1.dta` |
| 24 | bstat | <https://www.stata.com/manuals/rbstat.pdf> | `test-024-rbstat.R` | Residual-resampling example using in-repo `auto.dta` |
| 25 | centile | <https://www.stata.com/manuals/rcentile.pdf> | `test-025-rcentile.R` | Example 1 default/cci/normal/meansd using in-repo `auto.dta` |
| 26 | cfprobit | <https://www.stata.com/manuals/rcfprobit.pdf> | `test-026-rcfprobit.R` | Examples 1–2 using mirrored `class10.dta` |
| 27 | cfprobit postestimation | <https://www.stata.com/manuals/rcfprobitpostestimation.pdf> | `test-027-rcfprobitpostestimation.R` | Skipped: no standalone worked example |
| 28 | cfregress | <https://www.stata.com/manuals/rcfregress.pdf> | `test-028-rcfregress.R` | Examples 1–3 using mirrored `hsng.dta`/`drugexp.dta` |
| 29 | cfregress postestimation | <https://www.stata.com/manuals/rcfregresspostestimation.pdf> | `test-029-rcfregresspostestimation.R` | Skipped: no standalone worked example |
| 30 | churdle | <https://www.stata.com/manuals/rchurdle.pdf> | `test-030-rchurdle.R` | Examples 1–3 using mirrored `fitness.dta` |
| 31 | churdle postestimation | <https://www.stata.com/manuals/rchurdlepostestimation.pdf> | `test-031-rchurdlepostestimation.R` | Examples 1–2 using mirrored `fitness.dta` |
| 32 | ci | <https://www.stata.com/manuals/rci.pdf> | `test-032-rci.R` | Examples 1–16 using in-repo `auto.dta` and mirrored datasets |
| 33 | clogit | <https://www.stata.com/manuals/rclogit.pdf> | `test-033-rclogit.R` | Examples 1–4 using mirrored `clogitid`, `lowbirth2`, `union` |
| 34 | clogit postestimation | <https://www.stata.com/manuals/rclogitpostestimation.pdf> | `test-034-rclogitpostestimation.R` | Example 1 using mirrored `clogitid.dta` |
| 35 | cloglog | <https://www.stata.com/manuals/rcloglog.pdf> | `test-035-rcloglog.R` | Examples 1–2 using in-repo `auto.dta` and mirrored `union.dta` |
| 36 | cloglog postestimation | <https://www.stata.com/manuals/rcloglogpostestimation.pdf> | `test-036-rcloglogpostestimation.R` | Example 1 using in-repo `auto.dta` |
| 37 | cls | <https://www.stata.com/manuals/rcls.pdf> | `test-037-rcls.R` | Skipped: interactive Results-window clear only, no batch example |
| 38 | cnsreg | <https://www.stata.com/manuals/rcnsreg.pdf> | `test-038-rcnsreg.R` | Examples 1–2 using in-repo `auto.dta` |
| 39 | cnsreg postestimation | <https://www.stata.com/manuals/rcnsregpostestimation.pdf> | `test-039-rcnsregpostestimation.R` | Skipped: syntax-only entry, no worked example |
| 40 | constraint | <https://www.stata.com/manuals/rconstraint.pdf> | `test-040-rconstraint.R` | Example 1 using mirrored `sysdsn1.dta` |
| 41 | contrast | <https://www.stata.com/manuals/rcontrast.pdf> | `test-041-rcontrast.R` | Representative one-way and two-way examples using mirrored `cholesterol.dta`/`bpchange.dta` |
| 42 | contrast postestimation | <https://www.stata.com/manuals/rcontrastpostestimation.pdf> | `test-042-rcontrastpostestimation.R` | Example 1 using mirrored `cholesterol.dta` |
| 43 | copyright | <https://www.stata.com/manuals/rcopyright.pdf> | `test-043-copyright.R` | Skipped: copyright notice only, no runnable example |
| 44 | Copyright Apache | <https://www.stata.com/manuals/rcopyrightapache.pdf> | `test-044-copyrightapache.R` | Skipped: copyright notice only, no runnable example |
| 45 | Copyright autolink | <https://www.stata.com/manuals/rcopyrightautolink.pdf> | `test-045-copyrightautolink.R` | Skipped: copyright notice only, no runnable example |
| 46 | Copyright Boost | <https://www.stata.com/manuals/rcopyrightboost.pdf> | `test-046-copyrightboost.R` | Skipped: copyright notice only, no runnable example |
| 47 | Copyright cereal | <https://www.stata.com/manuals/rcopyrightcereal.pdf> | `test-047-copyrightcereal.R` | Skipped: copyright notice only, no runnable example |
| 48 | Copyright flexmark | <https://www.stata.com/manuals/rcopyrightflexmark.pdf> | `test-048-copyrightflexmark.R` | Skipped: copyright notice only, no runnable example |
| 49 | Copyright Hamcrest | <https://www.stata.com/manuals/rcopyrighthamcrest.pdf> | `test-049-copyrighthamcrest.R` | Skipped: copyright notice only, no runnable example |
| 50 | Copyright H2O | <https://www.stata.com/manuals/rcopyrighth2o.pdf> | `test-050-copyrighth2o.R` | Skipped: copyright notice only, no runnable example |
| 51 | Copyright ICD-10 | <https://www.stata.com/manuals/rcopyrighticd10.pdf> | `test-051-copyrighticd10.R` | Skipped: copyright notice only, no runnable example |
| 52 | Copyright ICU | <https://www.stata.com/manuals/rcopyrighticu.pdf> | `test-052-copyrighticu.R` | Skipped: copyright notice only, no runnable example |
| 53 | Copyright JAXB | <https://www.stata.com/manuals/rcopyrightjaxb.pdf> | `test-053-copyrightjaxb.R` | Skipped: copyright notice only, no runnable example |
| 54 | Copyright JGoodies Common | <https://www.stata.com/manuals/rcopyrightjgoodiescommon.pdf> | `test-054-copyrightjgoodiescommon.R` | Skipped: copyright notice only, no runnable example |
| 55 | Copyright JGoodies Forms | <https://www.stata.com/manuals/rcopyrightjgoodiesforms.pdf> | `test-055-copyrightjgoodiesforms.R` | Skipped: copyright notice only, no runnable example |
| 56 | Copyright JSON | <https://www.stata.com/manuals/rcopyrightjson.pdf> | `test-056-copyrightjson.R` | Skipped: copyright notice only, no runnable example |
| 57 | Copyright jsoup | <https://www.stata.com/manuals/rcopyrightjsoup.pdf> | `test-057-copyrightjsoup.R` | Skipped: copyright notice only, no runnable example |
| 58 | Copyright LAPACK | <https://www.stata.com/manuals/rcopyrightlapack.pdf> | `test-058-copyrightlapack.R` | Skipped: copyright notice only, no runnable example |
| 59 | Copyright libHaru | <https://www.stata.com/manuals/rcopyrightlibharu.pdf> | `test-059-copyrightlibharu.R` | Skipped: copyright notice only, no runnable example |
| 60 | Copyright libpng | <https://www.stata.com/manuals/rcopyrightlibpng.pdf> | `test-060-copyrightlibpng.R` | Skipped: copyright notice only, no runnable example |
| 61 | Copyright Mersenne Twister | <https://www.stata.com/manuals/rcopyrightmersennetwister.pdf> | `test-061-copyrightmersennetwister.R` | Skipped: copyright notice only, no runnable example |
| 62 | Copyright MiG Layout | <https://www.stata.com/manuals/rcopyrightmiglayout.pdf> | `test-062-copyrightmiglayout.R` | Skipped: copyright notice only, no runnable example |
| 63 | Copyright OpenBLAS | <https://www.stata.com/manuals/rcopyrightopenblas.pdf> | `test-063-copyrightopenblas.R` | Skipped: copyright notice only, no runnable example |
| 64 | Copyright Parsington | <https://www.stata.com/manuals/rcopyrightparsington.pdf> | `test-064-copyrightparsington.R` | Skipped: copyright notice only, no runnable example |
| 65 | Copyright PolyHook | <https://www.stata.com/manuals/rcopyrightpolyhook.pdf> | `test-065-copyrightpolyhook.R` | Skipped: copyright notice only, no runnable example |
| 66 | Copyright ReadStat | <https://www.stata.com/manuals/rcopyrightreadstat.pdf> | `test-066-copyrightreadstat.R` | Skipped: copyright notice only, no runnable example |
| 67 | Copyright Scintilla | <https://www.stata.com/manuals/rcopyrightscintilla.pdf> | `test-067-copyrightscintilla.R` | Skipped: copyright notice only, no runnable example |
| 68 | Copyright slf4j | <https://www.stata.com/manuals/rcopyrightslf4j.pdf> | `test-068-copyrightslf4j.R` | Skipped: copyright notice only, no runnable example |
| 69 | Copyright ttf2pt1 | <https://www.stata.com/manuals/rcopyrightttf2pt1.pdf> | `test-069-copyrightttf2pt1.R` | Skipped: copyright notice only, no runnable example |
| 70 | Copyright Win32 Dark Mode | <https://www.stata.com/manuals/rcopyrightwin32darkmode.pdf> | `test-070-copyrightwin32darkmode.R` | Skipped: copyright notice only, no runnable example |
| 71 | Copyright zlib | <https://www.stata.com/manuals/rcopyrightzlib.pdf> | `test-071-copyrightzlib.R` | Skipped: copyright notice only, no runnable example |
| 72 | correlate | <https://www.stata.com/manuals/rcorrelate.pdf> | `test-072-rcorrelate.R` | Examples 1–4 using mirrored `census13.dta` and `auto1.dta` |
| 73 | cpoisson | <https://www.stata.com/manuals/rcpoisson.pdf> | `test-073-rcpoisson.R` | Example 1 using mirrored `trips.dta` |
| 74 | cpoisson postestimation | <https://www.stata.com/manuals/rcpoissonpostestimation.pdf> | `test-074-rcpoissonpostestimation.R` | Example 1 using mirrored `trips.dta` |
| 75 | cumul | <https://www.stata.com/manuals/rcumul.pdf> | `test-075-rcumul.R` | Examples 1–2 using mirrored `hsng.dta`/`citytemp.dta`; `freq`, `equal`, and weighted variants |
| 76 | cusum | <https://www.stata.com/manuals/rcusum.pdf> | `test-076-rcusum.R` | Example 1 using in-repo `auto.dta` |
| 77 | db | <https://www.stata.com/manuals/rdb.pdf> | `test-077-rdb.R` | Skipped: launches an interactive dialog only |
| 78 | demandsys | <https://www.stata.com/manuals/rdemandsys.pdf> | `test-078-rdemandsys.R` | Example 1 Cobb–Douglas fit and expenditure elasticities using mirrored `food_consumption.dta` |
| 79 | demandsys postestimation | <https://www.stata.com/manuals/rdemandsyspostestimation.pdf> | `test-079-rdemandsyspostestimation.R` | Example 1 average expenditure elasticities using mirrored `food_consumption.dta` |
| 80 | Diagnostic plots | <https://www.stata.com/manuals/rdiagnosticplots.pdf> | `test-080-rdiagnosticplots.R` | Skipped: graph-only commands with no stored results |
| 81 | display | <https://www.stata.com/manuals/rdisplay.pdf> | `test-081-rdisplay.R` | Example 1 hand-calculator expressions with reconstructed `myvar` |
| 82 | do | <https://www.stata.com/manuals/rdo.pdf> | `test-082-rdo.R` | Skipped: syntax-only entry, no standalone worked example |
| 83 | doedit | <https://www.stata.com/manuals/rdoedit.pdf> | `test-083-rdoedit.R` | Skipped: opens the interactive Do-file Editor only |
| 84 | dotplot | <https://www.stata.com/manuals/rdotplot.pdf> | `test-084-rdotplot.R` | Examples 1–6 using in-repo `auto.dta` and mirrored `dotgr.dta`/`dotdose.dta`; checks stored `r(nx)`/`r(ny)` |
| 85 | dstdize | <https://www.stata.com/manuals/rdstdize.pdf> | `test-085-rdstdize.R` | Example 1 direct standardization using mirrored `mortality.dta`/`1962.dta` |
| 86 | dtable | <https://www.stata.com/manuals/rdtable.pdf> | `test-086-rdtable.R` | Basic summary-table example using mirrored `nhanes2l.dta` |
| 87 | dydx | <https://www.stata.com/manuals/rdydx.pdf> | `test-087-rdydx.R` | Example 1 numeric derivative and integral (`dydx`/`integ`) on generated data |
| 88 | eform option | <https://www.stata.com/manuals/reform_option.pdf> | `test-088-reformoption.R` | Example 1 `svy, or: logit` odds ratios using on-demand `nhanes2d.dta`; R oracle recomputes the survey logit point estimates and linearized SEs |
| 89 | eivreg | <https://www.stata.com/manuals/reivreg.pdf> | `test-089-reivreg.R` | Examples 1–2 and reliability-too-small error using in-repo `auto.dta` |
| 90 | eivreg postestimation | <https://www.stata.com/manuals/reivregpostestimation.pdf> | `test-090-reivregpostestimation.R` | Example 1 out-of-sample `predict` using in-repo `auto.dta` |
| 91 | Epitab | <https://www.stata.com/manuals/repitab.pdf> | `test-091-repitab.R` | Representative immediate and data-driven examples for `iri`/`ir`, `csi`/`cs`, and `cci`/`cc` using on-demand datasets |
| 92 | Error messages | <https://www.stata.com/manuals/rerrormessages.pdf> | `test-092-rerrormessages.R` | Error messages and return codes for unknown command (`r(199)`), missing variable (`r(111)`), and missing estimates (`r(301)`) |
| 93 | esize | <https://www.stata.com/manuals/resize.pdf> | `test-093-resize.R` | Examples 1–6 effect sizes using on-demand `depression.dta`/`fuel.dta`; R oracle recomputes effect sizes, noncentral-t intervals, and F-test formulas |
| 94 | estat | <https://www.stata.com/manuals/restat.pdf> | `test-094-restat.R` | Skipped: index entry for postestimation subcommands, no standalone worked example |
| 95 | estat classification | <https://www.stata.com/manuals/restatclassification.pdf> | `test-095-restatclassification.R` | Example 1 classification table after logistic using on-demand `lbw.dta`; R oracle refits the logit and classification rates |
| 96 | estat gof | <https://www.stata.com/manuals/restatgof.pdf> | `test-096-restatgof.R` | Examples 1–2 Pearson and Hosmer–Lemeshow tests using on-demand `lbw.dta`; R oracle recomputes covariate-pattern and quantile-group statistics |
| 97 | estat ic | <https://www.stata.com/manuals/restatic.pdf> | `test-097-restatic.R` | Examples 1–2 `mlogit` AIC/BIC/AICc/CAIC using on-demand `sysdsn1.dta`; R oracle refits with `nnet::multinom` and recomputes the criteria |
| 98 | estat summarize | <https://www.stata.com/manuals/restatsummarize.pdf> | `test-098-restatsummarize.R` | Examples 1–2 estimation-sample summaries for `mlogit` and `reg3` using on-demand `sysdsn1.dta`/`supDem.dta` |
| 99 | estat vce | <https://www.stata.com/manuals/restatvce.pdf> | `test-099-restatvce.R` | Example 1 `mlogit` covariance matrix blocks using on-demand `sysdsn1.dta`; R oracle recomputes the VCE with `nnet::multinom` |
| 100 | estimates | <https://www.stata.com/manuals/restimates.pdf> | `test-100-restimates.R` | Overview saving/using/storing estimates and comparison table using in-repo `auto.dta`; R oracle recomputes the stored OLS coefficients |
| 101 | estimates describe | <https://www.stata.com/manuals/restimatesdescribe.pdf> | `test-101-restimatesdescribe.R` | Example 1 saved command line, notes, and returned metadata using in-repo `auto.dta` |
| 102 | estimates for | <https://www.stata.com/manuals/restimatesfor.pdf> | `test-102-restimatesfor.R` | Example 1 repeated interaction test across stored OLS and median regressions using in-repo `auto.dta`; R oracle recomputes the OLS test |
| 103 | estimates notes | <https://www.stata.com/manuals/restimatesnotes.pdf> | `test-103-restimatesnotes.R` | Example 1 add, list, and drop notes using in-repo `auto.dta` |
| 104 | estimates replay | <https://www.stata.com/manuals/restimatesreplay.pdf> | `test-104-restimatesreplay.R` | Example 1 redisplays active `qreg` and stored `reg` results using in-repo `auto.dta`; verifies active estimates stay unchanged; R oracle confirms OLS coefficients |
| 105 | estimates save | <https://www.stata.com/manuals/restimatessave.pdf> | `test-105-restimatessave.R` | Manual save/append/use `number(2)` and `e(sample)` lifecycle (cleared on use, user-reset, already-set r(322), replace) using in-repo `auto.dta`; R oracle confirms saved models and foreign sample size |
| 106 | estimates selected | <https://www.stata.com/manuals/restimatesselected.pdf> | `test-106-restimatesselected.R` | Example 1 default, `sort(names)`, and `display(coef)` comparison tables plus `r(names)` using in-repo `auto.dta`; R oracle confirms stored OLS coefficients |
| 107 | estimates stats | <https://www.stata.com/manuals/restimatesstats.pdf> | `test-107-restimatesstats.R` | Logistic default, stored `full`/`sub`, and `all` information-criterion tables plus `r(S)` using in-repo `auto.dta`; R oracle recomputes log likelihoods, AIC, BIC, AICc, and CAIC |
| 108 | estimates store | <https://www.stata.com/manuals/restimatesstore.pdf> | `test-108-restimatesstore.R` | Remarks store/restore/query/dir/drop/clear workflow verifying restored coefficients, `r(names)`, and that drop/clear leave active estimates intact using in-repo `auto.dta`; R oracle confirms restored OLS fit |
| 109 | estimates table | <https://www.stata.com/manuals/restimatestable.pdf> | `test-109-restimatestable.R` | Examples 1–3 active table, multi-model `stats(r2)` table, and formatted `b()/se() varlabel` table plus `r(names)`, `r(coef)`, and `r(stats)` using in-repo `auto.dta`; R oracle confirms OLS rows and R2 |
| 110 | estimates title | <https://www.stata.com/manuals/restimatestitle.pdf> | `test-110-restimatestitle.R` | Remarks set, display, use in `estimates table`/`stats`/`dir`, and clear a title using in-repo `auto.dta` |
| 111 | Estimation options | <https://www.stata.com/manuals/restimationoptions.pdf> | `test-111-restimationoptions.R` | Skipped: option reference with no worked example; options are covered by individual estimation topics |
| 112 | etable | <https://www.stata.com/manuals/retable.pdf> | `test-112-retable.R` | Worked examples for default table, title/stars, stored-model comparison with `mstat()`, formatted confidence intervals, and `mvreg`/`showeq` using on-demand `nhanes2l.dta`; R oracle confirms regression coefficients and adjusted R2 |
| 113 | exit | <https://www.stata.com/manuals/rexit.pdf> | `test-113-rexit.R` | Remarks unsaved-data refusal with `r(4)` and `exit, clear` stopping do-file execution using in-repo `auto.dta` |
| 114 | exlogistic | <https://www.stata.com/manuals/rexlogistic.pdf> | `test-114-rexlogistic.R` | Examples 1–2 exact logistic coefficients, score/probability tests, `condvars()`, binomial form, `e(sufficient)`, and `e(n_possible)` using on-demand `hiv1.dta`/`hiv_n.dta`; R oracle confirms data and asymptotic logistic comparison |
| 115 | exlogistic postestimation | <https://www.stata.com/manuals/rexlogisticpostestimation.pdf> | `test-115-rexlogisticpostestimation.R` | Example 1 `estat predict` enumeration log, default median prediction, `at()` prediction, MUE notes, and `r(pred)`/`r(ci)` using on-demand `hiv_n.dta` |
| 116 | expoisson | <https://www.stata.com/manuals/rexpoisson.pdf> | `test-116-rexpoisson.R` | Examples 1–3 exact Poisson coefficients, asymptotic Poisson comparison, exposure IRR models, `midp`, score replay, and `mue()` using on-demand `cerebacc.dta`/`heartvalve.dta`; R oracle confirms Poisson comparison models |
| 117 | expoisson postestimation | <https://www.stata.com/manuals/rexpoissonpostestimation.pdf> | `test-117-rexpoissonpostestimation.R` | Example 1 `estat se, irr` asymptotic IRR standard errors using on-demand `smokes.dta`; R oracle confirms the Poisson IRR and delta-method SE |
| 118 | fp | <https://www.stata.com/manuals/rfp.pdf> | `test-118-rfp.R` | Example 1 FP2/FP4 search tables, fixed-power quartic FP2 models, and `predict` using on-demand `igg.dta`; R oracle reproduces centered FP2 and quartic coefficients |
| 119 | fp postestimation | <https://www.stata.com/manuals/rfppostestimation.pdf> | `test-119-rfppostestimation.R` | Example 3 `fp plot`, zero-spike logistic model, `fp predict`, and predicted value using on-demand `smoking.dta`; R oracle confirms the logistic fit and zero-spike prediction |
| 120 | fracreg | <https://www.stata.com/manuals/rfracreg.pdf> | `test-120-rfracreg.R` | Examples 1–3 fractional probit, fractional logit, and odds-ratio models using on-demand `401k.dta`; R oracle reproduces coefficients, log likelihoods, and robust SE |
| 121 | fracreg postestimation | <https://www.stata.com/manuals/rfracregpostestimation.pdf> | `test-121-rfracregpostestimation.R` | Examples 1–3 predictions, average marginal effects, `estimates table`, and predictive margins over `mrate` using on-demand `401k.dta`; R oracle confirms predictions, AMEs, and margins |
| 122 | frontier | <https://www.stata.com/manuals/rfrontier.pdf> | `test-122-rfrontier.R` | Examples 1–2 OLS comparison, half-normal and exponential stochastic frontiers, inefficiency predictions, and heteroskedastic frontier returns-to-scale test using on-demand `greene9.dta`/`frontier1.dta`; R oracle confirms the OLS comparison and data shapes |
| 123 | frontier postestimation | <https://www.stata.com/manuals/rfrontierpostestimation.pdf> | `test-123-rfrontierpostestimation.R` | Examples 1–2 technical-efficiency predictions with `vhet()`, default frontier, and `lincom` constant returns to scale using on-demand `frontier1.dta` |
| 124 | fvrevar | <https://www.stata.com/manuals/rfvrevar.pdf> | `test-124-rfvrevar.R` | Examples 1–3 factor-variable and time-series varlist expansion, `list`, and `tsonly` using on-demand `auto2.dta` |
| 125 | fvset | <https://www.stata.com/manuals/rfvset.pdf> | `test-125-rfvset.R` | Examples 1–2 base-level changes, cell-means regression, `asbalanced` design margins, and report/clear using on-demand `auto2.dta`; R oracle confirms rep78 means and foreign margins |
| 126 | glm | <https://www.stata.com/manuals/rglm.pdf> | `test-126-rglm.R` | Examples 1–2 Bernoulli logit, `eform` replay, `estat ic`, and grouped binomial logit/cloglog models using on-demand `lbw.dta`/`ldose.dta`; R oracle reproduces coefficients, log likelihoods, and deviances |
| 127 | glm postestimation | <https://www.stata.com/manuals/rglmpostestimation.pdf> | `test-127-rglmpostestimation.R` | Examples 1–2 predicted means and deviance residuals plus `testparm` joint interaction test using on-demand `ldose.dta`/`beetle.dta`; R oracle confirms means and deviance residuals |
| 128 | gmm | <https://www.stata.com/manuals/rgmm.pdf> | `test-128-rgmm.R` | Examples 1–2 OLS moment conditions on in-repo `auto.dta` and 2SLS instrumental-variables regression using on-demand `hsng2.dta`; R oracle confirms OLS and 2SLS coefficient equivalence |
| 129 | gmm postestimation | <https://www.stata.com/manuals/rgmmpostestimation.pdf> | `test-129-rgmmpostestimation.R` | Example 1 `estat overid` after two-step exponential GMM on on-demand `docvisits.dta`, including `r(J)`, `r(J_df)`, and `r(J_p)` |
| 130 | grmeanby | <https://www.stata.com/manuals/rgrmeanby.pdf> | `test-130-rgrmeanby.R` | Example 1 mean and median graphs by `foreign`, `rep77`, `rep78`, and `make` using on-demand `auto1.dta`; R oracle validates categories and grouped summaries |
| 131 | hausman | <https://www.stata.com/manuals/rhausman.pdf> | `test-131-rhausman.R` | Examples 1–2 fixed- versus random-effects panel test with `sigmamore` on on-demand `nlswork4.dta` and IIA tests after `mlogit` on `sysdsn3.dta`, including the negative-chi2 warning; R oracle confirms within estimator and mlogit coefficients |
| 132 | heckman | <https://www.stata.com/manuals/rheckman.pdf> | `test-132-rheckman.R` | Examples 1–3 maximum-likelihood and clustered models with `e()` results, two-step estimator, and simulated nonconverging selection model using on-demand `womenwk.dta`/`twopart.dta`; R oracle reproduces two-step estimates |
| 133 | heckman postestimation | <https://www.stata.com/manuals/rheckmanpostestimation.pdf> | `test-133-rheckmanpostestimation.R` | Examples 1–2 default, `ycond`, and `yexpected` predictions, OLS comparison, and coefficient tests using on-demand `womenwk.dta`; R oracle confirms OLS comparison and data summaries |
| 134 | heckoprobit | <https://www.stata.com/manuals/rheckoprobit.pdf> | `test-134-rheckoprobit.R` | Example 1 ordered probit selection model with factor-variable interaction on on-demand `womensat.dta`, including `e()` counts, rho, and cutpoints; R oracle validates selection counts and outcome levels |
| 135 | heckoprobit postestimation | <https://www.stata.com/manuals/rheckoprobitpostestimation.pdf> | `test-135-rheckoprobitpostestimation.R` | Example 1 robust selection model and `margins, dydx(education) vce(unconditional)` average marginal effects on on-demand `womensat.dta` |
| 136 | heckpoisson | <https://www.stata.com/manuals/rheckpoisson.pdf> | `test-136-rheckpoisson.R` | Examples 1–2 Poisson selection model, tabulation of missing outcomes, `e()` results, and `irr` replay on on-demand `patent.dta`; R oracle validates tabulation and exponentiated coefficients |
| 137 | heckpoisson postestimation | <https://www.stata.com/manuals/rheckpoissonpostestimation.pdf> | `test-137-rheckpoissonpostestimation.R` | Example 1 predictive margins at observed and increased expenditure with `post` and `lincom` difference-in-differences on on-demand `patent.dta` |
| 138 | heckprobit | <https://www.stata.com/manuals/rheckprobit.pdf> | `test-138-rheckprobit.R` | Examples 1–2 probit selection model and robust no-log model on on-demand `school.dta`; R oracle validates selection counts and columns |
| 139 | heckprobit postestimation | <https://www.stata.com/manuals/rheckprobitpostestimation.pdf> | `test-139-rheckprobitpostestimation.R` | Example 1 synthetic correlated errors via `matrix cholesky()`, marginal `predict` comparison, ordinary probit comparison, and true-probability summary |
| 140 | help | <https://www.stata.com/manuals/rhelp.pdf> | `test-140-rhelp.R` | Skipped: interactive Viewer/console help system entry, no runnable analysis example |
| 141 | hetoprobit | <https://www.stata.com/manuals/rhetoprobit.pdf> | `test-141-rhetoprobit.R` | Examples 1–4 heteroskedastic ordered probit health model, `predict pr`, predictive margins, BMI marginal effects, and `predict(sigma)` margins on on-demand `eathealth15.dta`; R oracle confirms complete-case count and homoskedastic comparison log likelihood |
| 142 | hetoprobit postestimation | <https://www.stata.com/manuals/rhetoprobitpostestimation.pdf> | `test-142-rhetoprobitpostestimation.R` | Skipped: postestimation reference with no standalone worked example; examples are covered under `hetoprobit` |
| 143 | hetprobit | <https://www.stata.com/manuals/rhetprobit.pdf> | `test-143-rhetprobit.R` | Examples 1–2 simulated heteroskedastic probit model and robust no-log variant, checking coefficients, log likelihoods, and `lnsigma` tests |
| 144 | hetprobit postestimation | <https://www.stata.com/manuals/rhetprobitpostestimation.pdf> | `test-144-rhetprobitpostestimation.R` | Example 1 predicted probabilities and `sigma` predictions compared with simulated values using `predict`, `generate`, and `summarize` |
| 145 | hetregress | <https://www.stata.com/manuals/rhetregress.pdf> | `test-145-rhetregress.R` | Examples 1–2 ML heteroskedastic regression with `nlcom` on on-demand `foodexp.dta`, and groupwise two-step GLS regression with `estat hettest` and `lincom` on on-demand `salary.dta`; R oracle reproduces Harvey two-step coefficients and variance slope |
| 146 | hetregress postestimation | <https://www.stata.com/manuals/rhetregresspostestimation.pdf> | `test-146-rhetregresspostestimation.R` | Examples 1–2 `predict sigma` and `tabulate, summarize()` by sex plus `margins, atmeans` adjusted means using on-demand `salary.dta`; R oracle validates group counts and covariate means |
| 147 | histogram | <https://www.stata.com/manuals/rhistogram.pdf> | `test-147-rhistogram.R` | Continuous density/fraction/frequency/normal histograms on on-demand `sp500.dta`, discrete and `by()` histograms on in-repo `auto.dta`, and weighted discrete histogram on on-demand `voter.dta`; R oracle verifies default bin rules and input distributions |
| 148 | IC note | <https://www.stata.com/manuals/ricnote.pdf> | `test-148-ricnote.R` | Skipped: conceptual discussion with illustrative `estimates stats ... n(74)` and no self-contained dataset example |
| 149 | icc | <https://www.stata.com/manuals/ricc.pdf> | `test-149-ricc.R` | Examples 1–5 one-way/two-way random- and mixed-effects ICCs, consistency and absolute agreement, adoption reshape/by workflow, and `testvalue()` using on-demand `judges.dta`/`adoption.dta`; R oracle reproduces one-way and two-way ICC estimators |
| 150 | Inequality | <https://www.stata.com/manuals/rinequality.pdf> | `test-150-rinequality.R` | Skipped: conceptual `search`/community-contributed package guidance with no self-contained dataset example |
| 151 | intreg | <https://www.stata.com/manuals/rintreg.pdf> | `test-151-rintreg.R` | Example 1 interval regression and log-wage model on on-demand `womenwage2.dta`, checking censoring counts, coefficients, `lnsigma`, and `sigma`; R oracle validates interval endpoints and censoring counts |
| 152 | intreg postestimation | <https://www.stata.com/manuals/rintregpostestimation.pdf> | `test-152-rintregpostestimation.R` | Example 1 `predict, e(5,.)` summary and `margins, predict(pr(5,.)) at(age=(20(5)50))` on on-demand `womenwage2.dta`; R oracle reproduces truncated prediction summary |
| 153 | ivfprobit | <https://www.stata.com/manuals/rivfprobit.pdf> | `test-153-rivfprobit.R` | Example 1 fractional probit with endogenous `mrate` on on-demand `401k.dta`, checking robust coefficients, residual correlation, and exogeneity test; R oracle validates outcome bounds and corner mass |
| 154 | ivfprobit postestimation | <https://www.stata.com/manuals/rivfprobitpostestimation.pdf> | `test-154-rivfprobitpostestimation.R` | Example 1 `margins, dydx(mrate) predict(cm)` on on-demand `401k.dta`; R oracle validates sample size and covariate support |
| 155 | ivpoisson | <https://www.stata.com/manuals/rivpoisson.pdf> | `test-155-rivpoisson.R` | Examples 1–3 additive and multiplicative GMM, `irr` replay, and control-function estimator on on-demand `website.dta`/`trip.dta`; R oracle validates sample means and variables |
| 156 | ivpoisson postestimation | <https://www.stata.com/manuals/rivpoissonpostestimation.pdf> | `test-156-rivpoissonpostestimation.R` | Example 1 `estat overid` Hansen J test and `r(J)`/`r(J_df)`/`r(J_p)` on on-demand `website.dta`; R oracle confirms moment/parameter count |
| 157 | ivprobit | <https://www.stata.com/manuals/rivprobit.pdf> | `test-157-rivprobit.R` | Examples 1–2 maximum-likelihood and Newey two-step probit with endogenous income on on-demand `laborsup.dta`, checking coefficients, exogeneity tests, and `e()` scalars; R oracle validates outcome counts and covariates |
| 158 | ivprobit postestimation | <https://www.stata.com/manuals/rivprobitpostestimation.pdf> | `test-158-rivprobitpostestimation.R` | Example 1 ASF predictive-margin contrast for a 10% increase in endogenous income on on-demand `laborsup.dta`; R oracle confirms income scaling |
| 159 | ivqregress | <https://www.stata.com/manuals/rivqregress.pdf> | `test-159-rivqregress.R` | Examples 1–3 IQR and smooth IV quantile estimators, `estat dualci`, `estimates table`, decile quantile effects, and `estat endogeffects` on on-demand `assets2.dta`; R oracle validates dimensions, treatment/instrument counts, and asset range |
