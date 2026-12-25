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
| 88 | eivreg | <https://www.stata.com/manuals/reivreg.pdf> | `test-088-reivreg.R` | Examples 1–2 and reliability-too-small error using in-repo `auto.dta` |
| 89 | eivreg postestimation | <https://www.stata.com/manuals/reivregpostestimation.pdf> | `test-089-reivregpostestimation.R` | Example 1 out-of-sample `predict` using in-repo `auto.dta` |
