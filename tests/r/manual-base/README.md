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
Datasets are either already in the repository (`auto.dta`), mirrored from the
official Stata Press Stata 19 documentation datasets under `data/` (see
`data/README.md`), or reconstructed in R from values printed in the manual;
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
