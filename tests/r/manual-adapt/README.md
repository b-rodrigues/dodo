# Stata Adaptive Designs Reference Manual example tests

These tests walk the table of contents of the
[Stata 19 Adaptive Designs: Group Sequential Trials Reference Manual](https://www.stata.com/bookstore/adaptive-designs-reference-manual/)
command by command. Each command entry gets one dedicated test file containing:

1. tests that run Dodo on the manual's worked examples and check the printed
   output and stored `r()` results against the manual (the exact manual entry
   URL is cited in each file);
2. independent R oracle tests that recompute the boundary, spending, sample
   size, and information-ratio calculations from the formulas in the manual.

These tests describe the manual specification, not Dodo's current behavior. A
failing test marks a real gap or discrepancy and must not be weakened to pass.
The `gs` commands are immediate commands and do not require datasets.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-adapt/runner.R'
```

The R oracle checks run as a blocking CI job (`MANUAL_ADAPT_ORACLE_ONLY=1`),
while the full Dodo example checks run with `continue-on-error: true` in
`.github/workflows/ci.yml` until `gsbounds` and `gsdesign` are implemented in
`src/`.

## Index

| # | TOC topic | Manual entry | Test file | Status / notes |
| --- | --- | --- | --- | --- |
| 1 | Intro | <https://www.stata.com/manuals/adaptintro.pdf> | — | Overview chapter, not a command |
| 2 | GSD intro | <https://www.stata.com/manuals/adaptgsdintro.pdf> | — | Overview chapter, not a command |
| 3 | gs | <https://www.stata.com/manuals/adaptgs.pdf> | `test-003-gs.R` | Examples 1–12 covering both `gsbounds` and `gsdesign` workflows and a user-defined method |
| 4 | gsbounds | <https://www.stata.com/manuals/adaptgsbounds.pdf> | `test-004-gsbounds.R` | Examples 1–10: classical Pocock/O'Brien–Fleming/Wang–Tsiatis, binding/nonbinding futility, one-sided looks, error-spending, uneven looks, futility-only |
| 5 | gsdesign | <https://www.stata.com/manuals/adaptgsdesign.pdf> | `test-005-gsdesign.R` | Examples 1–4: two-sample means designs, rounded/fractional/equal looks, futility, BHAT log-rank design, error-spending log-rank |
| 6 | gsdesign onemean | <https://www.stata.com/manuals/adaptgsdesignonemean.pdf> | `test-006-gsdesignonemean.R` | Examples 1–3: one-sample mean design with known/unknown SD and efficacy plus futility |
| 7 | gsdesign twomeans | <https://www.stata.com/manuals/adaptgsdesigntwomeans.pdf> | `test-007-gsdesigntwomeans.R` | Examples 1–3: known SDs, Satterthwaite unequal SDs, error-spending efficacy/futility with unequal allocation |
| 8 | gsdesign oneproportion | <https://www.stata.com/manuals/adaptgsdesignoneproportion.pdf> | `test-008-gsdesignoneproportion.R` | Examples 1–3: score test efficacy, error-spending efficacy/futility, futility-only |
| 9 | gsdesign twoproportions | <https://www.stata.com/manuals/adaptgsdesigntwoproportions.pdf> | `test-009-gsdesigntwoproportions.R` | Examples 1–3: Pearson chi-squared and continuity-corrected designs with relative risk and futility |
| 10 | gsdesign logrank | <https://www.stata.com/manuals/adaptgsdesignlogrank.pdf> | `test-010-gsdesignlogrank.R` | Examples 1–4: no censoring, administrative censoring/withdrawal, uniform accrual Simpson, one-sided efficacy/futility |
| 11 | gsdesign usermethod | <https://www.stata.com/manuals/adaptgsdesignusermethod.pdf> | `test-011-gsdesignusermethod.R` | Quick-start `myztest` and `superlogrank` examples including parser customization |
| 12 | Glossary | <https://www.stata.com/manuals/adaptglossary.pdf> | — | Glossary, not a command |
