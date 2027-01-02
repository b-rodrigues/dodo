# Stata Survival Analysis Reference Manual (`[ST]`) example tests

These tests walk the table of contents of the
[Stata 19 Survival Analysis Reference Manual](https://www.stata.com/bookstore/survival-analysis-reference-manual/)
entry by entry. Each entry with worked examples gets one dedicated test file
faithfully encoding the worked examples printed in the Stata 19 manual (the
exact manual entry URL is cited in each file), supplemented by independent R
oracles verified to agree with Stata 19 on the worked manual examples.

These tests describe the Stata 19 manual specification, not Dodo's current
behavior. A failing test marks a real gap or discrepancy and must not be
weakened to pass. Datasets are downloaded on demand from the official Stata
Press Stata 19 documentation datasets into the gitignored `data/` directory.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-st/runner.R'
```

## Non-command / overview / index entries

| TOC entry | Manual entry | Notes |
| --- | --- | --- |
| `Intro` | <https://www.stata.com/manuals/stintro.pdf> | One-page introduction |
| `ct` | <https://www.stata.com/manuals/stct.pdf> | Count-time data overview |
| `st` | <https://www.stata.com/manuals/stst.pdf> | Survival-time data overview |
| `Glossary` | <https://www.stata.com/manuals/stglossary.pdf> | Terminology glossary |
| `Combined author index` | <https://www.stata.com/manuals/iauthorindex.pdf> | Index |
| `Combined subject index` | <https://www.stata.com/manuals/isubjectindex.pdf> | Index |

## Index

| # | TOC entry | Manual entry | Test file |
| --- | --- | --- | --- |
| 001 | `Survival analysis` | <https://www.stata.com/manuals/stsurvivalanalysis.pdf> | `test-001-survivalanalysis.R` |
| 002 | `ctset` | <https://www.stata.com/manuals/stctset.pdf> | `test-002-ctset.R` |
| 003 | `cttost` | <https://www.stata.com/manuals/stcttost.pdf> | `test-003-cttost.R` |
| 004 | `Discrete` | <https://www.stata.com/manuals/stdiscrete.pdf> | `test-004-discrete.R` |
| 005 | `estat gofplot` | <https://www.stata.com/manuals/stestatgofplot.pdf> | `test-005-estatgofplot.R` |
| 006 | `ltable` | <https://www.stata.com/manuals/stltable.pdf> | `test-006-ltable.R` |
| 007 | `PH plots (interval-censored)` | <https://www.stata.com/manuals/stphplotsinterval-censored.pdf> | `test-007-phplots-ic.R` |
| 008 | `PH plots (right-censored)` | <https://www.stata.com/manuals/stphplotsright-censored.pdf> | `test-008-phplots-rc.R` |
| 009 | `snapspan` | <https://www.stata.com/manuals/stsnapspan.pdf> | `test-009-snapspan.R` |
| 010 | `st_is` | <https://www.stata.com/manuals/stst_is.pdf> | `test-010-st_is.R` |
| 011 | `stbase` | <https://www.stata.com/manuals/ststbase.pdf> | `test-011-stbase.R` |
| 012 | `stci` | <https://www.stata.com/manuals/ststci.pdf> | `test-012-stci.R` |
| 013 | `stcox` | <https://www.stata.com/manuals/ststcox.pdf> | `test-013-stcox.R` |
| 014 | `stcox postestimation` | <https://www.stata.com/manuals/ststcoxpostestimation.pdf> | `test-014-stcoxpostestimation.R` |
| 015 | `stcrreg` | <https://www.stata.com/manuals/ststcrreg.pdf> | `test-015-stcrreg.R` |
| 016 | `stcrreg postestimation` | <https://www.stata.com/manuals/ststcrregpostestimation.pdf> | `test-016-stcrregpostestimation.R` |
| 017 | `stcurve` | <https://www.stata.com/manuals/ststcurve.pdf> | `test-017-stcurve.R` |
| 018 | `stdescribe` | <https://www.stata.com/manuals/ststdescribe.pdf> | `test-018-stdescribe.R` |
| 019 | `stfill` | <https://www.stata.com/manuals/ststfill.pdf> | `test-019-stfill.R` |
| 020 | `stgen` | <https://www.stata.com/manuals/ststgen.pdf> | `test-020-stgen.R` |
| 021 | `stintcox` | <https://www.stata.com/manuals/ststintcox.pdf> | `test-021-stintcox.R` |
| 022 | `stintcox postestimation` | <https://www.stata.com/manuals/ststintcoxpostestimation.pdf> | `test-022-stintcoxpostestimation.R` |
| 023 | `stintreg` | <https://www.stata.com/manuals/ststintreg.pdf> | `test-023-stintreg.R` |
| 024 | `stintreg postestimation` | <https://www.stata.com/manuals/ststintregpostestimation.pdf> | `test-024-stintregpostestimation.R` |
| 025 | `stir` | <https://www.stata.com/manuals/ststir.pdf> | `test-025-stir.R` |
| 026 | `stmc` | <https://www.stata.com/manuals/ststmc.pdf> | `test-026-stmc.R` |
| 027 | `stmgintcox` | <https://www.stata.com/manuals/ststmgintcox.pdf> | `test-027-stmgintcox.R` |
| 028 | `stmgintcox postestimation` | <https://www.stata.com/manuals/ststmgintcoxpostestimation.pdf> | `test-028-stmgintcoxpostestimation.R` |
| 029 | `stmh` | <https://www.stata.com/manuals/ststmh.pdf> | `test-029-stmh.R` |
| 030 | `stptime` | <https://www.stata.com/manuals/ststptime.pdf> | `test-030-stptime.R` |
| 031 | `strate` | <https://www.stata.com/manuals/ststrate.pdf> | `test-031-strate.R` |
| 032 | `streg` | <https://www.stata.com/manuals/ststreg.pdf> | `test-032-streg.R` |
| 033 | `streg postestimation` | <https://www.stata.com/manuals/ststregpostestimation.pdf> | `test-033-stregpostestimation.R` |
| 034 | `sts` | <https://www.stata.com/manuals/ststs.pdf> | `test-034-sts.R` |
| 035 | `sts generate` | <https://www.stata.com/manuals/ststsgenerate.pdf> | `test-035-stsgenerate.R` |
| 036 | `sts graph` | <https://www.stata.com/manuals/ststsgraph.pdf> | `test-036-stsgraph.R` |
| 037 | `sts list` | <https://www.stata.com/manuals/ststslist.pdf> | `test-037-stslist.R` |
| 038 | `sts test` | <https://www.stata.com/manuals/stststest.pdf> | `test-038-ststest.R` |
| 039 | `stset` | <https://www.stata.com/manuals/ststset.pdf> | `test-039-stset.R` |
| 040 | `stsplit` | <https://www.stata.com/manuals/ststsplit.pdf> | `test-040-stsplit.R` |
| 041 | `stsum` | <https://www.stata.com/manuals/ststsum.pdf> | `test-041-stsum.R` |
| 042 | `sttocc` | <https://www.stata.com/manuals/ststtocc.pdf> | `test-042-sttocc.R` |
| 043 | `sttoct` | <https://www.stata.com/manuals/ststtoct.pdf> | `test-043-sttoct.R` |
| 044 | `stvary` | <https://www.stata.com/manuals/ststvary.pdf> | `test-044-stvary.R` |
| 045 | R oracle cross-checks | Multiple `[ST]` entries | `test-045-r-oracles.R` |
