# Stata Item Response Theory Reference Manual example tests

These tests walk every entry in the table of contents of the
[Stata 19 Item Response Theory Reference Manual](https://www.stata.com/bookstore/item-response-theory-reference-manual/),
faithfully encoding all worked examples, printed tables, graph exports, and
stored results (`e()`, `r()`). `test-031-r-oracles.R` adds independent R oracle
cross-checks using `mirt`, `difR`, and base R `stats`, verified to agree with
the Stata 19 manual.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-irt/runner.R'
```

## Index

| # | TOC topic | Manual entry | Test file |
| --- | --- | --- | --- |
| 1 | `irt` | <https://www.stata.com/manuals/irtirt.pdf> | `test-001-irt.R` |
| 2 | Control Panel | <https://www.stata.com/manuals/irtirtcontrolpanel.pdf> | `test-002-irtcontrolpanel.R` |
| 3 | `irt 1pl` | <https://www.stata.com/manuals/irtirt1pl.pdf> | `test-003-irt1pl.R` |
| 4 | `irt 1pl postestimation` | <https://www.stata.com/manuals/irtirt1plpostestimation.pdf> | `test-004-irt1plpostestimation.R` |
| 5 | `irt 2pl` | <https://www.stata.com/manuals/irtirt2pl.pdf> | `test-005-irt2pl.R` |
| 6 | `irt 2pl postestimation` | <https://www.stata.com/manuals/irtirt2plpostestimation.pdf> | `test-006-irt2plpostestimation.R` |
| 7 | `irt 3pl` | <https://www.stata.com/manuals/irtirt3pl.pdf> | `test-007-irt3pl.R` |
| 8 | `irt 3pl postestimation` | <https://www.stata.com/manuals/irtirt3plpostestimation.pdf> | `test-008-irt3plpostestimation.R` |
| 9 | `irt grm` | <https://www.stata.com/manuals/irtirtgrm.pdf> | `test-009-irtgrm.R` |
| 10 | `irt grm postestimation` | <https://www.stata.com/manuals/irtirtgrmpostestimation.pdf> | `test-010-irtgrmpostestimation.R` |
| 11 | `irt nrm` | <https://www.stata.com/manuals/irtirtnrm.pdf> | `test-011-irtnrm.R` |
| 12 | `irt nrm postestimation` | <https://www.stata.com/manuals/irtirtnrmpostestimation.pdf> | `test-012-irtnrmpostestimation.R` |
| 13 | `irt pcm` | <https://www.stata.com/manuals/irtirtpcm.pdf> | `test-013-irtpcm.R` |
| 14 | `irt pcm postestimation` | <https://www.stata.com/manuals/irtirtpcmpostestimation.pdf> | `test-014-irtpcmpostestimation.R` |
| 15 | `irt rsm` | <https://www.stata.com/manuals/irtirtrsm.pdf> | `test-015-irtrsm.R` |
| 16 | `irt rsm postestimation` | <https://www.stata.com/manuals/irtirtrsmpostestimation.pdf> | `test-016-irtrsmpostestimation.R` |
| 17 | `irt hybrid` | <https://www.stata.com/manuals/irtirthybrid.pdf> | `test-017-irthybrid.R` |
| 18 | `irt hybrid postestimation` | <https://www.stata.com/manuals/irtirthybridpostestimation.pdf> | `test-018-irthybridpostestimation.R` |
| 19 | `irt, group()` | <https://www.stata.com/manuals/irtirtgroup.pdf> | `test-019-irtgroup.R` |
| 20 | `irt, group() postestimation` | <https://www.stata.com/manuals/irtirtgrouppostestimation.pdf> | `test-020-irtgrouppostestimation.R` |
| 21 | `irt constraints` | <https://www.stata.com/manuals/irtirtconstraints.pdf> | `test-021-irtconstraints.R` |
| 22 | `estat report` | <https://www.stata.com/manuals/irtestatreport.pdf> | `test-022-estatreport.R` |
| 23 | `estat greport` | <https://www.stata.com/manuals/irtestatgreport.pdf> | `test-023-estatgreport.R` |
| 24 | `irtgraph icc` | <https://www.stata.com/manuals/irtirtgraphicc.pdf> | `test-024-irtgraphicc.R` |
| 25 | `irtgraph tcc` | <https://www.stata.com/manuals/irtirtgraphtcc.pdf> | `test-025-irtgraphtcc.R` |
| 26 | `irtgraph iif` | <https://www.stata.com/manuals/irtirtgraphiif.pdf> | `test-026-irtgraphiif.R` |
| 27 | `irtgraph tif` | <https://www.stata.com/manuals/irtirtgraphtif.pdf> | `test-027-irtgraphtif.R` |
| 28 | `DIF` | <https://www.stata.com/manuals/irtdif.pdf> | `test-028-dif.R` |
| 29 | `diflogistic` | <https://www.stata.com/manuals/irtdiflogistic.pdf> | `test-029-diflogistic.R` |
| 30 | `difmh` | <https://www.stata.com/manuals/irtdifmh.pdf> | `test-030-difmh.R` |
| 31 | Glossary | <https://www.stata.com/manuals/irtglossary.pdf> | — (glossary, not a command) |
| — | R Oracles (`mirt`, `difR`, `stats`) | Cross-checked against manual outputs | `test-031-r-oracles.R` |
