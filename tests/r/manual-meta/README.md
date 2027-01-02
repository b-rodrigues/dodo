# Stata Meta-Analysis Reference Manual (`[META]`) example tests

These tests walk every entry in the table of contents of the
[Stata 19 Meta-Analysis Reference Manual](https://www.stata.com/bookstore/meta-analysis-reference-manual/)
command by command. Each command entry gets one dedicated test file containing
faithful reproductions of the worked examples printed in the manual, checking
printed output, exported SVG graphs, created system variables/characteristics,
and stored `r()`/`e()` results (the exact manual entry URL is cited in each
file). `test-027-r-oracles.R` adds independent R oracle cross-checks using
`metafor`, `meta`, `mixmeta`, `psychmeta`, and base R `stats`, verified to
agree with the Stata 19 manual. `test-028-audit-hardening.R` covers audit
regression checks and edge cases.

Tests describe the manual specification, not Dodo's initial behavior, and must
not be weakened to pass. Datasets are downloaded on demand from the official
Stata Press Stata 19 documentation datasets into the gitignored `data/`
directory.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-meta/runner.R'
```

## Index

| # | TOC topic | Manual entry | Test file | Notes |
| --- | --- | --- | --- | --- |
| — | Intro | <https://www.stata.com/manuals/metaintro.pdf> | — | Conceptual overview chapter, no worked Stata commands |
| 001 | `meta` | <https://www.stata.com/manuals/metameta.pdf> | `test-001-meta.R` | Examples 1–17 full workflow |
| 002 | `meta data` | <https://www.stata.com/manuals/metametadata.pdf> | `test-002-metadata.R` | Examples 1–5 |
| 003 | `meta esize` | <https://www.stata.com/manuals/metametaesize.pdf> | `test-003-metaesize.R` | Examples 1–12 |
| 004 | `meta set` | <https://www.stata.com/manuals/metametaset.pdf> | `test-004-metaset.R` | Examples 1–4 |
| 005 | `meta psycorr` | <https://www.stata.com/manuals/metametapsycorr.pdf> | `test-005-metapsycorr.R` | Examples 1–11 |
| 006 | `meta update` | <https://www.stata.com/manuals/metametaupdate.pdf> | `test-006-metaupdate.R` | `meta update`, `meta query[, short]`, `meta clear` |
| 007 | `meta forestplot` | <https://www.stata.com/manuals/metametaforestplot.pdf> | `test-007-metaforestplot.R` | Examples 1–13 (incl. `robias()`, multi-`plot()`) |
| 008 | `meta summarize` | <https://www.stata.com/manuals/metametasummarize.pdf> | `test-008-metasummarize.R` | Examples 1–13 |
| 009 | `meta galbraithplot` | <https://www.stata.com/manuals/metametagalbraithplot.pdf> | `test-009-metagalbraithplot.R` | Examples 1–3 |
| 010 | `meta labbeplot` | <https://www.stata.com/manuals/metametalabbeplot.pdf> | `test-010-metalabbeplot.R` | Examples 1–3 |
| 011 | `meta regress` | <https://www.stata.com/manuals/metametaregress.pdf> | `test-011-metaregress.R` | Examples 1–7 |
| 012 | `meta regress postestimation` | <https://www.stata.com/manuals/metametaregresspostestimation.pdf> | `test-012-metaregresspostestimation.R` | Examples 1–3 |
| 013 | `estat bubbleplot` | <https://www.stata.com/manuals/metaestatbubbleplot.pdf> | `test-013-estatbubbleplot.R` | Examples 1–4 |
| 014 | `meta funnelplot` | <https://www.stata.com/manuals/metametafunnelplot.pdf> | `test-014-metafunnelplot.R` | Examples 1–8 |
| 015 | `meta bias` | <https://www.stata.com/manuals/metametabias.pdf> | `test-015-metabias.R` | Examples 1–3 + Peters & Begg |
| 016 | `meta trimfill` | <https://www.stata.com/manuals/metametatrimfill.pdf> | `test-016-metatrimfill.R` | Examples 1–3 |
| 017 | `meta meregress` | <https://www.stata.com/manuals/metametameregress.pdf> | `test-017-metameregress.R` | Examples 1–7 |
| 018 | `meta multilevel` | <https://www.stata.com/manuals/metametamultilevel.pdf> | `test-018-metamultilevel.R` | Examples 1–2 |
| 019 | `meta me postestimation` | <https://www.stata.com/manuals/metametamepostestimation.pdf> | `test-019-metamepostestimation.R` | Examples 1–2 |
| 020 | `meta mvregress` | <https://www.stata.com/manuals/metametamvregress.pdf> | `test-020-metamvregress.R` | Examples 1–11 |
| 021 | `meta mvregress postestimation` | <https://www.stata.com/manuals/metametamvregresspostestimation.pdf> | `test-021-metamvregresspostestimation.R` | Examples 1–2 |
| 022 | `estat group` | <https://www.stata.com/manuals/metaestatgroup.pdf> | `test-022-estatgroup.R` | Group summary after `meta meregress`/`meta multilevel` |
| 023 | `estat heterogeneity (me)` | <https://www.stata.com/manuals/metaestatheterogeneityme.pdf> | `test-023-estatheterogeneityme.R` | Cochran & Higgins-Thompson `I2` |
| 024 | `estat heterogeneity (mv)` | <https://www.stata.com/manuals/metaestatheterogeneitymv.pdf> | `test-024-estatheterogeneitymv.R` | Cochran, Jackson-White-Riley, White `I2` |
| 025 | `estat recovariance` | <https://www.stata.com/manuals/metaestatrecovariance.pdf> | `test-025-estatrecovariance.R` | Random-effects covariance/correlation matrices |
| 026 | `estat sd` | <https://www.stata.com/manuals/metaestatsd.pdf> | `test-026-estatsd.R` | Random-effects SDs/correlations & `post` |
| — | Glossary | <https://www.stata.com/manuals/metaglossary.pdf> | — | Glossary, not a command |
| 027 | R Oracles | `metafor`, `meta`, `mixmeta`, `psychmeta`, `stats` | `test-027-r-oracles.R` | Cross-checked against Stata 19 manual |
| 028 | Audit hardening | Edge cases & regressions | `test-028-audit-hardening.R` | Abbreviations, missingness, isolation, replay, postestimation |
