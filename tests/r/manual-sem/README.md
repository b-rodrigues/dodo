# Stata Structural Equation Modeling Reference Manual (`[SEM]`) example tests

These tests walk the table of contents of the
[Stata 19 Structural Equation Modeling Reference Manual](https://www.stata.com/bookstore/structural-equation-modeling-reference-manual/)
entry by entry. All 54 worked examples (`Example 1`–`Example 26` and
`Example 27g`–`Example 54g`) have dedicated test files faithfully encoding the
exact Stata commands and printed numeric results from the Stata 19 manual,
supplemented by verified R oracle tests (via `lavaan`, `stats`, `ordinal`,
`nnet`, `mirt`, `lme4`, `glmmTMB`, `censReg`, `sampleSelection`, `survival`,
and `flexmix` where R and Stata 19 agree).

These tests describe the Stata 19 manual specification, not Dodo's current
behavior. A failing test marks a real gap or discrepancy and must not be
weakened to pass. Datasets are downloaded on demand from the official Stata
Press Stata 19 documentation datasets into the gitignored `data/` directory.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-sem/runner.R'
```

## Worked Examples Index (54 entries)

| # | TOC entry | Manual entry | Test file |
| --- | --- | --- | --- |
| 001 | `Example 1` | <https://www.stata.com/manuals/semexample1.pdf> | `test-001-semexample1.R` |
| 002 | `Example 2` | <https://www.stata.com/manuals/semexample2.pdf> | `test-002-semexample2.R` |
| 003 | `Example 3` | <https://www.stata.com/manuals/semexample3.pdf> | `test-003-semexample3.R` |
| 004 | `Example 4` | <https://www.stata.com/manuals/semexample4.pdf> | `test-004-semexample4.R` |
| 005 | `Example 5` | <https://www.stata.com/manuals/semexample5.pdf> | `test-005-semexample5.R` |
| 006 | `Example 6` | <https://www.stata.com/manuals/semexample6.pdf> | `test-006-semexample6.R` |
| 007 | `Example 7` | <https://www.stata.com/manuals/semexample7.pdf> | `test-007-semexample7.R` |
| 008 | `Example 8` | <https://www.stata.com/manuals/semexample8.pdf> | `test-008-semexample8.R` |
| 009 | `Example 9` | <https://www.stata.com/manuals/semexample9.pdf> | `test-009-semexample9.R` |
| 010 | `Example 10` | <https://www.stata.com/manuals/semexample10.pdf> | `test-010-semexample10.R` |
| 011 | `Example 11` | <https://www.stata.com/manuals/semexample11.pdf> | `test-011-semexample11.R` |
| 012 | `Example 12` | <https://www.stata.com/manuals/semexample12.pdf> | `test-012-semexample12.R` |
| 013 | `Example 13` | <https://www.stata.com/manuals/semexample13.pdf> | `test-013-semexample13.R` |
| 014 | `Example 14` | <https://www.stata.com/manuals/semexample14.pdf> | `test-014-semexample14.R` |
| 015 | `Example 15` | <https://www.stata.com/manuals/semexample15.pdf> | `test-015-semexample15.R` |
| 016 | `Example 16` | <https://www.stata.com/manuals/semexample16.pdf> | `test-016-semexample16.R` |
| 017 | `Example 17` | <https://www.stata.com/manuals/semexample17.pdf> | `test-017-semexample17.R` |
| 018 | `Example 18` | <https://www.stata.com/manuals/semexample18.pdf> | `test-018-semexample18.R` |
| 019 | `Example 19` | <https://www.stata.com/manuals/semexample19.pdf> | `test-019-semexample19.R` |
| 020 | `Example 20` | <https://www.stata.com/manuals/semexample20.pdf> | `test-020-semexample20.R` |
| 021 | `Example 21` | <https://www.stata.com/manuals/semexample21.pdf> | `test-021-semexample21.R` |
| 022 | `Example 22` | <https://www.stata.com/manuals/semexample22.pdf> | `test-022-semexample22.R` |
| 023 | `Example 23` | <https://www.stata.com/manuals/semexample23.pdf> | `test-023-semexample23.R` |
| 024 | `Example 24` | <https://www.stata.com/manuals/semexample24.pdf> | `test-024-semexample24.R` |
| 025 | `Example 25` | <https://www.stata.com/manuals/semexample25.pdf> | `test-025-semexample25.R` |
| 026 | `Example 26` | <https://www.stata.com/manuals/semexample26.pdf> | `test-026-semexample26.R` |
| 027 | `Example 27g` | <https://www.stata.com/manuals/semexample27g.pdf> | `test-027-semexample27g.R` |
| 028 | `Example 28g` | <https://www.stata.com/manuals/semexample28g.pdf> | `test-028-semexample28g.R` |
| 029 | `Example 29g` | <https://www.stata.com/manuals/semexample29g.pdf> | `test-029-semexample29g.R` |
| 030 | `Example 30g` | <https://www.stata.com/manuals/semexample30g.pdf> | `test-030-semexample30g.R` |
| 031 | `Example 31g` | <https://www.stata.com/manuals/semexample31g.pdf> | `test-031-semexample31g.R` |
| 032 | `Example 32g` | <https://www.stata.com/manuals/semexample32g.pdf> | `test-032-semexample32g.R` |
| 033 | `Example 33g` | <https://www.stata.com/manuals/semexample33g.pdf> | `test-033-semexample33g.R` |
| 034 | `Example 34g` | <https://www.stata.com/manuals/semexample34g.pdf> | `test-034-semexample34g.R` |
| 035 | `Example 35g` | <https://www.stata.com/manuals/semexample35g.pdf> | `test-035-semexample35g.R` |
| 036 | `Example 36g` | <https://www.stata.com/manuals/semexample36g.pdf> | `test-036-semexample36g.R` |
| 037 | `Example 37g` | <https://www.stata.com/manuals/semexample37g.pdf> | `test-037-semexample37g.R` |
| 038 | `Example 38g` | <https://www.stata.com/manuals/semexample38g.pdf> | `test-038-semexample38g.R` |
| 039 | `Example 39g` | <https://www.stata.com/manuals/semexample39g.pdf> | `test-039-semexample39g.R` |
| 040 | `Example 40g` | <https://www.stata.com/manuals/semexample40g.pdf> | `test-040-semexample40g.R` |
| 041 | `Example 41g` | <https://www.stata.com/manuals/semexample41g.pdf> | `test-041-semexample41g.R` |
| 042 | `Example 42g` | <https://www.stata.com/manuals/semexample42g.pdf> | `test-042-semexample42g.R` |
| 043 | `Example 43g` | <https://www.stata.com/manuals/semexample43g.pdf> | `test-043-semexample43g.R` |
| 044 | `Example 44g` | <https://www.stata.com/manuals/semexample44g.pdf> | `test-044-semexample44g.R` |
| 045 | `Example 45g` | <https://www.stata.com/manuals/semexample45g.pdf> | `test-045-semexample45g.R` |
| 046 | `Example 46g` | <https://www.stata.com/manuals/semexample46g.pdf> | `test-046-semexample46g.R` |
| 047 | `Example 47g` | <https://www.stata.com/manuals/semexample47g.pdf> | `test-047-semexample47g.R` |
| 048 | `Example 48g` | <https://www.stata.com/manuals/semexample48g.pdf> | `test-048-semexample48g.R` |
| 049 | `Example 49g` | <https://www.stata.com/manuals/semexample49g.pdf> | `test-049-semexample49g.R` |
| 050 | `Example 50g` | <https://www.stata.com/manuals/semexample50g.pdf> | `test-050-semexample50g.R` |
| 051 | `Example 51g` | <https://www.stata.com/manuals/semexample51g.pdf> | `test-051-semexample51g.R` |
| 052 | `Example 52g` | <https://www.stata.com/manuals/semexample52g.pdf> | `test-052-semexample52g.R` |
| 053 | `Example 53g` | <https://www.stata.com/manuals/semexample53g.pdf> | `test-053-semexample53g.R` |
| 054 | `Example 54g` | <https://www.stata.com/manuals/semexample54g.pdf> | `test-054-semexample54g.R` |
| 055 | Options & error contract | Multiple command/option entries | `test-055-sem-options-and-errors.R` |
| 056 | Review regression suite | `svy:`, `mlogit`, `ginvariant`, `lcgof`, `lcstats`, `.ster`, `ssd`, `margins`, `fweight` | `test-056-review-regressions.R` |
| 999 | Verified R oracles | Cross-checks via `lavaan`, `stats`, `ordinal`, `nnet`, `lme4`, `censReg`, `survival` | `test-999-r-oracles.R` |

## Command, Postestimation, Intro, and Reference Entries (71 entries)

All remaining TOC entries from `structural-equation-modeling-reference-manual`
are non-worked-example reference, prose, syntax, GUI, or methods entries whose
behavior is exercised by the test files above:

- **Front/GUI/Methods/Glossary (18):** `Acknowledgments`, `Intro 1`–`Intro 12`, `Builder`, `Builder, generalized`, `Methods and formulas for sem`, `Methods and formulas for gsem`, `Glossary`.
- **`estat` reference entries (18):** `estat eform` (33g, 34g, 47g, 48g), `estat eqgof` (3), `estat eqtest` (13), `estat framework` (11), `estat ggof` (21), `estat ginvariant` (22), `estat gof` (4, 21), `estat lcgof` (51g), `estat lcmean` (50g, 53g, 54g), `estat lcprob` (50g, 53g, 54g), `estat mindices` (5, 9), `estat residuals` (10), `estat scoretests` (8), `estat sd` (31g), `estat stable` (7), `estat stdize` (16), `estat summarize` (55), `estat teffects` (7, 42g).
- **Command & option reference entries (35):** `sem`, `gsem`, `ssd` (2, 19, 25), `lcstats` (51g, 52g), `lincom` (55), `lrtest` (10, 39g), `nlcom` (42g, 45g, 46g), `test` (8, 16, 49g), `testnl` (55), `predict after sem` (14), `predict after gsem` (28g, 29g, 50g, 52g, 53g), `sem postestimation`, `gsem postestimation`, `sem and gsem path notation`, `sem path notation extensions`, `gsem path notation extensions`, `sem and gsem syntax options`, `sem and gsem option constraints( )`, `sem and gsem option covstructure( )` (17, 52g), `sem and gsem option from( )` (55), `sem and gsem option reliability( )` (24), `sem model description options`, `gsem model description options`, `sem group options` (20, 23), `gsem group options` (49g), `gsem lclass options` (50g–54g), `sem ssd options` (55), `sem estimation options` (55), `gsem estimation options` (55), `sem reporting options` (55), `gsem reporting options` (55), `sem option method( )` (26, 55), `sem option noxconditional` (55), `sem option select( )` (55), `gsem family-and-link options`.
