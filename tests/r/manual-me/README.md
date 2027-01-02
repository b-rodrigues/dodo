# Stata Multilevel Mixed-Effects Reference Manual (`[ME]`) example tests

These tests walk the table of contents of the
[Stata 19 Multilevel Mixed-Effects Reference Manual](https://www.stata.com/bookstore/multilevel-mixed-effects-reference-manual/)
entry by entry. Each entry gets one dedicated test file faithfully encoding the
worked examples and quick starts printed in the Stata 19 manual (the exact
manual entry URL is cited in each file), supplemented by R oracles verified to
agree with Stata 19 on the worked manual examples.

These tests describe the Stata 19 manual specification, not Dodo's current
behavior. A failing test marks a real gap or discrepancy and must not be
weakened to pass. Datasets are downloaded on demand from the official Stata
Press Stata 19 documentation datasets into the gitignored `data/` directory.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-me/runner.R'
```

## Non-command / index entries

| TOC entry | Manual entry | Notes |
| --- | --- | --- |
| `Glossary` | <https://www.stata.com/manuals/meglossary.pdf> | Terminology glossary |

## Index

| # | TOC entry | Manual entry | Test file |
| --- | --- | --- | --- |
| 001 | `me` | <https://www.stata.com/manuals/meme.pdf> | `test-001-me.R` |
| 002 | `estat df` | <https://www.stata.com/manuals/meestatdf.pdf> | `test-002-estatdf.R` |
| 003 | `estat group` | <https://www.stata.com/manuals/meestatgroup.pdf> | `test-003-estatgroup.R` |
| 004 | `estat icc` | <https://www.stata.com/manuals/meestaticc.pdf> | `test-004-estaticc.R` |
| 005 | `estat recovariance` | <https://www.stata.com/manuals/meestatrecovariance.pdf> | `test-005-estatrecovariance.R` |
| 006 | `estat sd` | <https://www.stata.com/manuals/meestatsd.pdf> | `test-006-estatsd.R` |
| 007 | `estat wcorrelation` | <https://www.stata.com/manuals/meestatwcorrelation.pdf> | `test-007-estatwcorrelation.R` |
| 008 | `mecloglog` | <https://www.stata.com/manuals/memecloglog.pdf> | `test-008-mecloglog.R` |
| 009 | `mecloglog postestimation` | <https://www.stata.com/manuals/memecloglogpostestimation.pdf> | `test-009-mecloglogpostestimation.R` |
| 010 | `meglm` | <https://www.stata.com/manuals/memeglm.pdf> | `test-010-meglm.R` |
| 011 | `meglm postestimation` | <https://www.stata.com/manuals/memeglmpostestimation.pdf> | `test-011-meglmpostestimation.R` |
| 012 | `meintreg` | <https://www.stata.com/manuals/memeintreg.pdf> | `test-012-meintreg.R` |
| 013 | `meintreg postestimation` | <https://www.stata.com/manuals/memeintregpostestimation.pdf> | `test-013-meintregpostestimation.R` |
| 014 | `melogit` | <https://www.stata.com/manuals/memelogit.pdf> | `test-014-melogit.R` |
| 015 | `melogit postestimation` | <https://www.stata.com/manuals/memelogitpostestimation.pdf> | `test-015-melogitpostestimation.R` |
| 016 | `menbreg` | <https://www.stata.com/manuals/memenbreg.pdf> | `test-016-menbreg.R` |
| 017 | `menbreg postestimation` | <https://www.stata.com/manuals/memenbregpostestimation.pdf> | `test-017-menbregpostestimation.R` |
| 018 | `menl` | <https://www.stata.com/manuals/memenl.pdf> | `test-018-menl.R` |
| 019 | `menl postestimation` | <https://www.stata.com/manuals/memenlpostestimation.pdf> | `test-019-menlpostestimation.R` |
| 020 | `meologit` | <https://www.stata.com/manuals/memeologit.pdf> | `test-020-meologit.R` |
| 021 | `meologit postestimation` | <https://www.stata.com/manuals/memeologitpostestimation.pdf> | `test-021-meologitpostestimation.R` |
| 022 | `meoprobit` | <https://www.stata.com/manuals/memeoprobit.pdf> | `test-022-meoprobit.R` |
| 023 | `meoprobit postestimation` | <https://www.stata.com/manuals/memeoprobitpostestimation.pdf> | `test-023-meoprobitpostestimation.R` |
| 024 | `mepoisson` | <https://www.stata.com/manuals/memepoisson.pdf> | `test-024-mepoisson.R` |
| 025 | `mepoisson postestimation` | <https://www.stata.com/manuals/memepoissonpostestimation.pdf> | `test-025-mepoissonpostestimation.R` |
| 026 | `meprobit` | <https://www.stata.com/manuals/memeprobit.pdf> | `test-026-meprobit.R` |
| 027 | `meprobit postestimation` | <https://www.stata.com/manuals/memeprobitpostestimation.pdf> | `test-027-meprobitpostestimation.R` |
| 028 | `mestreg` | <https://www.stata.com/manuals/memestreg.pdf> | `test-028-mestreg.R` |
| 029 | `mestreg postestimation` | <https://www.stata.com/manuals/memestregpostestimation.pdf> | `test-029-mestregpostestimation.R` |
| 030 | `metobit` | <https://www.stata.com/manuals/memetobit.pdf> | `test-030-metobit.R` |
| 031 | `metobit postestimation` | <https://www.stata.com/manuals/memetobitpostestimation.pdf> | `test-031-metobitpostestimation.R` |
| 032 | `mixed` | <https://www.stata.com/manuals/memixed.pdf> | `test-032-mixed.R` |
| 033 | `mixed postestimation` | <https://www.stata.com/manuals/memixedpostestimation.pdf> | `test-033-mixedpostestimation.R` |
| 034 | R oracle cross-checks | Multiple `[ME]` entries | `test-034-r-oracles.R` |
| 035 | PR audit regression suite | All `[ME]` review fixes + R oracles | `test-035-review-regressions.R` |
