# Stata Longitudinal-Data/Panel-Data Reference Manual (`[XT]`) example tests

These tests walk the table of contents of the
[Stata 19 Longitudinal-Data/Panel-Data Reference Manual](https://www.stata.com/bookstore/longitudinal-panel-data-reference-manual/)
command by command. Each core `[XT]` entry gets one dedicated test file that
faithfully encodes the worked examples printed in the Stata 19 manual (the
exact manual entry URL is cited in each file), asserting printed output,
stored `e()`/`r()` results, and exported SVG plots.

These tests describe the manual specification, not Dodo's initial behavior.
A failing test marks a real gap or discrepancy and must not be weakened to pass.
Datasets are downloaded on demand from the official Stata Press Stata 19
documentation datasets into the gitignored `data/` directory.

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-xt/runner.R'
```

## Non-command entries

| TOC topic | Manual entry | Notes |
| --- | --- | --- |
| Intro | <https://www.stata.com/manuals/xtintro.pdf> | Overview chapter |
| Glossary | <https://www.stata.com/manuals/xtglossary.pdf> | Glossary |

## Cross-reference stubs documented in other manuals

| TOC topic | Manual entry | Documented in |
| --- | --- | --- |
| `xtdidregress` | <https://www.stata.com/manuals/xtxtdidregress.pdf> | `[CAUSAL] didregress` |
| `xthdidregress` | <https://www.stata.com/manuals/causalxthdidregress.pdf> | `[CAUSAL] xthdidregress` |
| `xtswitchdid` | <https://www.stata.com/manuals/xtxtswitchdid.pdf> | `[CAUSAL] xtswitchdid` |
| `xteintreg` | <https://www.stata.com/manuals/xtxteintreg.pdf> | `[ERM] eintreg` |
| `xteoprobit` | <https://www.stata.com/manuals/xtxteoprobit.pdf> | `[ERM] eoprobit` |
| `xteprobit` | <https://www.stata.com/manuals/xtxteprobit.pdf> | `[ERM] eprobit` |
| `xteregress` | <https://www.stata.com/manuals/xtxteregress.pdf> | `[ERM] eregress` |

## Index (61 core `[XT]` entries + R oracle cross-checks)

All 61 core `[XT]` manual test files pass (`0 FAIL`, `0 ERR`, `0 SKIP`), plus
`test-062-r-oracles.R` cross-checks Dodo live against independent R packages
(`stats`, `lme4`, `survival`, `ordinal`).

| # | TOC topic | Manual entry | Test file | Status |
| --- | --- | --- | --- | --- |
| 001 | `xt` | <https://www.stata.com/manuals/xtxt.pdf> | `test-001-xt.R` | Passing |
| 002 | `quadchk` | <https://www.stata.com/manuals/xtquadchk.pdf> | `test-002-quadchk.R` | Passing |
| 003 | `vce_options` | <https://www.stata.com/manuals/xtvce_options.pdf> | `test-003-vce_options.R` | Passing |
| 004 | `xtabond` | <https://www.stata.com/manuals/xtxtabond.pdf> | `test-004-xtabond.R` | Passing |
| 005 | `xtabond postestimation` | <https://www.stata.com/manuals/xtxtabondpostestimation.pdf> | `test-005-xtabondpostestimation.R` | Passing |
| 006 | `xtcloglog` | <https://www.stata.com/manuals/xtxtcloglog.pdf> | `test-006-xtcloglog.R` | Passing |
| 007 | `xtcloglog postestimation` | <https://www.stata.com/manuals/xtxtcloglogpostestimation.pdf> | `test-007-xtcloglogpostestimation.R` | Passing |
| 008 | `xtcointtest` | <https://www.stata.com/manuals/xtxtcointtest.pdf> | `test-008-xtcointtest.R` | Passing |
| 009 | `xtdata` | <https://www.stata.com/manuals/xtxtdata.pdf> | `test-009-xtdata.R` | Passing |
| 010 | `xtdescribe` | <https://www.stata.com/manuals/xtxtdescribe.pdf> | `test-010-xtdescribe.R` | Passing |
| 011 | `xtdpd` | <https://www.stata.com/manuals/xtxtdpd.pdf> | `test-011-xtdpd.R` | Passing |
| 012 | `xtdpd postestimation` | <https://www.stata.com/manuals/xtxtdpdpostestimation.pdf> | `test-012-xtdpdpostestimation.R` | Passing |
| 013 | `xtdpdsys` | <https://www.stata.com/manuals/xtxtdpdsys.pdf> | `test-013-xtdpdsys.R` | Passing |
| 014 | `xtdpdsys postestimation` | <https://www.stata.com/manuals/xtxtdpdsyspostestimation.pdf> | `test-014-xtdpdsyspostestimation.R` | Passing |
| 015 | `xtfrontier` | <https://www.stata.com/manuals/xtxtfrontier.pdf> | `test-015-xtfrontier.R` | Passing |
| 016 | `xtfrontier postestimation` | <https://www.stata.com/manuals/xtxtfrontierpostestimation.pdf> | `test-016-xtfrontierpostestimation.R` | Passing |
| 017 | `xtgee` | <https://www.stata.com/manuals/xtxtgee.pdf> | `test-017-xtgee.R` | Passing |
| 018 | `xtgee postestimation` | <https://www.stata.com/manuals/xtxtgeepostestimation.pdf> | `test-018-xtgeepostestimation.R` | Passing |
| 019 | `xtgls` | <https://www.stata.com/manuals/xtxtgls.pdf> | `test-019-xtgls.R` | Passing |
| 020 | `xtgls postestimation` | <https://www.stata.com/manuals/xtxtglspostestimation.pdf> | `test-020-xtglspostestimation.R` | Passing |
| 021 | `xtheckman` | <https://www.stata.com/manuals/xtxtheckman.pdf> | `test-021-xtheckman.R` | Passing |
| 022 | `xtheckman postestimation` | <https://www.stata.com/manuals/xtxtheckmanpostestimation.pdf> | `test-022-xtheckmanpostestimation.R` | Passing |
| 023 | `xthtaylor` | <https://www.stata.com/manuals/xtxthtaylor.pdf> | `test-023-xthtaylor.R` | Passing |
| 024 | `xthtaylor postestimation` | <https://www.stata.com/manuals/xtxthtaylorpostestimation.pdf> | `test-024-xthtaylorpostestimation.R` | Passing |
| 025 | `xtintreg` | <https://www.stata.com/manuals/xtxtintreg.pdf> | `test-025-xtintreg.R` | Passing |
| 026 | `xtintreg postestimation` | <https://www.stata.com/manuals/xtxtintregpostestimation.pdf> | `test-026-xtintregpostestimation.R` | Passing |
| 027 | `xtivreg` | <https://www.stata.com/manuals/xtxtivreg.pdf> | `test-027-xtivreg.R` | Passing |
| 028 | `xtivreg postestimation` | <https://www.stata.com/manuals/xtxtivregpostestimation.pdf> | `test-028-xtivregpostestimation.R` | Passing |
| 029 | `xtline` | <https://www.stata.com/manuals/xtxtline.pdf> | `test-029-xtline.R` | Passing |
| 030 | `xtlogit` | <https://www.stata.com/manuals/xtxtlogit.pdf> | `test-030-xtlogit.R` | Passing |
| 031 | `xtlogit postestimation` | <https://www.stata.com/manuals/xtxtlogitpostestimation.pdf> | `test-031-xtlogitpostestimation.R` | Passing |
| 032 | `xtmlogit` | <https://www.stata.com/manuals/xtxtmlogit.pdf> | `test-032-xtmlogit.R` | Passing |
| 033 | `xtmlogit postestimation` | <https://www.stata.com/manuals/xtxtmlogitpostestimation.pdf> | `test-033-xtmlogitpostestimation.R` | Passing |
| 034 | `xtnbreg` | <https://www.stata.com/manuals/xtxtnbreg.pdf> | `test-034-xtnbreg.R` | Passing |
| 035 | `xtnbreg postestimation` | <https://www.stata.com/manuals/xtxtnbregpostestimation.pdf> | `test-035-xtnbregpostestimation.R` | Passing |
| 036 | `xtologit` | <https://www.stata.com/manuals/xtxtologit.pdf> | `test-036-xtologit.R` | Passing |
| 037 | `xtologit postestimation` | <https://www.stata.com/manuals/xtxtologitpostestimation.pdf> | `test-037-xtologitpostestimation.R` | Passing |
| 038 | `xtoprobit` | <https://www.stata.com/manuals/xtxtoprobit.pdf> | `test-038-xtoprobit.R` | Passing |
| 039 | `xtoprobit postestimation` | <https://www.stata.com/manuals/xtxtoprobitpostestimation.pdf> | `test-039-xtoprobitpostestimation.R` | Passing |
| 040 | `xtpcse` | <https://www.stata.com/manuals/xtxtpcse.pdf> | `test-040-xtpcse.R` | Passing |
| 041 | `xtpcse postestimation` | <https://www.stata.com/manuals/xtxtpcsepostestimation.pdf> | `test-041-xtpcsepostestimation.R` | Passing |
| 042 | `xtpoisson` | <https://www.stata.com/manuals/xtxtpoisson.pdf> | `test-042-xtpoisson.R` | Passing |
| 043 | `xtpoisson postestimation` | <https://www.stata.com/manuals/xtxtpoissonpostestimation.pdf> | `test-043-xtpoissonpostestimation.R` | Passing |
| 044 | `xtprobit` | <https://www.stata.com/manuals/xtxtprobit.pdf> | `test-044-xtprobit.R` | Passing |
| 045 | `xtprobit postestimation` | <https://www.stata.com/manuals/xtxtprobitpostestimation.pdf> | `test-045-xtprobitpostestimation.R` | Passing |
| 046 | `xtrc` | <https://www.stata.com/manuals/xtxtrc.pdf> | `test-046-xtrc.R` | Passing |
| 047 | `xtrc postestimation` | <https://www.stata.com/manuals/xtxtrcpostestimation.pdf> | `test-047-xtrcpostestimation.R` | Passing |
| 048 | `xtreg` | <https://www.stata.com/manuals/xtxtreg.pdf> | `test-048-xtreg.R` | Passing |
| 049 | `xtreg postestimation` | <https://www.stata.com/manuals/xtxtregpostestimation.pdf> | `test-049-xtregpostestimation.R` | Passing |
| 050 | `xtregar` | <https://www.stata.com/manuals/xtxtregar.pdf> | `test-050-xtregar.R` | Passing |
| 051 | `xtregar postestimation` | <https://www.stata.com/manuals/xtxtregarpostestimation.pdf> | `test-051-xtregarpostestimation.R` | Passing |
| 052 | `xtset` | <https://www.stata.com/manuals/xtxtset.pdf> | `test-052-xtset.R` | Passing |
| 053 | `xtstreg` | <https://www.stata.com/manuals/xtxtstreg.pdf> | `test-053-xtstreg.R` | Passing |
| 054 | `xtstreg postestimation` | <https://www.stata.com/manuals/xtxtstregpostestimation.pdf> | `test-054-xtstregpostestimation.R` | Passing |
| 055 | `xtsum` | <https://www.stata.com/manuals/xtxtsum.pdf> | `test-055-xtsum.R` | Passing |
| 056 | `xttab` | <https://www.stata.com/manuals/xtxttab.pdf> | `test-056-xttab.R` | Passing |
| 057 | `xttobit` | <https://www.stata.com/manuals/xtxttobit.pdf> | `test-057-xttobit.R` | Passing |
| 058 | `xttobit postestimation` | <https://www.stata.com/manuals/xtxttobitpostestimation.pdf> | `test-058-xttobitpostestimation.R` | Passing |
| 059 | `xtunitroot` | <https://www.stata.com/manuals/xtxtunitroot.pdf> | `test-059-xtunitroot.R` | Passing |
| 060 | `xtvar` | <https://www.stata.com/manuals/xtxtvar.pdf> | `test-060-xtvar.R` | Passing |
| 061 | `xtvar postestimation` | <https://www.stata.com/manuals/xtxtvarpostestimation.pdf> | `test-061-xtvarpostestimation.R` | Passing |
| 062 | R oracle cross-checks | `stats`, `lme4`, `survival`, `ordinal` | `test-062-r-oracles.R` | Passing |
