# Stata Choice Models Reference Manual (`[CM]`) example tests

These tests walk the table of contents of the
[Stata 19 Choice Models Reference Manual](https://www.stata.com/bookstore/choice-models-reference-manual/)
command by command. Each command and postestimation entry gets one dedicated
test file faithfully encoding the worked examples printed in the Stata 19
manual (the exact manual entry URL is cited in each file).

## Running

```sh
nix develop --command bash -c 'DODO_BIN=$PWD/target/release/dodo Rscript tests/r/manual-cm/runner.R'
```

## Index

Overview chapters `Intro`, `Intro 1`–`Intro 8`, and `Glossary` are not
individual command entries and do not have separate test files.

| # | TOC entry | Manual entry | Test file | Notes |
| --- | --- | --- | --- | --- |
| 1 | `cmchoiceset` | <https://www.stata.com/manuals/cmcmchoiceset.pdf> | `test-001-cmchoiceset.R` | Examples 1–4 (`carchoice`, `transport_unbalanced`) |
| 2 | `cmclogit` | <https://www.stata.com/manuals/cmcmclogit.pdf> | `test-002-cmclogit.R` | Examples 1–4 (`carchoice`, `carchoice_panel`) |
| 3 | `cmclogit postestimation` | <https://www.stata.com/manuals/cmcmclogitpostestimation.pdf> | `test-003-cmclogitpostestimation.R` | Examples 1–3 (`carchoice`) |
| 4 | `cmmixlogit` | <https://www.stata.com/manuals/cmcmmixlogit.pdf> | `test-004-cmmixlogit.R` | Examples 1–4 (`inschoice`) |
| 5 | `cmmixlogit postestimation` | <https://www.stata.com/manuals/cmcmmixlogitpostestimation.pdf> | `test-005-cmmixlogitpostestimation.R` | Postestimation spec checks (`inschoice`; no worked examples in PDF) |
| 6 | `cmmprobit` | <https://www.stata.com/manuals/cmcmmprobit.pdf> | `test-006-cmmprobit.R` | Examples 1–5 (`travel`) |
| 7 | `cmmprobit postestimation` | <https://www.stata.com/manuals/cmcmmprobitpostestimation.pdf> | `test-007-cmmprobitpostestimation.R` | Worked example (`travel`) |
| 8 | `cmrologit` | <https://www.stata.com/manuals/cmcmrologit.pdf> | `test-008-cmrologit.R` | Worked examples (`evignet`) |
| 9 | `cmrologit postestimation` | <https://www.stata.com/manuals/cmcmrologitpostestimation.pdf> | `test-009-cmrologitpostestimation.R` | Postestimation spec checks (`evignet`; no worked examples in PDF) |
| 10 | `cmroprobit` | <https://www.stata.com/manuals/cmcmroprobit.pdf> | `test-010-cmroprobit.R` | Example 1 (`wlsrank`) |
| 11 | `cmroprobit postestimation` | <https://www.stata.com/manuals/cmcmroprobitpostestimation.pdf> | `test-011-cmroprobitpostestimation.R` | Worked example (`wlsrank`) |
| 12 | `cmsample` | <https://www.stata.com/manuals/cmcmsample.pdf> | `test-012-cmsample.R` | Examples 1–2 (`carchoice_missing`, `carchoice`) |
| 13 | `cmset` | <https://www.stata.com/manuals/cmcmset.pdf> | `test-013-cmset.R` | Examples 1–3 (`carchoice`, `carchoice_errors`, `transport`) |
| 14 | `cmsummarize` | <https://www.stata.com/manuals/cmcmsummarize.pdf> | `test-014-cmsummarize.R` | Examples 1–2 (`carchoice`, `transport`) |
| 15 | `cmtab` | <https://www.stata.com/manuals/cmcmtab.pdf> | `test-015-cmtab.R` | Examples 1–2 (`carchoice`, `transport`) |
| 16 | `cmxtmixlogit` | <https://www.stata.com/manuals/cmcmxtmixlogit.pdf> | `test-016-cmxtmixlogit.R` | Examples 1–5 (`transport`) |
| 17 | `cmxtmixlogit postestimation` | <https://www.stata.com/manuals/cmcmxtmixlogitpostestimation.pdf> | `test-017-cmxtmixlogitpostestimation.R` | Postestimation spec checks (`transport`; no worked examples in PDF) |
| 18 | `margins` | <https://www.stata.com/manuals/cmmargins.pdf> | `test-018-margins.R` | Examples 1–4 (`carchoice`, `travel`) |
| 19 | `nlogit` | <https://www.stata.com/manuals/cmnlogit.pdf> | `test-019-nlogit.R` | Examples 1–4 (`restaurant`) |
| 20 | `nlogit postestimation` | <https://www.stata.com/manuals/cmnlogitpostestimation.pdf> | `test-020-nlogitpostestimation.R` | Worked example (`restaurant`) |
